from dataclasses import dataclass
from typing import List, Optional, Union, Literal
import numpy as np
from datetime import datetime

from ensemble_analyzer._spectral.graph_default import GraphDefault

from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.protocol.protocol import Protocol
from ensemble_analyzer._logger.logger import Logger

from ensemble_analyzer.constants import CHIRALS, VIBRO_OR_ELECTRO


# Lazy numba kernels, compiled on first call
_NUMBA_COMPILED = {}


def _compile_numba():
    if _NUMBA_COMPILED:
        return
    from numba import njit, prange

    @njit(cache=True, fastmath=True)
    def _gauss(X, x0, I, fwhm):
        n_x = X.shape[0]
        n_peaks = x0.shape[0]
        Y = np.zeros(n_x)
        if n_peaks == 0:
            return Y
        sigma = fwhm / (2 * np.sqrt(2 * np.log(2)))
        norm = 1.0 / (sigma * np.sqrt(2 * np.pi))
        inv_sigma = 1.0 / sigma
        for j in prange(n_x):
            yj = 0.0
            Xj = X[j]
            for i in range(n_peaks):
                Ii = I[i]
                if Ii == 0.0:
                    continue
                dx = (Xj - x0[i]) * inv_sigma
                yj += Ii * norm * np.exp(-0.5 * dx * dx)
            Y[j] = yj
        return Y

    @njit(cache=True, fastmath=True)
    def _lor(X, x0, I, fwhm):
        n_peaks = x0.shape[0]
        n_x = X.shape[0]
        Y = np.zeros(n_x)
        if n_peaks == 0:
            return Y
        fwhm2 = fwhm * fwhm
        for i in prange(n_peaks):
            xi = x0[i]
            Ii = I[i]
            if Ii == 0.0:
                continue
            for j in range(n_x):
                dx = X[j] - xi
                Y[j] += Ii * fwhm2 / (fwhm2 + 4.0 * dx * dx)
        return Y

    @njit(cache=True, fastmath=True)
    def _div(a, b, weight, max_val):
        diff = a - b
        s = 0.0
        n = diff.shape[0]
        for i in prange(n):
            s += weight[i] * diff[i] * diff[i]
        return np.sqrt(s / n) / max_val

    _NUMBA_COMPILED['gaussian'] = _gauss
    _NUMBA_COMPILED['lorentzian'] = _lor
    _NUMBA_COMPILED['diversity'] = _div


def gaussian_njit(X, x0, I, fwhm):
    if 'gaussian' not in _NUMBA_COMPILED:
        _compile_numba()
    return _NUMBA_COMPILED['gaussian'](X, x0, I, fwhm)


def lorentzian_njit(X, x0, I, fwhm):
    if 'lorentzian' not in _NUMBA_COMPILED:
        _compile_numba()
    return _NUMBA_COMPILED['lorentzian'](X, x0, I, fwhm)


def diversity_function_njit(a, b, weight, max_val):
    if 'diversity' not in _NUMBA_COMPILED:
        _compile_numba()
    return _NUMBA_COMPILED['diversity'](a, b, weight, max_val)


# ---------------------------------------------------------------------------
# BaseGraph
# ---------------------------------------------------------------------------


@dataclass
class BaseGraph:
    """
    Base class for spectral graph generation and convolution.

    Handles the retrieval of discrete transitions from conformers,
    convolution with line-shape functions, and auto-optimization of
    spectral parameters (shift, fwhm) against a reference.
    """

    confs: List[Conformer]
    protocol: Protocol
    graph_type: Literal['IR', 'VCD', 'UV', 'ECD']
    log: Logger

    invert: Optional[bool] = False
    fwhm_user: Optional[Union[List[float], float]] = None
    shift_user: Optional[Union[List[float], float]] = None

    read_population: Optional[Union[int, float, str]] = None
    definition: Optional[int] = 4
    interested_area: Optional[list] = None
    ref: Optional["BaseGraph"] = None  # experimental reference (ExperimentalGraph)
    # Write spectra scaled to the experimental |max| instead of [-1, 1]
    # (fit and similarity are always computed on the [-1, 1] spectra)
    norm_exp: bool = False

    def __post_init__(self) -> None:
        self.defaults = GraphDefault(self.graph_type)
        self.X = np.linspace(self.defaults.start, self.defaults.end, num=10 ** self.definition)
        # Maximum of the diversity function: spectra normalised to [0,1], or [-1,1] if chiral
        self.MAX = 2 if self.graph_type in CHIRALS else 1

    def retrieve_data(self, protocol: Protocol) -> None:
        self.impulse = []
        self.energies = []
        population_from = str(self.read_population) if self.read_population else str(protocol.number)

        for conf in self.confs:
            if not self.check_conf(conf, protocol):
                continue

            p = conf.energies[population_from].Pop
            x = np.array(conf.graphs_data[protocol.number, self.graph_type].X)
            y = np.array(conf.graphs_data[protocol.number, self.graph_type].Y) * p

            if x.size < 1:
                continue
            if self.invert:
                y *= -1

            self.energies.append(x)
            self.impulse.append(y)

        if len(self.energies) > 0:
            self.energies = np.concatenate(self.energies)
            self.impulse = np.concatenate(self.impulse)
        else:
            self.energies = np.array([])
            self.impulse = np.array([])

    def normalize(self, Y: np.ndarray, idx_min: Optional[int] = None,
                  idx_max: Optional[int] = None) -> np.ndarray:
        if idx_min is not None and idx_max is not None:
            max_value = np.max(np.abs(Y[idx_min:idx_max]))
        else:
            max_value = np.max(np.abs(Y))

        return Y / max_value

    def dump_XY_data(self, X: np.ndarray, Y: np.ndarray, fname: str) -> None:
        data = np.column_stack((X, Y))
        np.savetxt(fname, data, delimiter=' ')

    def check_conf(self, conf: Conformer, protocol: Protocol) -> bool:
        if not conf.active:
            return False
        if protocol.number not in conf.graphs_data:
            return False
        if not conf.graphs_data.has_graph_type(protocol.number, self.graph_type):
            return False
        return True

    def diversity_function(self, a: np.ndarray, b: np.ndarray,
                           w: Optional[np.ndarray] = None) -> float:
        w = self.ref.weight if w is None else w
        return diversity_function_njit(a=a, b=b, weight=w, max_val=self.MAX)

    @staticmethod
    def _bounds(user, default):
        """User bounds: a [min, max] list, a fixed number, or None for the default interval."""
        if isinstance(user, list):
            return user
        if isinstance(user, (int, float)):
            return [user, user]
        return default

    def set_boundaries(self) -> None:
        self.shift_bounds = self._bounds(self.shift_user, self.defaults.shift_intervals)
        self.fwhm_bounds = self._bounds(self.fwhm_user, self.defaults.fwhm_intervals)

    def compute_spectrum(self) -> Optional[dict]:
        """Convolute the transitions of the active conformers and write ``<type>_p<n>_comp.xy``.

        Returns:
            dict or None: graph_type, shift, fwhm, unit, reference, similarity,
            similarity_unweighted, converged, file; None when no conformer
            has this kind of spectrum in the step.
        """
        self.log.debug("Compute spectrum")
        self.set_boundaries()
        self.log.debug("Retrieving data")
        self.retrieve_data(self.protocol)

        if self.energies.size == 0 or self.energies[self.energies != 0].size == 0:
            self.log.spectra_skip(self.graph_type)
            return None

        unit = "eV" if VIBRO_OR_ELECTRO[self.graph_type] == 'electro' else "cm⁻¹"
        result = {"graph_type": self.graph_type, "unit": unit, "reference": None,
                  "similarity": None, "similarity_unweighted": None, "converged": True,
                  "file": None}

        if self.ref:
            result.update(self.autoconvolution())
        else:
            self.SHIFT = self.defaults.shift
            self.FWHM = self.defaults.fwhm

            Y = self.convolute(energies=self.energies, impulses=self.impulse,
                               shift=self.SHIFT, fwhm=self.FWHM)

            self.Y = self.normalize(Y)

            self.log.spectra_result(
                graph_type=self.graph_type,
                parameters={"Shift": self.SHIFT, "FWHM": self.FWHM},
                msg=f"Using default parameters, Reference {self.graph_type} Spectra not found",
            )
        result.update(shift=float(self.SHIFT), fwhm=float(self.FWHM))

        if self.Y[~np.isnan(self.Y)].size > 0:
            self.log.debug(f'Saving {self.graph_type} spectra convoluted')
            scale = self.ref.scale if (self.ref is not None and self.norm_exp) else 1.0
            fname = f'{self.graph_type}_p{self.protocol.number}_comp.xy'
            self.dump_XY_data(self.X, self.Y * scale, fname)
            result["file"] = fname
        return result

    def autoconvolution(self) -> dict:
        """Fit shift and FWHM to the experimental reference; return the fit summary."""
        from scipy.optimize import minimize

        ref_norm = self.ref.Y

        def callback_optimizer(params):
            shift, fwhm = params
            Y_conv = self.convolute(self.energies, self.impulse, shift, fwhm)
            Y_conv = self.normalize(Y_conv, idx_min=self.ref.x_min_idx,
                                    idx_max=self.ref.x_max_idx)
            rmsd = self.diversity_function(Y_conv, ref_norm)
            return rmsd

        initial_guess = [
            sum(self.shift_bounds) * .5,
            sum(self.fwhm_bounds) * .5,
        ]

        st = datetime.now()

        result = minimize(
            fun=callback_optimizer, x0=initial_guess,
            bounds=(self.shift_bounds, self.fwhm_bounds),
            options={"maxiter": 1000},
        )
        end = datetime.now()

        if result.success:
            self.SHIFT, self.FWHM = result.x
            t = "Spectra convolution results:"
        else:
            self.SHIFT, self.FWHM = self.defaults.shift, self.defaults.fwhm
            t = "Spectra convolution did NOT converged. Using default parameters:"

        Y = self.convolute(energies=self.energies, impulses=self.impulse,
                           shift=self.SHIFT, fwhm=self.FWHM)
        self.Y = self.normalize(Y, idx_min=self.ref.x_min_idx,
                                idx_max=self.ref.x_max_idx)

        diversity = self.diversity_function(
            self.Y[self.ref.x_min_idx:self.ref.x_max_idx],
            ref_norm[self.ref.x_min_idx:self.ref.x_max_idx],
        )
        similarity = (self.MAX - diversity) / self.MAX * 100

        diversity_unw = self.diversity_function(
            self.Y[self.ref.x_min_idx:self.ref.x_max_idx],
            ref_norm[self.ref.x_min_idx:self.ref.x_max_idx],
            w=np.ones_like(self.Y[self.ref.x_min_idx:self.ref.x_max_idx]),
        )
        similarity_unw = (self.MAX - diversity_unw) / self.MAX * 100

        self.log.spectra_result(
            graph_type=self.graph_type,
            parameters={
                "Shift": self.SHIFT, "FWHM": self.FWHM,
                "Similarity": similarity,
                "Similarity Unweighted": similarity_unw,
                "Time": (end - st), "Cycle": f"{result.nfev}",
            },
            msg=t,
        )
        return {
            "reference": getattr(self.ref, "fname", None) or f"{self.graph_type.lower()}_ref.dat",
            "similarity": float(similarity),
            "similarity_unweighted": float(similarity_unw),
            "converged": bool(result.success),
        }

    def convolute(self, energies: np.ndarray, impulses: np.ndarray, shift: float, fwhm: float) -> np.ndarray:
        """Broaden the transitions on the X grid.

        IR/VCD: Lorentzian, multiplicative shift (frequency scaling).
        UV/ECD: Gaussian, additive shift in eV (positive = blue shift).
        """
        if VIBRO_OR_ELECTRO[self.graph_type] == 'vibro':
            return self.lorentzian(energies * shift, impulses, fwhm)
        return self.gaussian(energies + shift, impulses, fwhm)

    def gaussian(self, x0: np.ndarray, I: np.ndarray, fwhm: float) -> np.ndarray:
        return gaussian_njit(self.X, x0, I, fwhm)

    def lorentzian(self, x0: np.ndarray, I: np.ndarray, fwhm: float) -> np.ndarray:
        return lorentzian_njit(self.X, x0, I, fwhm)
