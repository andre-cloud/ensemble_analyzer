from typing import Any
import time
from pathlib import Path
import numpy as np

from .base import BaseCalc

from ensemble_analyzer.constants import EV_TO_EH
from ensemble_analyzer.conformer.energy_data import EnergyRecord, compute_rotational_constants, compute_thermochemistry
from ensemble_analyzer.conformer.spectral_data import SpectralRecord
from ensemble_analyzer.mode_analysis import project_hessian
from ase.optimize import LBFGS
from ase.vibrations import Infrared, Vibrations
from ase.constraints import FixAtoms, FixInternals
from sella import Sella


class _CappedSella(Sella):
    """Sella with a hard maxstep cap, like LBFGS."""
    def __init__(self, atoms, maxstep=None, **kwargs):
        super().__init__(atoms, **kwargs)
        self._mstep = maxstep
        if self._mstep is not None:
            self.delta = min(self.delta, self._mstep)

    def step(self):
        super().step()
        if self._mstep is not None:
            self.delta = min(self.delta, self._mstep)


class BaseMlCalc(BaseCalc):
    """ML/semiempirical calculator: the ASE calculator comes from ``enan_calculators``.

    Subclasses set ``label`` (also the ``enan_calculators`` engine name) and:
    ``default_method`` used when ``protocol.functional`` is empty;
    ``method_required`` error text when no method is given (None: not required);
    ``uses_task`` / ``uses_basis`` whether ``protocol.task`` / ``protocol.basis`` are passed.
    """
    label: str
    default_method: str | None = None
    method_required: str | None = None
    uses_task = True
    uses_basis = False

    def __init__(self, *args, on_retry=None, **kwargs):
        super().__init__(*args, **kwargs)
        # called with a one-line description when an optimisation is retried
        self.on_retry = on_retry

    def _get_ml_calculator(self, method: str | None = None) -> Any:
        from enan_calculators import get_ase_calculator
        if method is None:
            method = self.protocol.functional or self.default_method
        if method is None and self.method_required:
            raise ValueError(f"{self.label} calculator requires {self.method_required}")
        kwargs = {}
        if self.uses_task:
            kwargs["task"] = self.protocol.task
        if self.uses_basis:
            kwargs["basis"] = self.protocol.basis
        kwargs.update(self._calculator_kwargs())
        return get_ase_calculator(
            self.label,
            charge=self.protocol.charge,
            mult=self.protocol.mult,
            method=method,
            solvent=self.protocol.solvent.solvent if self.protocol.solvent else None,
            **kwargs,
        )

    def _calculator_kwargs(self) -> dict:
        """Extra keyword arguments for ``get_ase_calculator`` (engine specific)."""
        return {}

    def _apply_ase_constraints(self, atoms):
        if not self.constraints:
            return
        fix_atoms = []
        bonds = []
        angles = []
        dihedrals = []
        for c in self.constraints:
            if not isinstance(c, (list, tuple)):
                continue
            idx = list(c)  # 0-based, like every index in the protocol
            if len(c) == 1:
                fix_atoms.append(idx[0])
            elif len(c) == 2:
                bonds.append([None, idx])
            elif len(c) == 3:
                angles.append([None, idx])
            elif len(c) == 4:
                dihedrals.append([None, idx])
        ase_constraints = []
        if fix_atoms:
            ase_constraints.append(FixAtoms(indices=fix_atoms))
        if bonds or angles or dihedrals:
            ase_constraints.append(FixInternals(
                bonds=bonds if bonds else None,
                angles_deg=angles if angles else None,
                dihedrals_deg=dihedrals if dihedrals else None,
            ))
        atoms.set_constraint(ase_constraints)

    def single_point(self) -> tuple[Any, str]:
        calc = self._get_ml_calculator()
        return calc, self.label

    def _run_vibrations(self, atoms):
        """Finite-difference vibrations with translations/rotations projected out.

        Returns 3N-6 (3N-5 if linear) frequencies in cm⁻¹ (imaginary as
        negative), the matching IR intensities and mass-weighted normal modes.
        """
        name = f"{self.conf.folder}/protocol_{self.protocol.number}"
        try:
            ir = Infrared(atoms, name=name)
            ir.run()
            has_ir = True
        except (AttributeError, NotImplementedError):
            ir = Vibrations(atoms, name=name)
            ir.run()
            has_ir = False

        masses = atoms.get_masses()
        hessian = ir.get_vibrations().get_hessian_2d()
        freqs, normal_modes = project_hessian(hessian, masses, atoms.get_positions())

        if has_ir:
            # ASE gives intensities for the unprojected 3N modes: distribute them
            # onto the projected modes through the squared overlaps (cross terms
            # between raw modes are neglected).
            raw = ir.get_frequencies()  # also fills ir.intensities
            sqm = np.sqrt(masses[:, None])
            raw_modes = np.array([ir.get_mode(i) * sqm for i in range(len(raw))])
            norms = np.linalg.norm(raw_modes.reshape(len(raw), -1), axis=1)
            raw_modes /= np.where(norms > 0, norms, 1.0)[:, None, None]
            overlap2 = np.einsum("ikl,jkl->ij", normal_modes, raw_modes) ** 2
            ir_intensities = overlap2 @ np.asarray(ir.intensities, dtype=float)
        else:
            ir_intensities = np.zeros(len(freqs))

        ir.clean()
        return freqs, ir_intensities, normal_modes

    def _compute_thermochemistry(self, energy, scaled_freqs):
        compute_thermochemistry(
            self.conf, self.protocol.number, energy, scaled_freqs,
            self.temperature, self.linear, self.cut_off, self.alpha, self.P,
            self.protocol.mult,
        )

    def _post_optimization_vibrations(self, atoms, start):
        raw_freqs, ir_intensities, normal_modes = self._run_vibrations(atoms)
        freq_fact = self.protocol.freq_fact or 1.0
        scaled_freqs = raw_freqs * freq_fact
        energy = atoms.get_potential_energy() * EV_TO_EH
        elapsed = time.perf_counter() - start
        self.conf.energies.add(
            str(self.protocol.number),
            EnergyRecord(
                E=energy, Freq=scaled_freqs, NormalModes=normal_modes,
                time=elapsed, calculator=self.protocol.calculator,
            ),
        )
        compute_rotational_constants(self.conf, str(self.protocol.number))
        self._compute_thermochemistry(energy, scaled_freqs)
        self.conf.graphs_data.add(
            protocol_number=self.protocol.number,
            graph_type='IR',
            record=SpectralRecord(X=scaled_freqs, Y=ir_intensities),
        )

    def frequency(self) -> tuple[Any, str]:
        calc = self._get_ml_calculator()
        atoms = self.conf.get_ase_atoms(calc)
        start = time.perf_counter()
        self._post_optimization_vibrations(atoms, start)
        return calc, self.label

    def _run_optimiser(self, atoms, maxstep, logdir):
        if self.protocol.ts:
            with _CappedSella(atoms, maxstep=maxstep,
                              logfile=str(logdir / "sella.log")) as opt:
                opt.run(fmax=self.protocol.fmax, steps=self.protocol.maxiter)
        else:
            with LBFGS(atoms, maxstep=maxstep,
                       logfile=str(logdir / "lbfgs.log")) as opt:
                opt.run(fmax=self.protocol.fmax, steps=self.protocol.maxiter)

    def optimisation(self) -> tuple[Any, str]:
        calc = self._get_ml_calculator()
        atoms = self.conf.get_ase_atoms(calc)
        self._apply_ase_constraints(atoms)
        start = time.perf_counter()
        logdir = Path(self.conf.folder) / f"protocol_{self.protocol.number}"
        logdir.mkdir(parents=True, exist_ok=True)

        start_positions = atoms.get_positions().copy()
        try:
            self._run_optimiser(atoms, self.protocol.maxstep, logdir)
        except ValueError as err:
            # FixInternals re-imposes the constraints after every step with an
            # iterative projection that raises when a step is too long: retry
            # once from the input geometry with half the step.
            if not self.constraints:
                raise
            half = self.protocol.maxstep / 2
            if self.on_retry:
                self.on_retry(f"retried with maxstep {half:g} after: {err}")
            atoms.set_positions(start_positions, apply_constraint=False)
            try:
                self._run_optimiser(atoms, half, logdir)
            except ValueError as err2:
                raise ValueError(f"{err2} (also after the retry with maxstep {half:g})") from err

        self.conf.last_geometry = atoms.get_positions().copy()
        if self.protocol.freq:
            atoms.set_constraint(None)
            self._post_optimization_vibrations(atoms, start)
        return calc, self.label
