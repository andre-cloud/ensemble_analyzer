from typing import List, Optional
from dataclasses import dataclass
import numpy as np

from collections import defaultdict

from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.protocol.protocol import Protocol
from ensemble_analyzer._logger.logger import Logger
from ensemble_analyzer.constants import EH_TO_KCAL, boltzmann_distribution
from ensemble_analyzer._managers.prism_backend import PRISM_METHODS, run_prism_pruning


# ===
# Data structure
# ===

@dataclass
class ComparisonResult:
    """Result of comparing two conformers."""
    check_id: int
    reference_id: int
    delta_energy: float  # kcal/mol
    delta_rotatory: float  # cm⁻¹
    delta_moment: float  # Debye
    should_deactivate: bool
    rmsd: Optional[float] = 0
    criterion: str = "E+B"  # 'E+B' (rotconst) or 'prism:<stage> (<metric>)'
    
    def to_dict(self) -> dict:
        """
        Convert the comparison result to a dictionary for logging.

        Returns:
            dict: Dictionary representation of the comparison.
        """
        def fmt(x, spec):
            return "-" if x is None or (isinstance(x, float) and np.isnan(x)) else format(x, spec)
        return {
            "Check": self.check_id,
            "Ref": self.reference_id,
            "∆E [kcal/mol]": fmt(self.delta_energy, '.2f'),
            "∆B [cm⁻¹]": fmt(self.delta_rotatory, '.6f'),
            "∆m [D]": fmt(self.delta_moment, '.2f'),
            "RMSD [Å]": fmt(self.rmsd, '.2f'),
            "Criterion": self.criterion,
        }

    def as_json(self) -> dict:
        """Plain numbers for the step JSON."""
        def num(x):
            return None if x is None or (isinstance(x, float) and np.isnan(x)) else float(x)
        return {"check": int(self.check_id), "reference": int(self.reference_id),
                "dE_kcal": num(self.delta_energy), "dB_cm": num(self.delta_rotatory),
                "dm_debye": num(self.delta_moment), "rmsd": num(self.rmsd), "criterion": self.criterion}
    

class PruningManager:
    """
    Manages the ensemble refinement process (filtering and de-duplication).
    """

    def __init__(self, logger : Logger, include_H : bool = False):
        """
        Initialize the PruningManager.

        Args:
            logger (Logger): Logger instance.
            include_H (bool, optional): Whether to include Hydrogens in RMSD checks. Defaults to False.
        """

        self.logger = logger
        self.include_H = include_H
        self._deactivation_records : List[ComparisonResult] = []
        # Conformers removed by the energy window of the last step: (number, ∆E [kcal/mol])
        self._window_records : List[tuple] = []
        self._window_threshold : Optional[float] = None
        self.skipped : bool = False

    def prune_ensemble(self, conformers: List[Conformer], protocol: Protocol) -> None: 
        """
        Execute the pruning workflow on the ensemble.

        Applies:
        1. Energy window filtering (thrGMAX).
        2. Geometric de-duplication based on Energy (thrG) and Rotational Constants (thrB).

        Args:
            conformers (List[Conformer]): The full ensemble to process (modified in-place).
            protocol (Protocol): Protocol containing threshold parameters.
        """

        self._deactivation_records.clear()
        self._window_records = []
        self._window_threshold = None
        self.skipped = self._should_skip_pruning(protocol)
        if self.skipped:
            return conformers

        # Energy window
        self._filter_by_energy_window(conformers, protocol.number, protocol.thrGMAX)

        # Structural similarity
        self._remove_duplicates(conformers, protocol)

    # ===
    # Report of the last pruning
    # ===

    def summary_lines(self) -> List[str]:
        """One line per pruning criterion of the last :meth:`prune_ensemble` call."""
        if self.skipped:
            return ["skipped (no_prune)"]
        lines = []
        if self._window_threshold is not None:
            n = len(self._window_records)
            text = f"energy window {self._window_threshold:g} [kcal/mol]: {n} removed"
            if n:
                shown = ", ".join(f"{num:03d} {de:.2f}" for num, de in self._window_records[:12])
                more = f", … (+{n - 12})" if n > 12 else ""
                text += f" (CONF {shown}{more})"
            lines.append(text)
        n = len(self._deactivation_records)
        lines.append(f"duplicates: {n} removed" if n else "duplicates: 0")
        return lines

    def duplicates_table(self) -> Optional[dict]:
        """Columns of the duplicate table, or None when nothing was removed as a duplicate."""
        if not self._deactivation_records:
            return None
        table = defaultdict(list)
        for record in self._deactivation_records:
            for key, value in record.to_dict().items():
                table[key].append(value)
        return table

    def as_json(self) -> dict:
        """Pruning of the last step for the step JSON."""
        return {
            "skipped": self.skipped,
            "energy_window": None if self._window_threshold is None else {
                "threshold_kcal": float(self._window_threshold),
                "removed": {str(num): float(de) for num, de in self._window_records}},
            "duplicates": [r.as_json() for r in self._deactivation_records],
        }

    def pruned_by(self) -> dict:
        """Why each conformer was removed by the last pruning: {number: text}."""
        out = {num: f"energy window (∆ {de:.2f} kcal/mol)" for num, de in self._window_records}
        for r in self._deactivation_records:
            out[r.check_id] = f"duplicate of {r.reference_id} ({r.criterion})"
        return out

    def calculate_relative_energies(self, conformers: List[Conformer], temperature: float, protocol: Protocol) -> None: 
        """
        Compute relative energies and Boltzmann populations for active conformers.

        Args:
            conformers (List[Conformer]): The ensemble.
            temperature (float): Temperature [K].
            protocol (Protocol): Protocol context for energy retrieval.

        Returns:
            None
        """
        
        active = [c for c in conformers if c.active]
        if len(active) == 0: 
            return
        
        energies = np.array([c.get_energy(protocol_number=protocol.number) for c in active])
        
        rel_energies, populations = boltzmann_distribution(energies, temperature)

        for idx, conf in enumerate(active):
            conf.energies.last().Erel = float(rel_energies[idx])
            conf.energies.last().Pop = float(populations[idx] * 100)
        

    # ===
    # Private Functions
    # ===

    def _should_skip_pruning(self, protocol: Protocol) -> bool:
        """
        Determine whether the pruning step should be skipped.

        Pruning is skipped when the protocol is marked as no-prune.

        Args:
            protocol (Protocol): The current protocol.

        Returns:
            bool: True if pruning should be skipped, False otherwise.
        """
        if protocol.no_prune: 
            self.logger.skip_pruning(protocol_number=protocol.number)
            return True
        
        return False
    
    def _filter_by_energy_window(self, conformers: List[Conformer], protocol_number: int, threshold: float) -> None:
        """
        Deactivate conformers exceeding the maximum energy window.

        Args:
            conformers (List[Conformer]): The ensemble.
            protocol_number (int): Protocol ID to retrieve energies from.
            threshold (float): Energy window in kcal/mol.

        Returns:
            None
        """
        
        active = [(conf, conf.energies.get_energy()) for conf in conformers if conf.active]
        
        if len(active)==0: 
            return
        
        energies = np.array([e for _,e in active])
        rel_energies = (energies - energies.min()) * EH_TO_KCAL

        self._window_threshold = threshold
        for (conf, _), rel_e in zip(active, rel_energies):
            if rel_e > threshold:
                conf.active = False
                self._window_records.append((conf.number, float(rel_e)))
        self.logger.debug(f"Energy window {threshold} kcal/mol: {len(self._window_records)} deactivated")


    def _remove_duplicates(self, conformers: List[Conformer], protocol: Protocol) -> None:
        """
        Identify and deactivate duplicate conformers.

        Dispatches on ``protocol.prune_method``:
        ``'rotconst'`` (default, energy + rotational constants) or
        ``'prism'`` / ``'prism_rotcorr'`` (PRISM Pruner backend).
        """
        method = str(protocol.prune_method).lower()
        if method in PRISM_METHODS:
            return self._remove_duplicates_prism(conformers, protocol, method)
        return self._remove_duplicates_rotconst(conformers, protocol)

    def _remove_duplicates_prism(self, conformers: List[Conformer], protocol: Protocol, method: str) -> None:
        """
        Identify and deactivate duplicates with PRISM Pruner.

        Active conformers are sorted by effective energy, passed to
        :func:`run_prism_pruning`, and the returned mask is applied in place.
        The lowest-energy member of each duplicate pair is always retained.

        Args:
            conformers (List[Conformer]): The ensemble (modified in place).
            protocol (Protocol): Protocol with thrG and prism_* parameters.
            method (str): 'prism' or 'prism_rotcorr'.
        """
        active = [c for c in conformers if c.active]
        if len(active) < 2:
            return

        e_kcal = np.array([c.energies.get_energy() for c in active]) * EH_TO_KCAL
        order = np.argsort(e_kcal, kind="stable")
        active = [active[i] for i in order]
        e_kcal = e_kcal[order] - e_kcal[order].min()

        atoms = tuple(active[0].atoms)
        if any(tuple(c.atoms) != atoms for c in active):
            raise ValueError("PRISM pruning requires all conformers to share the same atom ordering")

        coords = np.array([np.asarray(c.last_geometry, dtype=float) for c in active])

        self.logger.debug(f"Similarity pruning with PRISM ({method}) on {len(active)} conformers")
        keep, records = run_prism_pruning(
            coords, atoms, e_kcal,
            max_dE=float(protocol.thrG),
            method=method,
            use_moi=bool(protocol.prism_moi),
            moi_dev=float(protocol.prism_moi_dev),
            max_rmsd=float(protocol.prism_max_rmsd),
            max_dev=protocol.prism_max_dev,
            heavy_atoms_only=not self.include_H,
            timeout_s=int(protocol.prism_timeout),
            debugfunction=self.logger.debug,
        )

        for rec in records:
            check = active[rec.removed]
            ref = active[rec.reference] if rec.reference >= 0 else None
            check.active = False
            check.diactivated_by = ref.number if ref is not None else None
            if ref is None:
                continue
            d_b = (abs(check.rotatory - ref.rotatory)
                   if check.rotatory is not None and ref.rotatory is not None else np.nan)
            d_m = abs(check.moment - ref.moment) if check.moment and ref.moment else np.nan
            self._deactivation_records.append(ComparisonResult(
                check_id=check.number,
                reference_id=ref.number,
                delta_energy=float(abs(e_kcal[rec.removed] - e_kcal[rec.reference])),
                delta_rotatory=d_b,
                delta_moment=d_m,
                should_deactivate=True,
                rmsd=self._calculate_rmsd(conf1=check, conf2=ref, include_H=self.include_H),
                criterion=f"prism:{rec.stage} ({rec.metric:.3f})",
            ))

        # The mask is authoritative (records may have been re-pointed by swaps).
        for conf, k in zip(active, keep):
            conf.active = bool(k)

    def _remove_duplicates_rotconst(self, conformers: List[Conformer], protocol: Protocol) -> None: 
        """
        Identify and deactivate duplicate conformers.

        Uses Rotational Constants and Energy as descriptors for fast comparison ($O(N^2)$).

        Args:
            conformers (List[Conformer]): The ensemble.
            protocol (Protocol): Protocol containing thrG and thrB thresholds.

        Returns:
            None
        """

        for idx, check in enumerate(conformers): 
            if not check.active: 
                continue
        
            for ref_idx in range(idx):
                ref = conformers[ref_idx]
                
                if ref.energies[str(protocol.number)].B == 1:
                    continue

                if not ref.active: 
                    continue

                result = self._compare_conformers(check, ref, protocol)
                # self.logger.debug(result.to_dict())
                if result.should_deactivate:
                    check.active = False
                    check.diactivated_by = ref.number
                    self._deactivation_records.append(result)
                    break

    def _compare_conformers(self, check: Conformer, ref: Conformer, protocol: Protocol) -> ComparisonResult:
        """Compare two conformers using energy and rotational constants.

        Args:
            check (Conformer): Conformer to be checked.
            ref (Conformer): Reference conformer.
            protocol (Protocol): Protocol with thresholds.

        Returns:
            ComparisonResult: Result of the comparison with deactivation decision.
        """
        delta_e = abs(check.energies.get_energy() - ref.energies.get_energy()) * EH_TO_KCAL
        delta_b = abs(check.rotatory - ref.rotatory)
        delta_m = abs(check.moment - ref.moment) if check.moment else np.nan
        
        should_deactivate = (
        delta_e < protocol.thrG and
        delta_b < protocol.thrB
        )

        comparison = ComparisonResult(
            check_id=check.number, 
            reference_id=ref.number,
            delta_energy=delta_e, 
            delta_rotatory=delta_b, 
            delta_moment=delta_m, 
            should_deactivate=should_deactivate
        )
        if should_deactivate:
            comparison.rmsd = self._calculate_rmsd(conf1=check, conf2=ref, include_H=self.include_H)
        
        return comparison
    
    # ===
    # Static Methods
    # ===

    @staticmethod
    def _calculate_rmsd(conf1: Conformer, conf2: Conformer, include_H: bool) -> float:
        """Calculate RMSD based on distance matrix eigenvalues.
        It is a rotation/traslation invariant measure.

        Args:
            conf1 (Conformer): First Conformer
            conf2 (Conformer): Second Conformer
            include_H (bool): Include hydrogen atoms

        Returns:
            float: RMSD value
        """
        dm1 = conf1.distance_matrix(include_H=include_H)
        dm2 = conf2.distance_matrix(include_H=include_H)

        # Distance matrices are real-symmetric: eigvalsh returns real eigenvalues
        # sorted in ascending order, so the two spectra are compared component-wise.
        # (np.linalg.eig returns them in arbitrary order.)
        evals1 = np.linalg.eigvalsh(dm1)
        evals2 = np.linalg.eigvalsh(dm2)

        return float(np.sqrt(np.mean((evals1 - evals2) ** 2)))
