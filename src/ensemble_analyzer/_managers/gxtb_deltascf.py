"""
Δg-xTB: ΔSCF excited states with g-xTB (xtb_ST-gxtb, maximum overlap method).

Bädorf et al., ChemRxiv 2026 (doi:10.26434/chemrxiv.15013339). For a closed-shell
molecule (step ``mult`` 1) and every excitation HOMO-n -> LUMO+m requested
(one, or a window such as the paper's 2x2):

* S0: restricted ground state (``.UHF`` 0, ``--spinpol``), whose ``xtbrestart``
  starts every MOM run (xtb_ST-gxtb requires restricted orbitals);
* S1 (broken symmetry): alpha HOMO-n -> alpha LUMO+m, ``.UHF`` 0;
* T1: beta HOMO-n -> alpha LUMO+m, ``.UHF`` 2.

A run is rejected when it collapses (gap to S0 below ``min_gap_ev``; ``<S²>`` < 0.2
for the open-shell singlet). S1 and T1 are the lowest accepted states, possibly
from different excitations, as in the paper; ΔE_ST = E(S1, BS) - E(T1).
The step energy is the broken-symmetry S1, or the Yamaguchi-projected singlet
(triplet of the same excitation) with ``spin_purify``.

With ``opt``/``freq`` the S1 determinant is followed by the ASE optimiser and
numerical frequencies of EnAn, then S0, S1 and T1 are recomputed at the final
geometry and checked again. g-xTB excited-state geometries were not validated
in the paper (its adiabatic set used DFT geometries).
"""

from __future__ import annotations

import json
import shutil
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from ase import Atoms

from enan_calculators._gxtb import GxtbCalculator, occ_lines
from ensemble_analyzer.conformer.energy_data import (
    EnergyRecord, compute_rotational_constants, compute_thermochemistry, copy_thermochemical_corrections,
)
from ensemble_analyzer.conformer.property_data import PropertyRecord
from ensemble_analyzer.protocol import deltascf as ds
from ensemble_analyzer.protocol import qe

EXCITATION_FILE = "excitation.json"


class _State:
    def __init__(self, n: int, m: int, kind: str, energy: Optional[float] = None, s2: Optional[float] = None,
                 folder: Optional[Path] = None, reason: Optional[str] = None):
        self.n, self.m, self.kind = n, m, kind
        self.energy, self.s2, self.folder, self.reason = energy, s2, folder, reason

    @property
    def ok(self) -> bool:
        return self.reason is None and self.energy is not None

    @property
    def label(self) -> str:
        homo = "HOMO" if self.n == 0 else f"HOMO-{self.n}"
        lumo = "LUMO" if self.m == 0 else f"LUMO+{self.m}"
        return f"{homo}->{lumo}"


class GxtbDeltaSCF:
    """Runs a gxtb ΔSCF step for one conformer (called by DeltaSCFRunner)."""

    def __init__(self, executor):
        self.executor = executor
        self.log = executor.logger

    # -- single runs -----------------------------------------------------------

    def _run(self, protocol, conf, geometry, folder: Path, cpu: int, *, uhf: int, occ: Optional[str] = None,
             guess: Optional[Path] = None, spinpol: bool = False) -> GxtbCalculator:
        calc = GxtbCalculator(directory=str(folder), charge=protocol.charge, uhf=uhf,
                              method=protocol.functional or "g-xTB", spinpol=spinpol, occ=occ,
                              guess=str(guess) if guess else None, cpu=cpu)
        atoms = Atoms(symbols="".join(conf.atoms), positions=np.asarray(geometry, dtype=float))
        atoms.calc = calc
        atoms.get_potential_energy()
        return calc

    def _reference(self, protocol, conf, geometry, folder: Path, cpu: int) -> Tuple[float, Path]:
        calc = self._run(protocol, conf, geometry, folder, cpu, uhf=0, spinpol=True)
        restart = calc.restart_file
        if restart is None:
            raise RuntimeError(f"S0 reference wrote no xtbrestart in {folder}")
        return calc.output.energy(), restart

    def _state(self, protocol, conf, geometry, base: Path, cpu: int, n: int, m: int, kind: str,
               e_s0: float, guess: Path, min_gap: float, prefix: str = "") -> _State:
        from_spin = "alpha" if kind == "S" else "beta"
        occ, uhf = occ_lines([(from_spin, n, "alpha", m)])
        folder = base / f"{prefix}{kind}_H{n}L{m}"
        try:
            calc = self._run(protocol, conf, geometry, folder, cpu, uhf=uhf, occ=occ, guess=guess)
        except Exception as err:
            return _State(n, m, kind, folder=folder, reason=str(err))
        energy, s2 = calc.output.energy(), calc.output.s2()
        gap = (energy - e_s0) * ds.EH_TO_EV
        reason = None
        if gap < min_gap:
            reason = f"collapse to S0 (gap {gap:.3f} eV < {min_gap} eV)"
        elif kind == "S" and s2 is not None and s2 < 0.2:
            reason = f"collapse to a closed-shell solution (<S2> = {s2:.3f})"
        elif kind == "T" and s2 is not None and abs(s2 - 2.0) > 0.2:
            self.log.warning(f"Conf {conf.number} ΔSCF: T {n},{m} <S2> = {s2:.3f}, expected 2: spin contamination")
        return _State(n, m, kind, energy, s2, folder, reason)

    # -- excitations ------------------------------------------------------------

    def _excitations(self, settings, conf) -> List[Tuple[int, int]]:
        exc = settings["excitation"]
        if exc == "inherit":
            path = Path(conf.folder) / f"protocol_{settings['inherit_step']}" / "deltascf" / EXCITATION_FILE
            if not path.exists():
                raise RuntimeError(f"excitation 'inherit': step {settings['inherit_step']} has no ΔSCF state")
            data = json.loads(path.read_text())
            return [(int(data["n"]), int(data["m"]))]
        window = ds.parse_window(exc)
        if window:
            return ds.window_excitations(*window)
        return [ds.parse_excitation(exc)]

    # -- entry point -------------------------------------------------------------

    def run(self, conf, protocol, cpu: int) -> bool:
        start = time.perf_counter()
        settings = protocol.deltascf
        base = Path(conf.folder) / f"protocol_{protocol.number}" / "deltascf"
        tag = f"Conf {conf.number} ΔSCF"
        geometry = np.asarray(conf.last_geometry, dtype=float)
        min_gap = settings["min_gap_ev"]

        try:
            pairs = self._excitations(settings, conf)
            e_s0, restart = self._reference(protocol, conf, geometry, base / "reference", cpu)
        except Exception as err:
            self.log.error(f"{tag}: {err}")
            conf.active = False
            return False

        singlets, triplets = [], []
        for n, m in pairs:
            for kind, bucket in (("S", singlets), ("T", triplets)):
                state = self._state(protocol, conf, geometry, base, cpu, n, m, kind, e_s0, restart, min_gap)
                if not state.ok:
                    self.log.info(f"{tag}: {kind}({state.label}) rejected: {state.reason}")
                bucket.append(state)
        good_s = [s for s in singlets if s.ok]
        good_t = [t for t in triplets if t.ok]
        if not good_s:
            self.log.warning(f"{tag}: no open-shell singlet converged without collapse – deactivating")
            conf.active = False
            return False
        s1 = min(good_s, key=lambda s: s.energy)
        t1 = min(good_t, key=lambda t: t.energy) if good_t else None
        if t1 is None:
            self.log.warning(f"{tag}: no triplet converged: ΔE_ST not available")

        pool = good_t
        if protocol.opt or protocol.freq:
            followed = self._follow(conf, protocol, cpu, base, s1)
            if followed is None:
                conf.active = False
                return False
            e_s0, s1, t1 = followed
            pool = [t1] if t1 else []

        # Yamaguchi projection needs the triplet of the same orbital pair as S1
        partner = next((t for t in pool if (t.n, t.m) == (s1.n, s1.m)), None)
        energy = s1.energy
        e_ap = None
        if partner is not None and s1.s2 is not None and partner.s2 is not None:
            e_ap = ds.yamaguchi(s1.energy, s1.s2, partner.energy, partner.s2)
        if settings.get("spin_purify"):
            if e_ap is None:
                self.log.warning(f"{tag}: no triplet of {s1.label} for spin purification: BS energy kept")
            else:
                energy = e_ap

        values = {
            "E_S0": e_s0, "E_S1_BS": s1.energy, "S1_eV": (s1.energy - e_s0) * ds.EH_TO_EV,
            "S2_S1": s1.s2 if s1.s2 is not None else np.nan,
        }
        if t1 is not None:
            values.update({"E_T1": t1.energy, "T1_eV": (t1.energy - e_s0) * ds.EH_TO_EV,
                           "dEST_eV": (s1.energy - t1.energy) * ds.EH_TO_EV,
                           "S2_T1": t1.s2 if t1.s2 is not None else np.nan})
        if e_ap is not None:
            values["E_S1_AP"] = e_ap
            if t1 is not None:
                values["dEST_AP_eV"] = (e_ap - t1.energy) * ds.EH_TO_EV
        values = {k: v for k, v in values.items() if v is not None and not np.isnan(v)}
        label = qe.classify(values["dEST_eV"], qe.DEFAULTS["classify"]) if "dEST_eV" in values else "-"

        self._store_energy(conf, protocol, energy, time.perf_counter() - start)
        conf.properties.add(protocol.number, PropertyRecord(
            kind="deltascf", values=values,
            labels={"reference": f"S1 {s1.label}" + (f", T1 {t1.label}" if t1 else ""), "class": label,
                    "singlet": "AP" if energy == e_ap else "BS"},
            output=str(base),
        ))
        self._save_excitation(base, protocol, s1, t1, values)
        self.log.info(
            f"{tag}: S1 {s1.label} {values['S1_eV']:.3f} eV (<S2> {s1.s2:.2f})"
            + (f", T1 {t1.label} {values['T1_eV']:.3f} eV, ΔE_ST {values['dEST_eV']:+.3f} eV [{label}]" if t1 else "")
            + (" – step energy: spin-purified singlet" if energy == e_ap else "")
        )
        data = conf.energies[str(protocol.number)]
        self.log.calculation_success(
            conformer_id=conf.number, protocol_number=protocol.number, energy=data.E, gibbs=data.G,
            frequencies=data.Freq, elapsed_time=time.perf_counter() - start,
        )
        return True

    # -- optimisation / frequencies of S1 -----------------------------------------

    def _follow(self, conf, protocol, cpu, base: Path, s1: _State):
        from ensemble_analyzer.calculators.gxtb import GxtbCalc

        tag = f"Conf {conf.number} ΔSCF"
        cfg = self.executor.config
        occ, uhf = occ_lines([("alpha", s1.n, "alpha", s1.m)])
        calc = GxtbCalc(protocol, cpu, conf=conf, temperature=cfg.temperature, linear=cfg.linear,
                        cut_off=cfg.cut_off, alpha=cfg.alpha, P=cfg.P)
        calc.extra_kwargs = {"occ": occ, "directory": str(base / "opt"), "spinpol": False,
                             "mom_reference": True, "min_gap_ev": protocol.deltascf["min_gap_ev"]}
        try:
            calc.optimisation() if protocol.opt else calc.frequency()
        except Exception as err:
            self.log.warning(f"{tag}: S1 {s1.label} {'optimisation' if protocol.opt else 'frequencies'} "
                             f"failed: {err} – deactivating")
            return None
        geometry = np.asarray(conf.last_geometry, dtype=float)
        min_gap = protocol.deltascf["min_gap_ev"]
        try:
            e_s0, s0_restart = self._reference(protocol, conf, geometry, base / "final_reference", cpu)
        except Exception as err:
            self.log.warning(f"{tag}: S0 at the final geometry failed: {err} – deactivating")
            return None
        # S1 and T1 at the final geometry, MOM from the restricted S0 orbitals there
        s1_final = self._state(protocol, conf, geometry, base, cpu, s1.n, s1.m, "S", e_s0,
                               s0_restart, min_gap, prefix="final_")
        if not s1_final.ok:
            self.log.warning(f"{tag}: S1 lost along the {'optimisation' if protocol.opt else 'frequencies'}: "
                             f"{s1_final.reason} – deactivating")
            return None
        t1_final = self._state(protocol, conf, geometry, base, cpu, s1.n, s1.m, "T", e_s0, s0_restart,
                               min_gap, prefix="final_")
        if protocol.opt:
            self.log.info(f"{tag}: S1 optimised; at the final geometry S1 - S0 = "
                          f"{(s1_final.energy - e_s0) * ds.EH_TO_EV:.3f} eV")
        return e_s0, s1_final, (t1_final if t1_final.ok else None)

    # -- storage -----------------------------------------------------------------------

    def _store_energy(self, conf, protocol, energy: float, elapsed: float) -> None:
        n = str(protocol.number)
        cfg = self.executor.config
        if n in conf.energies and conf.energies[n].Freq is not None and np.size(conf.energies[n].Freq):
            # frequencies computed on S1: thermochemistry with the step energy
            rec = conf.energies[n]
            conf.energies.set(n, "E", energy)
            conf.energies.set(n, "time", elapsed)
            compute_thermochemistry(conf, protocol.number, energy, np.asarray(rec.Freq, dtype=float),
                                    cfg.temperature, cfg.linear, cfg.cut_off, cfg.alpha, cfg.P, protocol.mult)
            return
        conf.energies.add(n, EnergyRecord(E=energy, time=elapsed, calculator="gxtb"))
        compute_rotational_constants(conf, n)
        copy_thermochemical_corrections(conf, protocol.number)

    @staticmethod
    def _save_excitation(base: Path, protocol, s1: _State, t1: Optional[_State], values: Dict) -> None:
        base.mkdir(parents=True, exist_ok=True)
        data = {
            "spin": "alpha", "n": s1.n, "m": s1.m, "label": f"{s1.label} (alpha)", "weight": None,
            "source": "gxtb", "gap_ev": values["S1_eV"], "opt": bool(protocol.opt),
            "energy": values.get("E_S1_AP", values["E_S1_BS"]) if protocol.deltascf.get("spin_purify")
            else values["E_S1_BS"],
            "step": int(protocol.number),
            "triplet": {"n": t1.n, "m": t1.m, "label": t1.label} if t1 else None,
            **values,
        }
        (base / EXCITATION_FILE).write_text(json.dumps(data, indent=2))
