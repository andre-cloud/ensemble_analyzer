"""
QE-g-xTB step for one conformer (called by CalculationExecutor).

Runs the (N+1)- and/or (N-1)-electron doublets with g-xTB in
``conf_<n>/protocol_<k>/qe/{n+1,n-1}``, derives S0/S1/T1/ΔE_ST from the orbital
energies (protocol/qe.py), picks the reference ("mixed" rule) and classifies the
singlet-triplet gap.

The step energy (used for pruning and populations) is the QE S0 energy from N+1
(N-1 when N+1 failed), the same reference for every conformer when possible;
thermochemical corrections are copied from the previous step.
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Dict

import numpy as np
from ase import Atoms

from enan_calculators._gxtb import GxtbCalculator
from ensemble_analyzer.conformer.energy_data import (
    EnergyRecord, compute_rotational_constants, copy_thermochemical_corrections,
)
from ensemble_analyzer.conformer.property_data import PropertyRecord
from ensemble_analyzer.protocol import qe

SIDES = {"n+1": -1, "n-1": +1}       # charge change of the reference doublet


class QERunner:
    def __init__(self, executor):
        self.executor = executor
        self.log = executor.logger

    def _doublet(self, conf, protocol, side: str, base: Path, cpu: int):
        calc = GxtbCalculator(
            directory=str(base / side),
            charge=protocol.charge + SIDES[side],
            uhf=1,
            method=protocol.functional or "g-xTB",
            spinpol=True,
            cpu=cpu,
        )
        atoms = Atoms(symbols="".join(conf.atoms), positions=np.asarray(conf.last_geometry, dtype=float))
        atoms.calc = calc
        atoms.get_potential_energy()
        return calc.output

    def run(self, conf, protocol, cpu: int) -> bool:
        start = time.perf_counter()
        settings = protocol.qe
        base = Path(conf.folder) / f"protocol_{protocol.number}" / "qe"
        tag = f"Conf {conf.number} QE"
        sides = tuple(SIDES) if settings["reference"] == "mixed" else (settings["reference"],)

        values: Dict[str, Dict[str, float]] = {}
        s2: Dict[str, float] = {}
        for side in sides:
            try:
                output = self._doublet(conf, protocol, side, base, cpu)
                values[side] = qe.from_output(output, side)
                if output.s2() is not None:
                    s2[side] = output.s2()
            except Exception as err:
                self.log.warning(f"{tag}: {side.upper()} doublet failed: {err}")
        if not values:
            self.log.warning(f"{tag}: no QE reference converged – deactivating")
            conf.active = False
            return False

        chosen, note = qe.choose(values, settings)
        if chosen not in values:
            self.log.warning(f"{tag}: reference {chosen.upper()} not available – deactivating")
            conf.active = False
            return False
        v = values[chosen]
        label = qe.classify(v["dEST_eV"], settings["classify"])
        energy = values["n+1"]["E_S0"] if "n+1" in values else values["n-1"]["E_S0"]
        if "n+1" not in values and settings["reference"] != "n-1":
            self.log.warning(f"{tag}: step energy from the N-1 S0 (N+1 failed): not on the same footing "
                             "as the other conformers")

        n = str(protocol.number)
        elapsed = time.perf_counter() - start
        conf.energies.add(n, EnergyRecord(E=energy, time=elapsed, calculator="gxtb"))
        compute_rotational_constants(conf, n)
        copy_thermochemical_corrections(conf, protocol.number)

        record = {"E_S0": v["E_S0"], "S1_eV": v["S1_eV"], "T1_eV": v["T1_eV"], "dEST_eV": v["dEST_eV"]}
        for side, vals in values.items():
            key = side.replace("+", "p").replace("-", "m")          # n+1 -> np1, n-1 -> nm1
            record.update({f"S1_eV_{key}": vals["S1_eV"], f"T1_eV_{key}": vals["T1_eV"],
                           f"dEST_eV_{key}": vals["dEST_eV"]})
            if side in s2:
                record[f"S2_{key}"] = s2[side]
        conf.properties.add(protocol.number, PropertyRecord(
            kind="qe", values=record,
            labels={"reference": chosen, "class": label, "note": note},
            output=str(base),
        ))

        self.log.info(
            f"{tag} ({chosen.upper()}{', ' + note if note else ''}): S1 {v['S1_eV']:.3f} eV, "
            f"T1 {v['T1_eV']:.3f} eV, ΔE_ST {v['dEST_eV']:+.3f} eV [{label}]"
        )
        data = conf.energies[n]
        self.log.calculation_success(
            conformer_id=conf.number, protocol_number=protocol.number,
            energy=data.E, gibbs=data.G, frequencies=data.Freq, elapsed_time=elapsed,
        )
        return True
