"""
ΔSCF absorption spectrum of one conformer with ORCA >= 7 (Compound AutoDeltaSCF).

Called by CalculationExecutor for a step with ``deltascf`` and ``nroots``.
The step calculator (functional, basis, dispersion, solvent, ``%pal``,
``%maxcore``, ``add_input``) gives the keywords of every Compound step; the
input and the screening of the lines are in ``protocol/autodscf.py``.

Files: ``<conf>/protocol_<n>/autodscf/`` (input, geometry, Compound jobs,
``states.json``); the output is copied to ``<conf>_p<n>_orca.out`` and parsed
by get_conf_parameters (energy, geometry and dipole of the ground-state step).
Only the kept singlet lines are stored as the UV spectrum; no ECD is produced.
The whole Compound job is one unit: a crash reruns it from scratch.
"""

from __future__ import annotations

import copy
import json
import re
import shutil
import time
from pathlib import Path
from typing import List

import numpy as np

from ensemble_analyzer.conformer.property_data import PropertyRecord
from ensemble_analyzer.conformer.spectral_data import SpectralRecord
from ensemble_analyzer.protocol import autodscf as ad


class AutoDeltaSCFRunner:
    def __init__(self, executor):
        self.executor = executor
        self.log = executor.logger

    def _step_calculator(self, protocol, conf, cpu: int):
        p = copy.copy(protocol)          # no __post_init__: keeps Solvent etc.
        p.nroots = None
        p.deltascf = None
        p.read_orbitals = ""
        p.nmr = None
        p.opt = p.freq = p.ts = False
        return p.get_calculator(cpu=cpu, conf=conf)

    def _moread(self, conf, protocol):
        ref = protocol.deltascf.get("reference_step")
        if ref is None:
            return None
        gbw = (Path(conf.folder) / f"protocol_{ref}" / "orca.gbw").resolve()
        if not gbw.exists():
            self.log.warning(f"Conf {conf.number}: {gbw} not found, ground state from the default guess")
            return None
        return str(gbw)

    def run(self, conf, protocol, cpu: int) -> bool:
        from ensemble_analyzer._parser_parameter import get_conf_parameters

        settings = protocol.deltascf
        tag = f"Conf {conf.number} ΔSCF spectrum"
        step_dir = Path(conf.folder) / f"protocol_{protocol.number}"
        run_dir = step_dir / "autodscf"
        run_dir.mkdir(parents=True, exist_ok=True)

        calc, label = self._step_calculator(protocol, conf, cpu)
        geometry = np.asarray(conf.last_geometry, dtype=float)
        xyz = run_dir / "geom.xyz"
        xyz.write_text(f"{len(conf.atoms)}\nconf {conf.number}\n" + "".join(
            f"{a} {x:.8f} {y:.8f} {z:.8f}\n" for a, (x, y, z) in zip(conf.atoms, geometry)))
        text = ad.build_input(
            simple=calc.parameters["orcasimpleinput"], blocks=calc.parameters.get("orcablocks", ""),
            xyz=xyz.name, charge=int(protocol.charge), nroots=protocol.nroots,
            energy_interval=settings.get("energy_interval"), spin_purify=bool(settings.get("spin_purify")),
            rohf=bool(settings.get("rohf")), gmh=bool(settings.get("gmh")),
            moread=self._moread(conf, protocol),
        )
        produced = run_dir / calc.template.outputname
        stem = Path(calc.template.inputname).stem
        for stale in [produced, *run_dir.glob(f"{stem}_Compound_*")]:   # a previous (crashed) run
            stale.unlink(missing_ok=True)
        (run_dir / calc.template.inputname).write_text(text)

        start = time.perf_counter()
        calc.directory = str(run_dir)
        try:
            calc.template.execute(run_dir, calc.profile)
        except Exception as err:           # ORCA reports most errors in the output
            self.log.warning(f"{tag}: ORCA exited with an error: {err}")
        elapsed = time.perf_counter() - start

        if not produced.exists():
            self.log.warning(f"{tag}: ORCA wrote no output – deactivating")
            conf.active = False
            return False
        output = step_dir / f"{conf.number}_p{protocol.number}_{label}.out"
        shutil.copy(produced, output)
        gs_gbw = run_dir / f"{Path(calc.template.inputname).stem}_Compound_1.gbw"
        if gs_gbw.exists():                 # ground-state orbitals, for a later read_orbitals
            shutil.copy(gs_gbw, step_dir / "orca.gbw")

        out_text = produced.read_text(errors="replace")
        try:
            states = ad.parse_states(out_text)
        except ValueError as err:
            version = re.search(r"Program Version (\d+)", out_text)
            if version and int(version.group(1)) < 7:
                err = f"ORCA {version.group(1)} has no AutoDeltaSCF: a ΔSCF spectrum needs ORCA >= 7"
            self.log.warning(f"{tag}: {err} – deactivating (see {produced})")
            conf.active = False
            return False
        ad.screen(states, ad.failed_steps(out_text),
                  min_gap_ev=settings["min_gap_ev"], dup_tol_ev=settings["dup_tol_ev"])

        cfg = self.executor.config
        ok = get_conf_parameters(
            conf=conf, number=protocol.number, output=str(output.resolve()), p=protocol, time=elapsed,
            temp=cfg.temperature, log=self.log, linear=cfg.linear, cut_off=cfg.cut_off,
            alpha=cfg.alpha, P=cfg.P,
        )
        if not ok:
            return False
        store(conf, protocol.number, states, str(output.resolve()))
        (run_dir / "states.json").write_text(json.dumps([s.as_dict() for s in states], indent=2))

        singlets = [s for s in states if s.mult == 1]
        kept = [s for s in singlets if s.kept]
        for s in singlets:
            if not s.kept:
                self.log.warning(f"{tag}: line at {s.energy_ev:.3f} eV ({s.occupation}) dropped: {s.note}")
        if not kept:
            self.log.warning(f"{tag}: no usable excited state – no UV lines for this conformer")
        data = conf.energies[str(protocol.number)]
        self.log.calculation_success(
            conformer_id=conf.number, protocol_number=protocol.number,
            energy=data.E, gibbs=data.G, frequencies=data.Freq, elapsed_time=elapsed,
        )
        self.log.debug(f"{tag}: {len(kept)}/{len(singlets)} singlet lines kept" +
                      (f", up to {max(s.energy_ev for s in kept):.2f} eV" if kept else ""))
        return True


def store(conf, number: int, states: List[ad.DSCFState], output: str) -> None:
    """UV sticks (kept singlets, no ECD) and the per-state table as a property record."""
    sticks = ad.sticks(states)
    record = SpectralRecord(X=sticks[:, 0], Y=sticks[:, 1]) if sticks.size \
        else SpectralRecord(X=np.zeros(1), Y=np.zeros(1))
    conf.graphs_data.add(protocol_number=number, graph_type="UV", record=record)
    conf.graphs_data.data.get(int(number), {}).pop("ECD", None)   # ΔSCF gives no rotatory strengths

    values, labels = {}, {}
    singlets = sorted((s for s in states if s.mult == 1), key=lambda s: s.energy_ev)
    for i, s in enumerate(singlets, 1):
        values[f"E{i}_eV"] = s.energy_ev
        values[f"f{i}"] = s.fosc
        if s.gmh_ev is not None:
            values[f"GMH{i}_eV"] = s.gmh_ev
        labels[f"occ{i}"] = s.occupation or ""
        labels[f"kept{i}"] = "yes" if s.kept else s.note
    kept = [s.energy_ev for s in singlets if s.kept]
    values["n_kept"] = len(kept)
    values["n_lines"] = len(singlets)
    values["E_max_eV"] = max(kept) if kept else 0.0
    conf.properties.add(number, PropertyRecord(kind="autodscf", values=values, labels=labels, output=output))
