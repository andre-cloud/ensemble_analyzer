"""End-of-step report: the ``output.out`` block of a protocol step and ``step_<n>.json``.

The block and the JSON are built from the same data. A list of sections
(``SECTIONS``) decides what a step shows: every section checks whether it
applies to the step, logs its table or lines and returns its part of the JSON.

    energies         ∆G/∆E, populations, B, imaginary frequencies, internals, clusters
    excited_states   TD-DFT roots: S1, brightest, |R| max, E max
    nmr              one row per nucleus, details in nmr_p<n>.out
    qe               QE-g-xTB / g-xTB ΔSCF table (qe_report)
    autodscf         ΔSCF spectrum lines, ORCA AutoDeltaSCF (autodscf_report)
    spectra          one line per convoluted spectrum
    warnings         one line with the per-conformer events of the step
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from ensemble_analyzer.constants import EH_TO_KCAL, boltzmann_distribution
from ensemble_analyzer.io_utils import write_json
from ensemble_analyzer._managers import tddft_report

INTERNAL_UNITS = {2: "Å", 3: "°", 4: "°"}


# ---------------------------------------------------------------------------
# Header of a step
# ---------------------------------------------------------------------------

def step_type(protocol) -> str:
    """Short name of what a step computes, e.g. ``OPT+FREQ``, ``FREQ (TS)``, ``SP + TD-DFT (UV, ECD)``."""
    if getattr(protocol, "qe", None):
        return protocol.calculation_level
    level = protocol.calculation_level
    if getattr(protocol, "ts", False):
        level += " (TS)"
    extras = []
    if getattr(protocol, "deltascf", None):
        extras.append("ΔSCF")
    elif getattr(protocol, "nroots", None):
        extras.append("TD-DFT")
    if isinstance(getattr(protocol, "nmr", None), dict):
        nuclei = protocol.nmr.get("nuclei") or []
        extras.append("NMR" + (f" ({', '.join(nuclei)})" if nuclei else ""))
    return " + ".join([level] + extras)


def step_header(protocol, cpu: Optional[int] = None) -> Tuple[str, Optional[str]]:
    """Rest of the title line and the second header line of a step."""
    split = " | "
    method = protocol.functional or ""
    if protocol.basis:
        method += f"/{protocol.basis}"
    if getattr(protocol, "task", None):
        method += f" ({protocol.task})"
    parts = [method or "-", str(protocol.calculator)]
    if getattr(protocol, "solvent", None):
        parts.append(repr(protocol.solvent))
    parts.append(f"charge {protocol.charge}, mult {protocol.mult}")
    sub = []
    if protocol.cpu_per_job and cpu and protocol.cpu_per_job < cpu:
        sub.append(f"{cpu // protocol.cpu_per_job} jobs at a time, {protocol.cpu_per_job} CPU each")
    if getattr(protocol, "nroots", None):
        sub.append(f"nroots {protocol.nroots}")
    if protocol.comment:
        sub.append(str(protocol.comment))
    return split.join(parts), (split.join(sub) or None)


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

def _finite(x) -> bool:
    return x is not None and not (isinstance(x, float) and np.isnan(x))


def _num(x):
    """JSON-friendly number (None for NaN / missing)."""
    if x is None:
        return None
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return None if np.isnan(x) else x


def _jsonable(obj):
    """Plain JSON types only: numpy values to Python, NaN to None, anything else to its text."""
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [_jsonable(v) for v in obj.tolist()]
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        return None if np.isnan(obj) else float(obj)
    if obj is None or isinstance(obj, str):
        return obj
    return str(obj)


@dataclass
class StepReport:
    """Everything the report of one step needs; ``render`` logs it and writes the JSON."""

    conformers: Sequence
    protocol: object
    logger: object
    temperature: float
    entered: List[int]                                   # conformers that entered the step
    failed: Dict[int, str] = field(default_factory=dict)  # conformer -> reason
    pruning: Optional[object] = None                      # PruningManager after prune_ensemble
    cluster_removed: List[int] = field(default_factory=list)
    spectra: List[Dict] = field(default_factory=list)
    nmr: Optional[object] = None                          # NMRStepResult
    folder: Path = Path(".")
    data: Dict = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)

    @property
    def step(self) -> str:
        return str(self.protocol.number)

    def active(self) -> List:
        confs = [c for c in self.conformers if c.active and self.step in c.energies]
        return sorted(confs, key=lambda c: (np.nan_to_num(c.energies[self.step].Erel, nan=np.inf), c.number))

    # -- rendering -------------------------------------------------------------

    def render(self) -> str:
        """Log every section that applies and write ``step_<n>.json``; return its file name."""
        notes = self.logger.pop_notes()
        self.data = {
            "protocol": self.protocol.number,
            "type": step_type(self.protocol),
            "level": self.level,
            "calculator": str(self.protocol.calculator),
            "charge": self.protocol.charge,
            "mult": self.protocol.mult,
            "temperature": self.temperature,
            "n_in": len(self.entered),
            "n_out": len(self.active()),
        }
        for section in SECTIONS:
            try:
                section(self, notes)
            except Exception as e:  # a report must never stop the workflow
                self.logger.error(f"{section.__name__} report of protocol {self.protocol.number} failed: {e}")
        self.data["warnings"] = self.warnings
        fname = f"step_{self.protocol.number}.json"
        with open(Path(self.folder) / fname, "w") as f:
            write_json(_jsonable(self.data), f, indent=4)
        return fname

    @property
    def level(self) -> str:
        p = self.protocol
        return f"{p.functional}/{p.basis}" if p.basis else str(p.functional)

    def summary_row(self, elapsed: float) -> Dict:
        """Row of the end-of-run summary."""
        return {"step": self.protocol.number, "type": step_type(self.protocol), "level": self.level,
                "n_in": len(self.entered), "n_out": len(self.active()), "time": elapsed,
                "warnings": len(self.warnings) or None}


# ---------------------------------------------------------------------------
# Sections
# ---------------------------------------------------------------------------

def _thermo_source(rep: StepReport, conf) -> Optional[int]:
    """Earlier step the thermal correction of ``conf`` comes from (SP steps), None when computed here."""
    if rep.protocol.freq:
        return None
    g_e = conf.energies[rep.step].G_E
    if not _finite(g_e):
        return None
    for p in range(int(rep.protocol.number) - 1, -1, -1):
        if str(p) in conf.energies and conf.energies[str(p)].G_E == g_e:
            return p
    return None


def section_energies(rep: StepReport, notes: Dict) -> None:
    log, step = rep.logger, rep.step
    confs = rep.active()
    if not confs:
        return
    recs = [c.energies[step] for c in confs]
    E = np.array([r.E for r in recs], dtype=float)
    G = np.array([r.G for r in recs], dtype=float)
    uses_g = bool(np.all(np.isfinite(G)))
    dE = (E - E.min()) * EH_TO_KCAL

    headers = ["Conf"]
    cols: List[List[str]] = [[str(c.number) for c in confs]]
    if uses_g:
        headers += ["∆G [kcal/mol]", "Pop [%]", "∆E [kcal/mol]"]
        cols += [[f"{r.Erel:.2f}" for r in recs], [f"{r.Pop:.2f}" for r in recs], [f"{x:.2f}" for x in dE]]
    else:
        headers += ["∆E [kcal/mol]", "Pop [%]"]
        cols += [[f"{r.Erel:.2f}" for r in recs], [f"{r.Pop:.2f}" for r in recs]]

    if any(_finite(r.B) and r.B != 1 for r in recs):
        headers.append("B [cm⁻¹]")
        cols.append([f"{r.B:.5f}" if _finite(r.B) and r.B != 1 else "-" for r in recs])

    freqs = [np.asarray(r.Freq) if isinstance(r.Freq, np.ndarray) and r.Freq.size else None for r in recs]
    if any(f is not None for f in freqs):
        if rep.protocol.ts:
            headers.append("ν‡ [cm⁻¹]")
            cols.append([f"{f.min():.2f}" if f is not None and f.min() < 0 else "-" for f in freqs])
        else:
            headers.append("imag")
            cols.append([str(int((f < 0).sum())) if f is not None else "-" for f in freqs])

    internals = list(rep.protocol.monitor_internals or [])
    if internals:
        values = [c.create_log(protocol_number=rep.protocol.number, monitor_internals=internals)[9:] for c in confs]
        for k, (name, idx) in enumerate(zip(rep.protocol.verbal_internals(), internals)):
            unit = INTERNAL_UNITS[len(idx)]
            headers.append(f"{name} [{unit}]")
            cols.append([f"{v[k]:.3f}" if unit == "Å" else f"{v[k]:.1f}" for v in values])

    if any(c.cluster is not None for c in confs):
        headers.append("Cluster")
        cols.append([str(c.cluster) if c.cluster is not None else "-" for c in confs])

    log.table(None, list(map(list, zip(*cols))), headers)

    quantity = "G" if uses_g else "E"
    src = _thermo_source(rep, confs[0]) if uses_g else None
    if src is not None:
        quantity = f"G = E(step {step}) + (G-E)(step {src})"
    log.info("")
    log.info(f"Population: Boltzmann on {quantity} at {rep.temperature:.2f} [K] over {len(confs)} active conformers")
    if rep.protocol.read_population not in (None, False, ""):
        log.info(f"Spectra weighted with the populations of step {rep.protocol.read_population}")

    averages = {}
    zpve = np.array([r.zpve for r in recs], dtype=float)
    H = np.array([r.H for r in recs], dtype=float)
    for key, values in (("E", E), ("E+ZPVE", E + zpve), ("H", E + H), ("G", G)):
        if np.all(np.isfinite(values)):
            _, w = boltzmann_distribution(values, rep.temperature)
            averages[key] = float(np.sum(values * w))
    if averages:
        log.info("Boltzmann averages: " + f" {log.SPLIT} ".join(f"{k} = {v:.6f}" for k, v in averages.items()) + " [Eh]")

    pruned_by = rep.pruning.pruned_by() if rep.pruning is not None else {}
    conformers = {}
    for c in rep.conformers:
        if c.number not in rep.entered:
            continue
        r = c.energies[step] if step in c.energies else None
        reason = rep.failed.get(c.number) or pruned_by.get(c.number)
        if reason is None and c.number in rep.cluster_removed:
            reason = "cluster"
        if reason is None and not c.active:
            reason = "deactivated"
        entry = {"active": bool(c.active), "removed_by": None if c.active else reason}
        if r is not None:
            freq = r.Freq if isinstance(r.Freq, np.ndarray) else None
            entry.update(E=_num(r.E), G=_num(r.G), H=_num(r.H), zpve=_num(r.zpve), G_E=_num(r.G_E),
                         B=_num(r.B) if r.B != 1 else None, Erel=_num(r.Erel), Pop=_num(r.Pop), time=_num(r.time),
                         imag=[float(x) for x in freq[freq < 0]] if freq is not None else None)
        if c.cluster is not None:
            entry["cluster"] = int(c.cluster)
        conformers[str(c.number)] = entry
    rep.data.update(population_from=quantity, conformers=conformers, averages_Eh=averages)
    if rep.pruning is not None:
        rep.data["pruning"] = rep.pruning.as_json()
    if rep.cluster_removed:
        rep.data.setdefault("pruning", {})["cluster"] = sorted(rep.cluster_removed)

    if rep.protocol.ts and any(f is not None for f in freqs):
        bad = [c.number for c, f in zip(confs, freqs) if f is not None and int((f < 0).sum()) != 1]
        n_ok = sum(1 for f in freqs if f is not None) - len(bad)
        log.info(f"TS check: {n_ok}/{sum(1 for f in freqs if f is not None)} conformers with exactly one imaginary frequency")
        if bad:
            rep.warnings.append(f"TS without exactly one imaginary frequency: CONF {', '.join(f'{n:03d}' for n in bad)}")


def section_excited_states(rep: StepReport, notes: Dict) -> None:
    p = rep.protocol
    if getattr(p, "deltascf", None) or getattr(p, "qe", None):
        return
    confs = rep.active()
    res = tddft_report.analyse(confs, int(p.number))
    if res is None:
        return
    log = rep.logger
    pop = {c.number: c.energies[rep.step].Pop for c in confs}
    has_ecd = res["has_ecd"]
    rows = []
    for c in confs:
        v = res["conformers"].get(c.number)
        if v is None:
            continue
        row = [str(c.number), f"{pop[c.number]:.2f}", f"{v['S1_eV']:.3f} ({v['S1_f']:.3f})",
               f"{v['bright_eV']:.3f} ({v['bright_f']:.3f})"]
        if has_ecd:
            row.append(f"{v['Rmax_eV']:.3f} ({v['Rmax_R']:+.1f})" if "Rmax_eV" in v else "-")
        row += [str(v["n_roots"]), f"{v['E_max_eV']:.2f}"]
        rows.append(row)
    headers = ["Conf", "Pop [%]", "S1 [eV] (f)", "Brightest [eV] (f)"]
    if has_ecd:
        headers.append("|R| max [eV] (R)")
    headers += ["Roots", "E max [eV]"]
    log.table("Excited states", rows, headers)

    w = np.array([pop[n] for n in res["conformers"]], dtype=float)
    if np.all(np.isfinite(w)) and w.sum() > 0:
        w = w / w.sum()
        s1 = float(np.sum(w * [v["S1_eV"] for v in res["conformers"].values()]))
        br = float(np.sum(w * [v["bright_eV"] for v in res["conformers"].values()]))
        log.info("")
        log.info(f"Boltzmann averages: S1 = {s1:.3f} [eV] {log.SPLIT} brightest = {br:.3f} [eV]")
        res["boltzmann_average"] = {"S1_eV": s1, "bright_eV": br}
    rep.data["excited_states"] = {**res, "conformers": {str(k): v for k, v in res["conformers"].items()},
                                  "units": "eV, f (dipole length), R as printed by the program"}


def section_nmr(rep: StepReport, notes: Dict) -> None:
    res = rep.nmr
    if res is None:
        return
    from ensemble_analyzer._nmr.analysis import J_TABLE_THRESHOLD
    log = rep.logger
    nuclei = sorted({g.nucleus for g in res.groups} | set(res.references))
    rows = []
    for nuc in nuclei:
        groups = [g for g in res.groups if g.nucleus == nuc and g.delta is not None]
        deltas = [g.delta for g in groups]
        atoms = {i for i, n in res.nucleus_of.items() if n == nuc}
        n_j = sum(1 for (a, b), v in res.j.items() if abs(v) >= J_TABLE_THRESHOLD and (a in atoms or b in atoms))
        ref = res.references.get(nuc, {})
        sp = res.spectra.get(nuc) or {}
        exp = (f"shift {sp['shift_ppm']:+.3f} [ppm], similarity {sp['similarity']:.1f} [%]"
               if sp.get("similarity") is not None else "-")
        rows.append([nuc, f"{ref['sigma']:.3f}" if "sigma" in ref else "-", str(len(groups)),
                     f"{min(deltas):.2f} – {max(deltas):.2f}" if deltas else "-", str(n_j) if n_j else "-", exp])
    n_conf = sum(1 for w in res.weights.values() if w > 0)
    log.table(f"NMR (Boltzmann average over {n_conf} conformers)", rows,
              ["Nucleus", "σ_ref [ppm]", "Signals", "δ range [ppm]", f"J (|J| ≥ {J_TABLE_THRESHOLD} [Hz])",
               "Experimental"])
    log.info("")
    log.info(f"Details: nmr_p{rep.protocol.number}.out {log.SPLIT} nmr_p{rep.protocol.number}.json")
    rep.data["nmr"] = {"files": [f"nmr_p{rep.protocol.number}.out", f"nmr_p{rep.protocol.number}.json"],
                       "conformers": n_conf, "spectra": res.spectra}


def section_qe(rep: StepReport, notes: Dict) -> None:
    p = rep.protocol
    if not (isinstance(getattr(p, "qe", None), dict)
            or (getattr(p, "deltascf", None) and str(p.calculator).lower() == "gxtb")):
        return
    from ensemble_analyzer._managers.qe_report import process_qe_step
    summary = process_qe_step(rep.conformers, p, rep.logger, rep.temperature, folder=rep.folder)
    if summary:
        rep.data["excited_states"] = {"file": f"{'qe' if p.qe else 'deltascf'}_summary_protocol_{p.number}.json",
                                      "boltzmann_average": summary["boltzmann_average"]}


def section_autodscf(rep: StepReport, notes: Dict) -> None:
    from ensemble_analyzer.protocol.deltascf import is_spectrum
    if not is_spectrum(rep.protocol):
        return
    from ensemble_analyzer._managers.autodscf_report import process_autodscf_step
    data = process_autodscf_step(rep.conformers, rep.protocol, rep.logger)
    if data:
        rep.data["excited_states"] = data


def section_spectra(rep: StepReport, notes: Dict) -> None:
    rep.logger.spectra_lines(rep.spectra)
    if rep.spectra:
        rep.data["spectra"] = {r["graph_type"]: {k: v for k, v in r.items() if k != "graph_type"}
                               for r in rep.spectra}


def section_warnings(rep: StepReport, notes: Dict) -> None:
    n_in = len(rep.entered)
    texts = []
    failed = sorted(set(rep.failed) | set(notes.get("failed", [])))
    if failed:
        texts.append(f"{len(failed)}/{n_in} failed (CONF {', '.join(f'{n:03d}' for n in failed)})")
    if notes.get("no_thermo"):
        ids = notes["no_thermo"]
        texts.append(f"{len(ids)}/{n_in} conformers without previous thermochemistry, weighted on E "
                     f"(CONF {', '.join(f'{n:03d}' for n in ids[:12])}{', …' if len(ids) > 12 else ''})")
    if notes.get("ml_retry"):
        ids = notes["ml_retry"]
        texts.append(f"{len(ids)}/{n_in} ML optimisations retried with half maxstep "
                     f"(CONF {', '.join(f'{n:03d}' for n in ids)})")
    rep.warnings = texts + rep.warnings
    if rep.warnings:
        rep.logger.info("")
        rep.logger.warning("Warnings: " + "; ".join(rep.warnings))


SECTIONS: List[Callable[[StepReport, Dict], None]] = [
    section_energies, section_excited_states, section_nmr, section_qe, section_autodscf, section_spectra, section_warnings,
]
