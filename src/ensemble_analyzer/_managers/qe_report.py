"""End-of-step report of a ``qe`` (QE-g-xTB) protocol step.

One table with S1, T1 and ΔE_ST of every active conformer, their Boltzmann
average and the count of positive (P), near-zero (NZ) and inverted (N) gaps;
the same numbers go to ``qe_summary_protocol_<n>.json``.

Boltzmann weights: G (else E) of ``population_from``, by default the closest
earlier step that every reported conformer has; this step's QE S0 energy when
there is none.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

from ensemble_analyzer.constants import boltzmann_distribution
from ensemble_analyzer.io_utils import write_json
from ensemble_analyzer.protocol import qe

COLUMNS = (("S1_eV", "S1 [eV]"), ("T1_eV", "T1 [eV]"), ("dEST_eV", "ΔE_ST [eV]"),
           ("dEST_eV_np1", "ΔE_ST(N+1)"), ("dEST_eV_nm1", "ΔE_ST(N-1)"))
AVERAGED = ("S1_eV", "T1_eV", "dEST_eV")


def _energy(conf, step: int) -> float:
    rec = conf.energies[str(step)] if str(step) in conf.energies else None
    if rec is None:
        return np.nan
    return rec.G if not np.isnan(rec.G) else rec.E


def populations(confs: Sequence, protocol, temperature: float) -> Tuple[np.ndarray, str]:
    """Boltzmann weights of ``confs`` and a description of where they come from."""
    src = (protocol.qe or {}).get("population_from")
    candidates = [src] if src is not None else list(range(int(protocol.number) - 1, -1, -1))
    for step in candidates:
        energies = np.array([_energy(c, step) for c in confs], dtype=float)
        if energies.size and not np.isnan(energies).any():
            _, pop = boltzmann_distribution(energies, temperature)
            return pop, f"G (else E) of step {step}"
    energies = np.array([c.energies[str(protocol.number)].E for c in confs], dtype=float)
    _, pop = boltzmann_distribution(energies, temperature)
    return pop, f"QE S0 energy of step {protocol.number}"


def process_qe_step(conformers: Sequence, protocol, logger, temperature: float,
                    folder: Path = Path(".")) -> Optional[Dict]:
    """Log the per-conformer table and the Boltzmann average; return the summary dict."""
    confs = [c for c in conformers if c.active and protocol.number in c.properties
             and c.properties.get(protocol.number).kind in ("qe", "deltascf")]
    if not confs:
        logger.warning(f"No QE results to report for protocol {protocol.number}")
        return None
    pop, weights = populations(confs, protocol, temperature)
    records = [c.properties.get(protocol.number) for c in confs]
    cols = [(k, lab) for k, lab in COLUMNS if any(k in r.values for r in records)]

    def cell(values: Dict[str, float], key: str) -> str:
        if key not in values:
            return "-"
        return f"{values[key]:+.3f}" if key.startswith("dEST") else f"{values[key]:.3f}"

    rows = [[f"Conf {c.number}", f"{100 * p:.2f}", r.labels.get("reference", "").upper()]
            + [cell(r.values, k) for k, _ in cols] + [r.labels.get("class", "")]
            for c, p, r in zip(confs, pop, records)]
    method = f"{'QE' if protocol.qe else 'Δ'}{'-' if protocol.qe else ''}{protocol.functional or 'g-xTB'}"
    logger.table(title=f"{method} excited states of the active conformers",
                 data=rows, headers=["Conformer", "Pop [%]", "Ref"] + [lab for _, lab in cols] + ["Class"],
                 width=50, char="*")

    avg = {}
    for k in AVERAGED:
        have = np.array([k in r.values for r in records])
        if have.any():
            w = pop[have] / pop[have].sum()
            avg[k] = float(np.sum(w * np.array([r.values[k] for r in records if k in r.values])))
    if "dEST_eV" not in avg:
        logger.warning(f"No ΔE_ST available for protocol {protocol.number}")
        return None
    bounds = (protocol.qe or qe.DEFAULTS)["classify"]
    avg_class = qe.classify(avg["dEST_eV"], bounds)
    counts = {cls: sum(r.labels.get("class") == cls for r in records) for cls in ("P", "NZ", "N")}
    weight_by_class = {cls: float(sum(p for p, r in zip(pop, records) if r.labels.get("class") == cls))
                       for cls in ("P", "NZ", "N")}
    logger.table(
        title=f"Boltzmann-averaged {method} excited states",
        data=[[f"{temperature:.2f}", weights, f"{avg['S1_eV']:.3f}", f"{avg['T1_eV']:.3f}",
               f"{avg['dEST_eV']:+.3f}", avg_class]],
        headers=["T [K]", "weights", "S1 [eV]", "T1 [eV]", "ΔE_ST [eV]", "Class"],
        width=50, char="*",
    )
    logger.info(
        f"ΔE_ST classes (N < {bounds[0]:+.2f} eV ≤ NZ ≤ {bounds[1]:+.2f} eV < P): "
        + f" {logger.SPLIT} ".join(f"{cls} {counts[cls]} conf. ({100 * weight_by_class[cls]:.1f}%)"
                                   for cls in ("N", "NZ", "P"))
    )

    summary = {
        "protocol": protocol.number, "method": method,
        "temperature": temperature, "weights": weights, "units": "eV (E_S0 in Eh)",
        "classify_bounds_ev": list(bounds),
        "conformers": {str(c.number): {"population": float(p), **r.values, **r.labels}
                       for c, p, r in zip(confs, pop, records)},
        "boltzmann_average": {**avg, "class": avg_class},
        "counts": counts, "population_by_class": weight_by_class,
        "citation": qe.CITATION,
    }
    out = Path(folder) / f"{'qe' if protocol.qe else 'deltascf'}_summary_protocol_{protocol.number}.json"
    with open(out, "w") as f:
        write_json(summary, f, indent=4)
    logger.debug(f"QE summary written to {out}")
    return summary
