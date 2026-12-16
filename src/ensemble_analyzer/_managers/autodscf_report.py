"""End-of-step report of a ΔSCF spectrum step (deltascf + nroots, ORCA AutoDeltaSCF).

One table with the lines of every active conformer (lowest singlet, brightest
line, kept/computed lines, highest kept energy) and ``autodscf_summary_protocol_<n>.json``
with every line. The Boltzmann-weighted spectrum is built by graph.py from the
UV sticks.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional, Sequence

import numpy as np

from ensemble_analyzer.io_utils import write_json


def _lines(record) -> list:
    n = int(record.values.get("n_lines", 0))
    out = []
    for i in range(1, n + 1):
        if f"E{i}_eV" in record.values:
            out.append({"E_eV": record.values[f"E{i}_eV"], "fosc": record.values[f"f{i}"],
                        "GMH_eV": record.values.get(f"GMH{i}_eV"), "occupation": record.labels.get(f"occ{i}", ""),
                        "kept": record.labels.get(f"kept{i}", "") == "yes",
                        "note": "" if record.labels.get(f"kept{i}") == "yes" else record.labels.get(f"kept{i}", "")})
    return out


def process_autodscf_step(conformers: Sequence, protocol, logger, folder: Path = Path(".")) -> Optional[Dict]:
    confs = [c for c in conformers if c.active and protocol.number in c.properties
             and c.properties.get(protocol.number).kind == "autodscf"]
    if not confs:
        logger.warning(f"No ΔSCF spectrum results for protocol {protocol.number}")
        return None
    pops = np.array([getattr(c.energies[str(protocol.number)], "Pop", np.nan) for c in confs], dtype=float)

    rows, per_conf = [], {}
    for c, pop in zip(confs, pops):
        rec = c.properties.get(protocol.number)
        lines = _lines(rec)
        kept = [ln for ln in lines if ln["kept"]]
        s1 = kept[0] if kept else None
        bright = max(kept, key=lambda ln: ln["fosc"]) if kept else None
        rows.append([f"Conf {c.number}", "-" if np.isnan(pop) else f"{pop:.2f}",   # Pop is already in %
                     f"{s1['E_eV']:.3f} ({s1['fosc']:.3f})" if s1 else "-",
                     f"{bright['E_eV']:.3f} ({bright['fosc']:.3f})" if bright else "-",
                     f"{len(kept)}/{len(lines)}", f"{rec.values.get('E_max_eV', 0):.2f}"])
        per_conf[str(c.number)] = {"population": None if np.isnan(pop) else float(pop) / 100, "lines": lines,
                                   "E_max_eV": rec.values.get("E_max_eV", 0.0)}
    logger.table(title="ΔSCF spectrum (ORCA AutoDeltaSCF) of the active conformers", data=rows,
                 headers=["Conformer", "Pop [%]", "S1 [eV] (f)", "Brightest [eV] (f)", "Kept", "E max [eV]"],
                 width=50, char="*")

    summary = {"protocol": protocol.number, "method": f"ΔSCF {protocol.functional}/{protocol.basis}",
               "spin_purify": protocol.deltascf.get("spin_purify"), "rohf": protocol.deltascf.get("rohf"),
               "units": "eV, fosc (dipole length)", "conformers": per_conf}
    out = Path(folder) / f"autodscf_summary_protocol_{protocol.number}.json"
    with open(out, "w") as f:
        write_json(summary, f, indent=4)
    logger.debug(f"ΔSCF spectrum summary written to {out}")
    return summary
