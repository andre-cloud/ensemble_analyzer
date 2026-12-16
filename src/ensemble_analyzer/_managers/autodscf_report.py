"""Section of the step report for a ΔSCF spectrum step (deltascf + nroots, ORCA AutoDeltaSCF).

One table with the lines of every active conformer (lowest singlet, brightest
line, kept/computed lines, highest kept energy); every line goes to
``step_<n>.json``. The Boltzmann-weighted spectrum is built by graph.py from the
UV sticks.
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence

import numpy as np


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


def process_autodscf_step(conformers: Sequence, protocol, logger) -> Optional[Dict]:
    """Log the ΔSCF spectrum table of a step and return its part of ``step_<n>.json``."""
    confs = [c for c in conformers if c.active and protocol.number in c.properties
             and c.properties.get(protocol.number).kind == "autodscf"]
    if not confs:
        logger.warning(f"No ΔSCF spectrum results for protocol {protocol.number}")
        return None

    rows, per_conf = [], {}
    for c in confs:
        pop = float(getattr(c.energies[str(protocol.number)], "Pop", np.nan))   # in %
        rec = c.properties.get(protocol.number)
        lines = _lines(rec)
        kept = [ln for ln in lines if ln["kept"]]
        s1 = kept[0] if kept else None
        bright = max(kept, key=lambda ln: ln["fosc"]) if kept else None
        rows.append([str(c.number), "-" if np.isnan(pop) else f"{pop:.2f}",
                     f"{s1['E_eV']:.3f} ({s1['fosc']:.3f})" if s1 else "-",
                     f"{bright['E_eV']:.3f} ({bright['fosc']:.3f})" if bright else "-",
                     f"{len(kept)}/{len(lines)}", f"{rec.values.get('E_max_eV', 0):.2f}"])
        per_conf[str(c.number)] = {"Pop": None if np.isnan(pop) else pop, "lines": lines,
                                   "E_max_eV": rec.values.get("E_max_eV", 0.0)}
    logger.table("ΔSCF excited states (ORCA AutoDeltaSCF)", rows,
                 ["Conf", "Pop [%]", "S1 [eV] (f)", "Brightest [eV] (f)", "Kept", "E max [eV]"])
    return {"method": f"ΔSCF {protocol.functional}/{protocol.basis}",
            "spin_purify": protocol.deltascf.get("spin_purify"), "rohf": protocol.deltascf.get("rohf"),
            "units": "eV, fosc (dipole length), Pop in %", "conformers": per_conf}
