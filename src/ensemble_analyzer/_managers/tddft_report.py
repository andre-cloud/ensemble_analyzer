"""Excited states of a TD-DFT step, from the UV (and ECD) sticks of every conformer.

Per conformer: number of roots, lowest root S1 with its oscillator strength,
brightest root, root with the largest |R| (only with ECD) and highest root
E max.
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence

import numpy as np

def _sticks(conf, step: int, graph_type: str):
    store = conf.graphs_data
    if step not in store or not store.has_graph_type(step, graph_type):
        return None
    rec = store[step, graph_type]
    x, y = np.asarray(rec.X, dtype=float), np.asarray(rec.Y, dtype=float)
    keep = x > 0          # parsers store a zero stick when the step has no excited states
    x, y = x[keep], y[keep]
    if x.size == 0:
        return None
    order = np.argsort(x)
    return x[order], y[order]


def conformer_states(conf, step: int) -> Optional[Dict]:
    """Excited-state summary of one conformer, None without UV sticks."""
    uv = _sticks(conf, step, "UV")
    if uv is None:
        return None
    x, f = uv
    out = {"n_roots": int(x.size), "S1_eV": float(x[0]), "S1_f": float(f[0]),
           "bright_eV": float(x[np.argmax(f)]), "bright_f": float(np.max(f)),
           "E_max_eV": float(x[-1])}
    ecd = _sticks(conf, step, "ECD")
    if ecd is not None:
        xr, r = ecd
        i = int(np.argmax(np.abs(r)))
        out.update(Rmax_eV=float(xr[i]), Rmax_R=float(r[i]))
    return out


def analyse(confs: Sequence, step: int) -> Optional[Dict]:
    """Excited states of the conformers; None when no conformer has UV sticks."""
    per = {}
    for c in confs:
        states = conformer_states(c, step)
        if states is not None:
            per[c.number] = states
    if not per:
        return None
    return {"conformers": per, "has_ecd": any("Rmax_eV" in v for v in per.values())}
