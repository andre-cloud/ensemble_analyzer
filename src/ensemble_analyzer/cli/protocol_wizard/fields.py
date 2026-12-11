from __future__ import annotations

from typing import Any

# Values equal to these defaults are dropped from the saved protocol.
DEFAULTS: dict[str, Any] = {
    "mult": 1,
    "charge": 0,
    "freq_fact": 1.0,
    "maxstep": 0.2,
    "no_prune": False,
    "cluster": False,
    "prune_method": "rotconst",
    "prism_moi": False,
    "prism_max_rmsd": 0.25,
    "prism_moi_dev": 0.01,
    "prism_timeout": 60,
    "opt": False,
    "freq": False,
    "ts": False,
    "tda": False,
    "skip_opt_fail": False,
    "block_on_retention_rate": False,
    "auto_displace": False,
    "min_localization": 40.0,
    "displace_scale": 0.3,
    "neg_freq_threshold": 20.0,
    "fmax": 0.01,
    "maxiter": 100000000,
}

ML_CALCULATORS = {"tblite", "aimnet", "mace", "uma", "fairchem", "skala", "gxtb"}

CALCULATOR_CHOICES: list[tuple[str, str]] = [
    ("ORCA", "orca"),
    ("Gaussian", "gaussian"),
    ("NWChem", "nwchem"),
    ("tblite (GFN-xTB)", "tblite"),
    ("g-xTB (xtb binary from GXTBCOMMAND)", "gxtb"),
    ("ANI/aimnet", "aimnet"),
    ("MACE (OFF / OMOL / MP)", "mace"),
    ("UMA (fairchem-core)", "uma"),
    ("FAIRChem (same backend as UMA)", "fairchem"),
    ("Skala (Microsoft)", "skala"),
]
