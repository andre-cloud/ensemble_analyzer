"""
Quasiparticle-energy (QE) excited states with g-xTB: engine-neutral logic.

Bädorf, Campos Gonzalez Angulo, Hansen, Aspuru-Guzik, Grimme, Froitzheim,
ChemRxiv 2026, doi:10.26434/chemrxiv.15013339 (Eqs. 1-3, Fig. 1).

For a closed-shell N-electron molecule, one unrestricted calculation of the
(N+1)- or (N-1)-electron doublet gives S0, the broken-symmetry S1 and T1 of the
N-electron system from its orbital energies:

* N+1 (anion):  E(S0) = E - e(a,HOMO),  E(S1) = E - e(a,HOMO-1),  E(T1) = E - e(b,HOMO)
* N-1 (cation): E(S0) = E + e(b,LUMO),  E(S1) = E + e(b,LUMO+1),  E(T1) = E + e(a,LUMO)

"mixed" (the paper's default) uses N+1 and switches to N-1 when its ΔE_ST is
lower by more than ``switch_ev`` (0.2 eV). ΔE_ST uses the broken-symmetry
singlet, without spin projection, as in the paper.

A protocol step with ``"qe": {...}`` (calculator ``gxtb``) runs the two doublets
for each conformer, see _managers/qe_runner.py.
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

EH_TO_EV = 27.211386245981

REFERENCES = ("mixed", "n+1", "n-1")
SUPPORTED_CALCULATORS = ("gxtb",)

DEFAULTS: Dict = {
    "reference": "mixed",        # "mixed" | "n+1" | "n-1"
    "switch_ev": 0.2,            # mixed: use N-1 when ΔE_ST(N-1) < ΔE_ST(N+1) - switch_ev
    "classify": [-0.05, 0.05],   # ΔE_ST [eV] bounds: below = inverted (N), inside = near zero (NZ), above = positive (P)
    "population_from": None,     # step whose G (else E) gives the Boltzmann weights; None = previous step
}

CITATION = (
    "B. Bädorf, J. A. Campos Gonzalez Angulo, A. Hansen, A. Aspuru-Guzik, S. Grimme, T. Froitzheim, "
    "Bright emitters, light computations: Screening TADF and INVEST emitters by excited-state extended "
    "general tight binding, ChemRxiv 2026, doi:10.26434/chemrxiv.15013339"
)


def normalize_settings(raw, number: int, calculator: str, *, mult: int = 1, opt=False, freq=False,
                       ts=False, solvent=None, deltascf=None, nmr=None, nroots=None) -> Optional[Dict]:
    """Validate the ``qe`` protocol key and fill in the defaults (plain dict, or None)."""
    if raw is None or raw is False:
        return None
    if raw is True:
        raw = {}
    if not isinstance(raw, dict):
        raise ValueError(f"Protocol {number}: 'qe' must be a dictionary of options")
    unknown = set(raw) - set(DEFAULTS)
    if unknown:
        raise ValueError(f"Protocol {number}: unknown qe option(s) {sorted(unknown)}. Valid: {sorted(DEFAULTS)}")
    settings = {**DEFAULTS, **raw}

    if (calculator or "").lower() not in SUPPORTED_CALCULATORS:
        raise ValueError(f"Protocol {number}: qe needs calculator 'gxtb', not '{calculator}'")
    if mult != 1:
        raise ValueError(f"Protocol {number}: qe describes a closed-shell molecule: mult must be 1")
    if opt or freq or ts:
        raise ValueError(f"Protocol {number}: qe is a single point (no S1/T1 gradient): remove opt/freq/ts")
    if solvent:
        raise ValueError(f"Protocol {number}: qe with g-xTB has no implicit solvation: remove 'solvent'")
    for other, name in ((deltascf, "deltascf"), (nmr, "nmr"), (nroots, "nroots")):
        if other:
            raise ValueError(f"Protocol {number}: qe cannot be combined with {name}")

    ref = str(settings["reference"]).strip().lower()
    if ref not in REFERENCES:
        raise ValueError(f"Protocol {number}: qe reference {settings['reference']!r} not in {REFERENCES}")
    settings["reference"] = ref
    try:
        settings["switch_ev"] = float(settings["switch_ev"])
        low, high = (float(x) for x in settings["classify"])
    except (TypeError, ValueError):
        raise ValueError(f"Protocol {number}: qe switch_ev must be a number and classify [low, high] in eV") from None
    if settings["switch_ev"] < 0 or low > high:
        raise ValueError(f"Protocol {number}: qe needs switch_ev >= 0 and classify low <= high")
    settings["classify"] = [low, high]
    src = settings["population_from"]
    if src is not None:
        try:
            src = int(src)
        except (TypeError, ValueError):
            raise ValueError(f"Protocol {number}: qe population_from must be a step number") from None
        if src >= int(number):
            raise ValueError(f"Protocol {number}: qe population_from must be an earlier step")
        settings["population_from"] = src
    return settings


def check_protocols(protocols: Sequence, log=None) -> None:
    """Cross-step checks: population_from exists, the g-xTB binary is there."""
    numbers = {int(p.number) for p in protocols}
    needs_binary = False
    for p in protocols:
        settings = getattr(p, "qe", None)
        if (p.calculator or "").lower() == "gxtb":
            needs_binary = True
        if not settings:
            continue
        src = settings.get("population_from")
        if src is not None and src not in numbers:
            raise ValueError(f"Protocol {p.number}: qe population_from={src} is not a protocol step")
    if needs_binary:
        from enan_calculators._gxtb import gxtb_command, gxtb_param_file
        try:
            gxtb_command()
            gxtb_param_file()
        except FileNotFoundError as err:
            raise RuntimeError(str(err)) from None


# ---------------------------------------------------------------------------
# Formulas
# ---------------------------------------------------------------------------

def from_anion(energy: float, a_homo: float, a_homo1: float, b_homo: float) -> Dict[str, float]:
    """QE@(N+1): energies in Eh (total energy and orbital energies of the anion)."""
    return {
        "E_S0": energy - a_homo,
        "S1_eV": (a_homo - a_homo1) * EH_TO_EV,
        "T1_eV": (a_homo - b_homo) * EH_TO_EV,
        "dEST_eV": (b_homo - a_homo1) * EH_TO_EV,
    }


def from_cation(energy: float, b_lumo: float, b_lumo1: float, a_lumo: float) -> Dict[str, float]:
    """QE@(N-1): energies in Eh (total energy and orbital energies of the cation)."""
    return {
        "E_S0": energy + b_lumo,
        "S1_eV": (b_lumo1 - b_lumo) * EH_TO_EV,
        "T1_eV": (a_lumo - b_lumo) * EH_TO_EV,
        "dEST_eV": (b_lumo1 - a_lumo) * EH_TO_EV,
    }


def from_output(output, side: str) -> Dict[str, float]:
    """QE values from a parsed g-xTB output (GxtbOutput) of the N+1 or N-1 doublet."""
    energy = output.energy()
    if side == "n+1":
        return from_anion(energy, output.frontier("alpha", "HOMO"), output.frontier("alpha", "HOMO", 1),
                          output.frontier("beta", "HOMO"))
    return from_cation(energy, output.frontier("beta", "LUMO"), output.frontier("beta", "LUMO", 1),
                       output.frontier("alpha", "LUMO"))


def choose(values: Dict[str, Dict[str, float]], settings: Dict) -> Tuple[str, str]:
    """(reference used, note) among the available ``values`` ({"n+1": …, "n-1": …})."""
    ref = settings["reference"]
    if ref != "mixed":
        return ref, ""
    plus, minus = values.get("n+1"), values.get("n-1")
    if plus is None and minus is None:
        raise ValueError("no QE reference available")
    if minus is None:
        return "n+1", "N-1 failed"
    if plus is None:
        return "n-1", "N+1 failed"
    if minus["dEST_eV"] < plus["dEST_eV"] - settings["switch_ev"]:
        return "n-1", f"ΔE_ST(N-1) lower by {plus['dEST_eV'] - minus['dEST_eV']:.2f} eV"
    return "n+1", ""


def classify(dest_ev: float, bounds: Sequence[float]) -> str:
    """"N" (inverted), "NZ" (near zero) or "P" (positive) singlet-triplet gap."""
    low, high = bounds
    if dest_ev < low:
        return "N"
    if dest_ev > high:
        return "P"
    return "NZ"
