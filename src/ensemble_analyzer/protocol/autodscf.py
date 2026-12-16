"""
ΔSCF absorption spectra with ORCA >= 7 (Compound ``AutoDeltaSCF``): input and output.

A protocol step with ``deltascf`` **and** ``nroots`` asks for a spectrum instead
of a single ΔSCF state: ORCA picks ``nroots`` initial configurations from the
ground state (or all of them up to ``energy_interval``), converges one ΔSCF
determinant per configuration (freeze-and-release SOSCF) and prints transition
dipoles and oscillator strengths between the non-orthogonal ΔSCF states and the
ground state ("DeltaSCF ABSORPTION SPECTRUM ...").

* ``spin_purify``: a triplet is converged for each excitation and ORCA reports
  the spin-purified singlet energies and intensities (the mixed-spin
  determinant alone gives about half of the singlet oscillator strength).
* ``rohf``: restricted open-shell singlets/triplets (HF only, no purification needed).
* ``gmh``: generalised Mulliken-Hush diabatic couplings (stored, not plotted).

Every step restates geometry, charge and multiplicity: a step without them
takes the multiplicity of the previous step (a triplet), which breaks the
spectrum. ``KeepInts`` is required by the transition-dipole evaluation.

Checked with ORCA 7.0.0 on formaldehyde, see test/parsers/data/orca7/enan/1*_autodscf*.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np

# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------

STEP_MARK = "ENAN_AUTODSCF_STEP"   # printed by the script before every excited-state step

_SCF_FLEX = "ConvForced false\n        IgnoreConv true"


def _step(simple: str, blocks: str, charge: int, mult: int, xyz: str, scf: str = "") -> str:
    lines = ["  New_Step", f"    ! {' '.join(simple.split())}"]
    if blocks.strip():
        lines += ["    " + b for b in blocks.strip().splitlines()]
    if scf:
        lines += ["    %scf", "        " + scf.strip(), "    end"]
    lines += [f"    * xyzfile {charge} {mult} {xyz}", "  Step_End"]
    return "\n".join(lines)


def build_input(*, simple: str, blocks: str, xyz: str, charge: int, nroots: Optional[int],
                energy_interval: Optional[float] = None, spin_purify: bool = True,
                rohf: bool = False, gmh: bool = False, moread: Optional[str] = None) -> str:
    """ORCA input of an AutoDeltaSCF spectrum (ground state + excited states + PrintSpectrum).

    Args:
        simple: method/basis/solvent keywords of the step (no ``!``).
        blocks: ``%`` blocks of the step (``%pal``, ``%maxcore``, ``add_input``).
        xyz: geometry file, read by every step (``*xyzfile``).
        charge: molecular charge (the ground state is a singlet).
        nroots: number of initial configurations (ignored when ``energy_interval`` is given).
        energy_interval: every configuration up to this energy (eV) instead of nroots.
        spin_purify: converge a triplet for each excitation (UKS only).
        rohf: restricted open-shell singlets and triplets (HF only).
        gmh: print generalised Mulliken-Hush couplings.
        moread: ground-state orbitals to start from (``read_orbitals``).
    """
    simple = " ".join(simple.split())
    if rohf:
        simple = re.sub(r"^\s*(HF|RHF|UHF|ROHF)\b\s*", "", simple, flags=re.IGNORECASE)
    gs_simple = f"{'RHF' if rohf else 'UKS'} {simple} KeepInts"
    gs_blocks = blocks
    if moread:
        gs_simple += " MORead"
        gs_blocks = f'%moinp "{moread}"\n' + blocks
    selection = (f"EnergyInterval = {float(energy_interval)}" if energy_interval
                 else f"AutoDeltaSCFNRoots = {int(nroots)}")
    ctor = "(AutoDeltaSCFROHF = true)" if rohf else "(SpinPurification = true)" if spin_purify else ""

    out = [f"* xyzfile {charge} 1 {xyz}", "", "%Compound",
           "  Variable aGS = 1;", "  Variable vNEx = 0;", "  Variable vOcc;", "  Variable vGSLike = false;"]
    if spin_purify and not rohf:
        out += ["  Variable vTA;", "  Variable vTB;", "  Variable vCA;", "  Variable vCB;"]
    out += [
        _step(gs_simple, gs_blocks, charge, 1, xyz),
        f"  AutoDeltaSCF vDSCF{ctor};",
        f"  vDSCF.SetInitialConfigurations(StepID = aGS, {selection});",
        "  vDSCF.SetStartOfExcitedStateCalculations(StepID = aGS);",
        "  vNEx = vDSCF.GetNumberOfExcitations();",
        "  If (vNEx > 0) Then",
        "  For vEx from 1 to vNEx Do",
        "    vOcc = vDSCF.GetOccupationString(ExcitationID = vEx);",
    ]
    if rohf:
        out += _rohf_body(simple, blocks, charge, xyz)
    else:
        dscf = f"UKS {simple} KeepInts DeltaSCF FRSOSCF"
        out += [
            f'    print("{STEP_MARK} %d %s singlet\\n", vEx, vOcc);',
            "    ReadMOs(aGS);",
            _step(dscf, blocks, charge, 1, xyz, f"AlphaConf &{{vOcc}}\n        DoMOM 0\n        {_SCF_FLEX}"),
        ]
        if spin_purify:
            out += [
                "    vGSLike = vDSCF.IsTripletGroundState(ExcitationID = vEx);",
                f'    print("{STEP_MARK} %d %s triplet\\n", vEx, vOcc);',
                "    ReadMOs(aGS);",
                "    If (vGSLike) Then",
                _step(f"UKS {simple} KeepInts", blocks, charge, 3, xyz, _SCF_FLEX),
                "    Else",
                "      vTA = vDSCF.TripletGetAlphaOccupationString(ExcitationID = vEx);",
                "      vTB = vDSCF.TripletGetBetaOccupationString(ExcitationID = vEx);",
                "      vCA = vDSCF.TripletGetAlphaConstraintString(ExcitationID = vEx);",
                "      vCB = vDSCF.TripletGetBetaConstraintString(ExcitationID = vEx);",
                _step(dscf, blocks, charge, 3, xyz,
                      "AlphaConf &{vTA}\n        BetaConf &{vTB}\n        AlphaConstr &{vCA}\n"
                      f"        BetaConstr &{{vCB}}\n        DoMOM 0\n        {_SCF_FLEX}"),
                "    EndIf",
            ]
    out += ["  EndFor"]
    opts = []
    if rohf:
        opts.append("PrintROHFTriplets = true")
    if gmh:
        opts.append("PrintGMH = true")
    out += [f"  vDSCF.PrintSpectrum({', '.join(opts)});", "  EndIf", "EndRun", ""]
    return "\n".join(out)


def _rohf_body(simple: str, blocks: str, charge: int, xyz: str) -> List[str]:
    out = ["    vGSLike = vDSCF.IsROHFGroundState(ExcitationID = vEx);"]
    for spin, ref, mult in (("singlet", "{1 -1}", 1), ("triplet", "{1 1}", 3)):
        scf = (f"HFTyp ROHF\n        ROHF_Case User_CSF\n        ROHF_NEl[1] 1,1\n        ROHF_NOrb[1] 1,1\n"
               f"        ROHF_Ref {ref} end\n        AlphaConf &{{vOcc}}\n        DoMOM 0\n        {_SCF_FLEX}")
        out += [
            f'    print("{STEP_MARK} %d %s {spin}\\n", vEx, vOcc);',
            "    ReadMOs(aGS);",
            "    If (vGSLike) Then",
            _step(f"ROHF {simple} KeepInts", blocks, charge, mult, xyz, scf),
            "    Else",
            _step(f"ROHF {simple} KeepInts DeltaSCF FRSOSCF", blocks, charge, mult, xyz, scf),
            "    EndIf",
        ]
    return out


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

TITLE = "DeltaSCF ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"

# "  0-1A  ->  2-1A    7.735747   62393.0   160.3   0.225970827   1.19232  -0.00000  -0.00000  -1.09193"
_ROW = re.compile(
    r"^\s*\S+\s+->\s+(\d+)-(\d+)(\S*)\s+(-?\d+\.\d+)\s+\S+\s+\S+\s+(-?\d+\.\d+(?:[Ee][+-]?\d+)?)"
    r"\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)"
)
# UKS: "Energy (eV):"; ROHF: "Singlet energy (eV):" followed by "Triplet energy (eV):"
_ASSIGN = re.compile(
    r"Transition:\s+(\d+)\s*\nInitial excitation:\s*(\S+)\s*\n(?:Singlet e|E)nergy \(eV\):\s*(-?\d+\.\d+)"
)
_GMH = re.compile(r"^(\d+)\s+(-?\d+\.\d+)$")
_JOB = re.compile(r"^\s*COMPOUND JOB\s+(\d+)\s*$", re.MULTILINE)
# with IgnoreConv true (excited-state steps) ORCA 7 prints the warning, not "SCF NOT CONVERGED"
_NOT_CONVERGED = re.compile(r"SCF NOT CONVERGED|the SCF did not converge|SCFConvIgnored is TRUE", re.IGNORECASE)
_MARK = re.compile(rf"^{STEP_MARK} (\d+) (\S+) (singlet|triplet)\s*$", re.MULTILINE)


@dataclass
class DSCFState:
    """One line of the AutoΔSCF table."""
    index: int                 # final state index in the table ("2" of "2-1A")
    mult: int                  # 1 singlet, 3 triplet
    energy_ev: float
    fosc: float
    dipole: Tuple[float, float, float]
    occupation: Optional[str] = None   # initial excitation of a singlet ("0,1" = HOMO->LUMO)
    gmh_ev: Optional[float] = None
    kept: bool = True
    note: str = ""

    def as_dict(self) -> Dict:
        return {"index": self.index, "mult": self.mult, "energy_ev": self.energy_ev, "fosc": self.fosc,
                "dipole": list(self.dipole), "occupation": self.occupation, "gmh_ev": self.gmh_ev,
                "kept": self.kept, "note": self.note}


def has_spectrum(text: str) -> bool:
    return TITLE in text


def ground_state_text(text: str) -> str:
    """Output of the ground-state step (compound job 1): energy, geometry, dipole."""
    jobs = list(_JOB.finditer(text))
    first = next((i for i, m in enumerate(jobs) if m.group(1) == "1"), None)
    if first is None:
        return text
    end = jobs[first + 1].start() if first + 1 < len(jobs) else len(text)
    return text[jobs[first].start():end]


def failed_steps(text: str) -> List[Tuple[str, str]]:
    """(occupation, spin) of the excited-state steps whose SCF did not converge."""
    jobs = list(_JOB.finditer(text))
    failed = []
    for mark in _MARK.finditer(text):
        nxt = next((j for j in jobs if j.start() > mark.end()), None)
        if nxt is None:
            continue
        end = next((j.start() for j in jobs if j.start() > nxt.start()), len(text))
        if _NOT_CONVERGED.search(text[nxt.start():end]):
            failed.append((mark.group(2), mark.group(3)))
    return failed


def parse_states(text: str) -> List[DSCFState]:
    """Lines of the last AutoΔSCF table, with assignment and GMH couplings.

    Raises:
        ValueError: when the table is missing or has no rows (never an empty spectrum).
    """
    pos = text.rfind(TITLE)
    if pos < 0:
        raise ValueError("no 'DeltaSCF ABSORPTION SPECTRUM' table in the output")
    tail = text[pos + len(TITLE):]
    states: List[DSCFState] = []
    for i, line in enumerate(tail.splitlines()):
        m = _ROW.match(line)
        if m:
            states.append(DSCFState(
                index=int(m.group(1)), mult=int(m.group(2)), energy_ev=float(m.group(4)),
                fosc=float(m.group(5)), dipole=(float(m.group(7)), float(m.group(8)), float(m.group(9))),
            ))
        elif states or i > 10:
            break
    if not states:
        raise ValueError("the 'DeltaSCF ABSORPTION SPECTRUM' table has no rows (unexpected layout)")

    singlets = [s for s in states if s.mult == 1]
    assign = {int(t): occ for t, occ, _ in _ASSIGN.findall(tail)}
    for s in singlets:
        s.occupation = assign.get(s.index)
    gmh_pos = tail.find("Generalized Mulliken-Hush diabatic couplings")
    if gmh_pos >= 0:
        gmh: Dict[int, float] = {}
        for line in tail[gmh_pos:].splitlines()[3:]:
            m = _GMH.match(line.strip())
            if not m:
                if gmh:
                    break
                continue
            gmh[int(m.group(1))] = float(m.group(2))
        for s in singlets:
            s.gmh_ev = gmh.get(s.index)
    return states


def screen(states: List[DSCFState], failed: List[Tuple[str, str]], *, min_gap_ev: float,
           dup_tol_ev: float) -> List[DSCFState]:
    """Mark the lines that must not enter the spectrum (``kept`` False, ``note`` why).

    * triplets (spin purification / ROHF partners);
    * a singlet whose step, or its triplet partner, did not converge;
    * excitation energy <= ``min_gap_ev`` (collapse onto the ground state);
    * same energy (within ``dup_tol_ev``) as a lower kept line: two configurations
      converged to the same state, counted once.
    """
    bad = {occ for occ, _ in failed}
    kept: List[DSCFState] = []
    for s in sorted((s for s in states if s.mult == 1), key=lambda s: s.energy_ev):
        if s.occupation in bad:
            s.kept, s.note = False, "SCF not converged"
        elif s.energy_ev <= min_gap_ev:
            s.kept, s.note = False, f"collapsed (ΔE <= {min_gap_ev} eV)"
        elif any(abs(s.energy_ev - k.energy_ev) <= dup_tol_ev for k in kept):
            s.kept, s.note = False, f"duplicate state (ΔE within {dup_tol_ev} eV)"
        else:
            kept.append(s)
    for s in states:
        if s.mult != 1:
            s.kept, s.note = False, "triplet"
    return states


def sticks(states: List[DSCFState]) -> np.ndarray:
    """(n, 2) array [eV, fosc] of the kept singlet lines."""
    rows = [(s.energy_ev, s.fosc) for s in states if s.kept]
    return np.array(rows, dtype=float).reshape(-1, 2)
