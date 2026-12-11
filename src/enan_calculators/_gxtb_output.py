"""
Reader of the xtb output written by g-xTB binaries (``xtb … --gxtb``).

Checked on ``xtb_ST-gxtb`` (xtb 6.7.1, 97f7bf5, SI of Bädorf et al., ChemRxiv 2026)
and on the public g-xTB build (xtb 6.7.1, 30c6303). It reads:

* the total energy (``| TOTAL ENERGY … Eh |``);
* the orbital energies and occupations, one table per spin in unrestricted runs
  (``alpha #`` / ``beta #``), one table (``#``) in restricted runs; only a window
  around the frontier orbitals is printed, the skipped rows show ``...``;
* ``<S**2>`` from the ``Spin contamination`` table;
* the gradient from ``<name>.engrad`` (``--grad``).

After a MOM run (``--mom .OCC``) the orbitals are printed re-ordered by energy, so
the excited determinant looks aufbau in the table: a variational collapse must be
recognised from the energy and ``<S**2>``, not from the occupations.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

_ENERGY = re.compile(r"\|\s*TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh\s*\|")
_S2 = re.compile(r"Spin contamination:\s*\n-+\s*\n.*<S\*\*2>.*\n-+\s*\n\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)")
_VERSION = re.compile(r"xtb version (\S+) \((\w+)\)")
_TABLE_HEAD = re.compile(r"^\s*(alpha|beta)?\s*#\s+Occupation\s+Energy/Eh\s+Energy/eV", re.MULTILINE)
_ROW = re.compile(r"^\s*(\d+)\s+(?:(\d+\.\d+)\s+)?(-?\d+\.\d+)\s+(-?\d+\.\d+)(?:\s+\((HOMO|LUMO)\))?\s*$")


class GxtbOutputError(RuntimeError):
    """Something expected is missing from an xtb output."""


@dataclass(frozen=True)
class Orbital:
    index: int          # 1-based, as printed
    occupation: float
    energy: float       # Eh


class GxtbOutput:
    """Parsed xtb output of a g-xTB run."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.text = self.path.read_text(errors="replace")
        self._orbitals: Optional[Dict[str, List[Orbital]]] = None

    # -- run status ------------------------------------------------------------

    @property
    def scf_failed(self) -> bool:
        return "SCF not converged" in self.text

    @property
    def version(self) -> Optional[str]:
        match = _VERSION.search(self.text)
        return f"{match.group(1)} ({match.group(2)})" if match else None

    @property
    def mom(self) -> bool:
        return "Non-Aufbau occupation settings" in self.text

    def status(self) -> Optional[str]:
        """None when the run is usable, otherwise the reason it is not."""
        if self.scf_failed:
            return "SCF not converged"
        if self.energy() is None:
            return "no energy in the output"
        return None

    # -- values ----------------------------------------------------------------

    def energy(self) -> Optional[float]:
        found = _ENERGY.findall(self.text)
        return float(found[-1]) if found else None

    def s2(self) -> Optional[float]:
        found = _S2.findall(self.text)
        return float(found[-1][0]) if found else None

    def orbitals(self) -> Dict[str, List[Orbital]]:
        """{"alpha": [...], "beta": [...]} from the last orbital printout.

        Restricted runs print one table with occupations 2.0: it is returned for
        both spins with occupations 1.0.
        """
        if self._orbitals is None:
            self._orbitals = self._read_orbitals()
        return self._orbitals

    def _read_orbitals(self) -> Dict[str, List[Orbital]]:
        start = self.text.rfind("* Orbital Energies and Occupations")
        if start < 0:
            raise GxtbOutputError(f"{self.path}: no orbital energies printed")
        block = self.text[start:]
        tables: Dict[str, List[Orbital]] = {}
        for head in _TABLE_HEAD.finditer(block):
            spin = head.group(1) or "restricted"
            if spin in tables:
                break
            rows: List[Orbital] = []
            for line in block[head.end():].splitlines()[1:]:
                stripped = line.strip()
                if stripped.startswith("---"):
                    if rows:
                        break
                    continue
                if not stripped or stripped.startswith("..."):
                    continue
                match = _ROW.match(line)
                if not match:
                    break
                idx, occ, eh, _ev, _tag = match.groups()
                rows.append(Orbital(int(idx), float(occ) if occ else 0.0, float(eh)))
            tables[spin] = rows
        if "restricted" in tables:
            half = [Orbital(o.index, o.occupation / 2, o.energy) for o in tables["restricted"]]
            return {"alpha": half, "beta": list(half)}
        if "alpha" not in tables or "beta" not in tables:
            raise GxtbOutputError(f"{self.path}: alpha/beta orbital tables not found")
        return tables

    def n_occupied(self, spin: str) -> int:
        """Occupied orbitals of one spin (index of its HOMO, 0 if none)."""
        occupied = [o.index for o in self.orbitals()[spin] if o.occupation > 0.25]
        return max(occupied) if occupied else 0

    def n_electrons(self) -> tuple[int, int]:
        return self.n_occupied("alpha"), self.n_occupied("beta")

    def frontier(self, spin: str, which: str, offset: int = 0) -> float:
        """Energy (Eh) of HOMO-offset (``which="HOMO"``) or LUMO+offset (``"LUMO"``)."""
        which = which.upper()
        homo = self.n_occupied(spin)
        index = homo - offset if which == "HOMO" else homo + 1 + offset
        for orb in self.orbitals()[spin]:
            if orb.index == index:
                return orb.energy
        label = which + (f"{'-' if which == 'HOMO' else '+'}{offset}" if offset else "")
        raise GxtbOutputError(f"{self.path}: {spin} {label} (orbital {index}) not printed")


def read_engrad(path: str | Path) -> tuple[float, np.ndarray]:
    """(energy in Eh, gradient (N, 3) in Eh/bohr) from an xtb ``.engrad`` file."""
    blocks: List[List[str]] = []
    current: Optional[List[str]] = None
    for line in Path(path).read_text().splitlines():
        if line.startswith("#"):
            if current:
                blocks.append(current)
            current = None
            continue
        if current is None:
            current = []
        current.append(line.strip())
    if current:
        blocks.append(current)
    if len(blocks) < 3:
        raise GxtbOutputError(f"{path}: unexpected .engrad layout")
    n_atoms = int(blocks[0][0])
    energy = float(blocks[1][0])
    grad = np.array([float(x) for x in blocks[2]], dtype=float)
    if grad.size != 3 * n_atoms:
        raise GxtbOutputError(f"{path}: {grad.size} gradient values for {n_atoms} atoms")
    return energy, grad.reshape(n_atoms, 3)
