"""
ASE calculator for g-xTB through an xtb binary (``xtb … --gxtb``).

The binary is whatever ``GXTBCOMMAND`` names (it may be a wrapper script, e.g. a
Docker launcher), otherwise ``xtb_ST-gxtb`` or ``xtb`` on ``PATH``: updating
g-xTB means pointing ``GXTBCOMMAND`` at the new binary. The parameter file is
``param_file`` or ``$gxtbPARAM`` (the public g-xTB builds need none).

Supported runs:

* ground state (energy, ``--grad`` forces), charge/unpaired electrons through
  ``.CHRG`` / ``.UHF``; ``spinpol`` adds ``--spinpol``;
* ΔSCF excited states with the maximum overlap method (``occ`` → ``.OCC`` +
  ``--mom .OCC``, ``xtb_ST-gxtb`` only), started from ``guess`` (an
  ``xtbrestart`` file);
* tuned Fock exchange through the method name, as in Bädorf et al. (ChemRxiv
  2026): ``"AX120-g-xTB"`` sets ``frscale = 0.12``, ``lrscale = 0.88``;
  ``"FX250-g-xTB"`` sets ``omega = 0.25`` (a modified copy of the parameter file).

After each calculation ``calc.output`` is the parsed output
(:class:`enan_calculators._gxtb_output.GxtbOutput`): orbital energies, ``<S**2>``.
"""

from __future__ import annotations

import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ase.calculators.calculator import Calculator, CalculationFailed, all_changes
from ase.units import Bohr, Hartree

from enan_calculators._gxtb_output import GxtbOutput, read_engrad

BINARY_NAMES = ("xtb_ST-gxtb", "xtb")
_METHOD = re.compile(r"^(?:(AX|FX)(\d{2,3})-)?g-?xtb$", re.IGNORECASE)
_RESTART = "xtbrestart"
_STALE = ("struc.engrad", "gradient", "energy", ".OCC")


def gxtb_command(command: Optional[str | Sequence[str]] = None) -> List[str]:
    """Command line of the g-xTB binary (list), from the argument, GXTBCOMMAND or PATH."""
    if command:
        return shlex.split(command) if isinstance(command, str) else list(command)
    env = os.getenv("GXTBCOMMAND")
    if env:
        return shlex.split(env)
    for name in BINARY_NAMES:
        found = shutil.which(name)
        if found:
            return [found]
    raise FileNotFoundError(
        "g-xTB binary not found: set GXTBCOMMAND (e.g. the xtb_ST-gxtb binary or its Docker "
        "wrapper) or put xtb_ST-gxtb / xtb on PATH"
    )


def gxtb_param_file(param_file: Optional[str] = None) -> Optional[Path]:
    """Parameter file from the argument or $gxtbPARAM (None: binary default)."""
    value = param_file or os.getenv("gxtbPARAM")
    if not value:
        return None
    path = Path(value).expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"g-xTB parameter file not found: {path}")
    return path


def exchange_from_method(method: Optional[str]) -> Dict[str, float]:
    """Fock-exchange changes encoded in the method name ({} for plain g-xTB)."""
    name = (method or "g-xTB").strip()
    match = _METHOD.match(name)
    if not match:
        raise ValueError(
            f"g-xTB method {method!r} not understood: use 'g-xTB', 'AX<nnn>-g-xTB' "
            "(global Fock exchange, e.g. AX120 = 12 %) or 'FX<nnn>-g-xTB' (range separation, "
            "e.g. FX250 = omega 0.25)"
        )
    kind, digits = match.groups()
    if kind is None:
        return {}
    value = int(digits) / 1000
    if kind.upper() == "AX":
        if not 0 < value < 1:
            raise ValueError(f"g-xTB method {method!r}: the Fock fraction must be between 0 and 1")
        return {"frscale": value, "lrscale": round(1 - value, 10)}
    return {"omega": value}


def write_exchange_params(param_file: Path, exchange: Dict[str, float], target: Path) -> Path:
    """Copy of ``param_file`` with the ``[exchange]`` keys replaced."""
    text = param_file.read_text()
    head = re.search(r"^\[exchange\]\s*$", text, re.MULTILINE)
    if head is None:
        raise ValueError(f"{param_file}: no [exchange] section")
    following = re.search(r"^\[", text[head.end():], re.MULTILINE)
    end = head.end() + following.start() if following else len(text)
    section = text[head.end():end]
    for key, value in exchange.items():
        section, n = re.subn(rf"^(\s*{key}\s*=\s*)\S+", rf"\g<1>{value:.16f}", section, flags=re.MULTILINE)
        if n != 1:
            raise ValueError(f"{param_file}: key {key!r} not found in [exchange]")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text[:head.end()] + section + text[end:])
    return target


def occ_lines(excitations: Sequence[tuple], window: int = 3) -> Tuple[str, int]:
    """``.OCC`` content (alpha line, beta line) and ``.UHF`` for a MOM run.

    ``xtb_ST-gxtb`` starts MOM from the converged *restricted* closed-shell
    orbitals (``xtbrestart``) and reads the occupations of ``k`` orbitals up to
    their HOMO and ``k`` above it, for each spin. ``excitations`` move one
    electron each: ``(from_spin, n, to_spin, m)`` = from HOMO-n of ``from_spin``
    to LUMO+m of ``to_spin``.

    * open-shell (broken-symmetry) singlet HOMO->LUMO: ``("alpha", 0, "alpha", 0)``
      -> ``1 1 0 1 0 0`` / ``1 1 1 0 0 0``, ``.UHF`` 0;
    * triplet HOMO->LUMO: ``("beta", 0, "alpha", 0)``
      -> ``1 1 1 1 0 0`` / ``1 1 0 0 0 0``, ``.UHF`` 2

    (the examples of the SI of Bädorf et al.; checked on xtb_ST-gxtb: a wrong
    number of unpaired electrons stops the program).
    """
    k = max([window] + [max(n, m) + 1 for _, n, _, m in excitations])
    occ = {"alpha": [1] * k + [0] * k, "beta": [1] * k + [0] * k}
    for from_spin, n, to_spin, m in excitations:
        hole, particle = k - 1 - n, k + m
        if not occ[from_spin][hole] or occ[to_spin][particle]:
            raise ValueError(f"excitation {from_spin} HOMO-{n} -> {to_spin} LUMO+{m} not possible")
        occ[from_spin][hole], occ[to_spin][particle] = 0, 1
    uhf = abs(sum(occ["alpha"]) - sum(occ["beta"]))
    text = "\n".join(" ".join(str(x) for x in occ[s]) for s in ("alpha", "beta")) + "\n"
    return text, uhf


class GxtbCalculator(Calculator):
    """g-xTB single point / gradient through an external xtb binary."""

    implemented_properties = ["energy", "forces"]
    default_parameters = dict(
        charge=0,
        uhf=0,
        method="g-xTB",
        spinpol=False,
        occ=None,          # .OCC content: MOM excited state
        guess=None,        # xtbrestart used as initial orbitals of the first run
        mom_reference=False,   # MOM: restricted S0 at every geometry, its orbitals start the MOM run
        min_gap_ev=None,       # with mom_reference: fail when E - E(S0) falls below it (collapse)
        param_file=None,
        command=None,
        cpu=1,
        extra_args=(),
    )

    def __init__(self, directory: str = ".", **kwargs):
        super().__init__(directory=directory, **kwargs)
        self.output: Optional[GxtbOutput] = None
        self._started = False
        self._params_path: Optional[Path] = None
        self._reference: Optional["GxtbCalculator"] = None

    # -- helpers -----------------------------------------------------------------

    @property
    def workdir(self) -> Path:
        return Path(self.directory).resolve()

    def _params(self) -> Optional[Path]:
        if self._params_path is None:
            base = gxtb_param_file(self.parameters.param_file)
            exchange = exchange_from_method(self.parameters.method)
            if exchange:
                if base is None:
                    raise FileNotFoundError(
                        f"{self.parameters.method}: tuned exchange needs the g-xTB parameter file "
                        "(set gxtbPARAM)"
                    )
                tag = re.sub(r"[^A-Za-z0-9]+", "_", self.parameters.method).strip("_").lower()
                base = write_exchange_params(base, exchange, self.workdir / f"{tag}.toml")
            self._params_path = base
        return self._params_path

    def command_line(self, forces: bool) -> List[str]:
        p = self.parameters
        cmd = gxtb_command(p.command) + ["struc.xyz", "--gxtb"]
        params = self._params()
        if params is not None:
            cmd.append(str(params))
        if p.spinpol:
            cmd.append("--spinpol")
        if p.occ:
            cmd += ["--mom", ".OCC"]
        if forces:
            cmd.append("--grad")
        return cmd + [str(a) for a in p.extra_args]

    def _write_inputs(self, atoms) -> None:
        d = self.workdir
        d.mkdir(parents=True, exist_ok=True)
        for name in _STALE:
            (d / name).unlink(missing_ok=True)
        lines = [str(len(atoms)), "written by EnAn"]
        for sym, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.get_positions()):
            lines.append(f"{sym:2s} {x:16.10f} {y:16.10f} {z:16.10f}")
        (d / "struc.xyz").write_text("\n".join(lines) + "\n")
        (d / ".CHRG").write_text(f"{int(self.parameters.charge)}\n")
        (d / ".UHF").write_text(f"{int(self.parameters.uhf)}\n")
        if self.parameters.occ:
            (d / ".OCC").write_text(self.parameters.occ)
        if self._mom_reference():
            # orbitals of the restricted S0 at this geometry; the restart of a MOM run
            # holds the excited determinant and the next .OCC would be read from it
            shutil.copyfile(self._reference.restart_file, d / _RESTART)
            self._started = True
        elif not self._started:
            # first run: start from the given orbitals, never from a stale restart;
            # later runs (optimisation steps) continue from the previous geometry
            restart = d / _RESTART
            restart.unlink(missing_ok=True)
            if self.parameters.guess:
                shutil.copyfile(self.parameters.guess, restart)
            self._started = True

    def _mom_reference(self) -> bool:
        return bool(self.parameters.occ and self.parameters.mom_reference)

    def _run_reference(self, atoms) -> float:
        """Restricted S0 at the geometry of ``atoms`` (sub-folder ``s0``); returns E in Eh."""
        p = self.parameters
        if self._reference is None:
            self._reference = GxtbCalculator(
                directory=str(self.workdir / "s0"), charge=p.charge, uhf=0, method=p.method,
                spinpol=True, param_file=p.param_file, command=p.command, cpu=p.cpu,
                extra_args=p.extra_args,
            )
        ref_atoms = atoms.copy()
        ref_atoms.calc = self._reference
        ref_atoms.get_potential_energy()
        if self._reference.restart_file is None:
            raise CalculationFailed(f"g-xTB S0 reference in {self._reference.workdir} wrote no xtbrestart")
        return self._reference.output.energy()

    # -- ASE interface -----------------------------------------------------------

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        forces = "forces" in properties
        e_s0 = self._run_reference(self.atoms) if self._mom_reference() else None
        self._write_inputs(self.atoms)
        cmd = self.command_line(forces)
        env = dict(os.environ)
        cpu = str(int(self.parameters.cpu or 1))
        env.update(OMP_NUM_THREADS=cpu, MKL_NUM_THREADS=cpu, OPENBLAS_NUM_THREADS=cpu)
        env.setdefault("OMP_STACKSIZE", "2G")
        d = self.workdir
        with open(d / "xtb.out", "w") as out, open(d / "xtb.err", "w") as err:
            proc = subprocess.run(cmd, cwd=d, env=env, stdout=out, stderr=err)
        self.output = GxtbOutput(d / "xtb.out")
        reason = self.output.status()
        if reason is None and proc.returncode != 0:
            tail = (d / "xtb.err").read_text(errors="replace").strip().splitlines()[-1:] or [""]
            reason = f"exit code {proc.returncode} ({tail[0]})"
        if reason:
            raise CalculationFailed(f"g-xTB failed in {d}: {reason}")
        energy = self.output.energy()
        self.results["energy"] = energy * Hartree
        self.results["s2"] = self.output.s2()
        if e_s0 is not None:
            self.results["e_s0"] = e_s0
            gap = (energy - e_s0) * Hartree
            if self.parameters.min_gap_ev is not None and gap < float(self.parameters.min_gap_ev):
                raise CalculationFailed(
                    f"g-xTB MOM in {d}: collapse to S0 (E - E(S0) = {gap:.3f} eV)"
                )
        if forces:
            engrad = d / "struc.engrad"
            if not engrad.exists():
                raise CalculationFailed(f"g-xTB in {d}: --grad wrote no struc.engrad")
            _, grad = read_engrad(engrad)
            self.results["forces"] = -grad * Hartree / Bohr

    @property
    def restart_file(self) -> Optional[Path]:
        path = self.workdir / _RESTART
        return path if path.exists() else None


def create_gxtb_calc(charge, mult, method, solvent=None, cpu=1, directory=None, **kwargs):
    if solvent:
        raise ValueError(
            "g-xTB through the xtb binary: implicit solvation is not supported "
            "(xtb_ST-gxtb ignores --cpcm); remove 'solvent' from this step"
        )
    return GxtbCalculator(
        directory=str(directory or "."),
        charge=charge,
        uhf=mult - 1,
        method=method or "g-xTB",
        cpu=cpu,
        **kwargs,
    )
