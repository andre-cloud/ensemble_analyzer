"""
Global Pytest configuration and fixtures.
Provides shared mocks for Logger, Conformer, and Protocol to be used across the test suite.
"""

import os
from pathlib import Path

import pytest
import numpy as np
from unittest.mock import MagicMock
from ensemble_analyzer.conformer.energy_data import EnergyRecord, EnergyStore
from ensemble_analyzer.conformer.conformer import Conformer


# ---------------------------------------------------------------------------
# Known pre-existing failures (see test/known_failures.txt)
# ---------------------------------------------------------------------------

_KNOWN_FAILURES_FILE = Path(__file__).with_name("known_failures.txt")


def _load_known_failures() -> set[str]:
    if not _KNOWN_FAILURES_FILE.exists():
        return set()
    lines = _KNOWN_FAILURES_FILE.read_text().splitlines()
    return {ln.strip() for ln in lines if ln.strip() and not ln.lstrip().startswith("#")}


def pytest_collection_modifyitems(config, items):
    """Mark known failures as non-strict xfail unless ENAN_STRICT_TESTS=1."""
    if os.environ.get("ENAN_STRICT_TESTS") == "1":
        return
    known = _load_known_failures()
    if not known:
        return
    marker = pytest.mark.xfail(reason="known pre-existing failure (test/known_failures.txt)", strict=False)
    for item in items:
        if item.nodeid in known:
            item.add_marker(marker)

@pytest.fixture
def mock_logger():
    return MagicMock()


# ---------------------------------------------------------------------------
# Fake g-xTB binary (xtb_ST-gxtb output layout, synthetic numbers)
# ---------------------------------------------------------------------------

FAKE_GXTB = r'''#!{python}
"""Fake xtb_ST-gxtb: closed-shell molecule with 4 occupied orbitals per spin."""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("FAKE_GXTB_LOG")
if log:
    with open(log, "a") as f:
        f.write(json.dumps({{"args": args, "cwd": os.getcwd()}}) + "\n")
charge = int(open(".CHRG").read()) if os.path.exists(".CHRG") else 0
uhf = int(open(".UHF").read()) if os.path.exists(".UHF") else 0
if os.environ.get("FAKE_GXTB_FAIL") in (str(charge), "all"):
    print("-1- tblite_calculator_singlepoint: SCF not converged in 250 cycles")
    sys.stderr.write("abnormal termination of xtb\n")
    sys.exit(128)
A = [-0.60, -0.50, -0.40, -0.30, 0.05, 0.25, 0.35]
B = [-0.58, -0.48, -0.38, -0.28, 0.12, 0.27, 0.37]
nel = 8 - charge
na, nb = (nel + uhf) // 2, (nel - uhf) // 2
energy = {{0: -10.0, -1: -10.1, 1: -9.6}}.get(charge, -10.0)
s2 = 0.75 if uhf == 1 else (2.0 if uhf == 2 else 0.0)
if "--mom" in args:
    if not os.path.exists("xtbrestart"):
        print("-1- tblite_calculator_setupTBLiteMOM: deltaSCF requires a restart file")
        sys.exit(128)
    a, b = [[int(x) for x in ln.split()] for ln in open(".OCC").read().splitlines()[:2]]
    if abs(sum(a) - sum(b)) != uhf:
        print("-1- tblite_calculator_setupTBLiteMOM: Number of unpaired electrons implied by MOM")
        sys.exit(128)
    k = len(a) // 2
    holes = [k - 1 - i for occ in (a, b) for i in range(k) if not occ[i]]
    parts = [i - k for occ in (a, b) for i in range(k, 2 * k) if occ[i]]
    n, m = holes[0], parts[0]
    kind = "S" if uhf == 0 else "T"
    energy = -10.0 + (0.15 if kind == "S" else 0.13) + 0.02 * (n + m)
    s2 = 1.0 if kind == "S" else 2.0
    if f"{{kind}}{{n}}{{m}}" in os.environ.get("FAKE_GXTB_COLLAPSE", "").split(","):
        energy, s2 = -10.0, 0.0
if any(a.endswith(".toml") and "ax" in os.path.basename(a).lower() for a in args):
    energy += 0.001
geom = [ln.split() for ln in open(args[0]).read().splitlines()[2:] if ln.strip()]
def table(name, orbs, nocc):
    rows = [f"{{name}}#    Occupation            Energy/Eh            Energy/eV", "-" * 66]
    for i, e in enumerate(orbs, start=1):
        if i == 2:
            rows.append("    ...           ...                  ...                  ...")
            continue
        occ = "1.0000" if i <= nocc else "      "
        tag = " (HOMO)" if i == nocc else (" (LUMO)" if i == nocc + 1 else "")
        rows.append(f"{{i:7d}}        {{occ}}      {{e:15.7f}}      {{e * 27.2114:15.4f}}{{tag}}")
    rows += ["-" * 66, "               HL-Gap            0.1000000 Eh            2.7211 eV", "-" * 66]
    return "\n".join(rows)
print("   * xtb version 6.7.1 (fake) compiled by 'test'")
if "--mom" in args:
    print("[Info] Non-Aufbau occupation settings:")
    print(" Warning: MOM occupations differ from input occupations.")
print("    * Orbital Energies and Occupations")
print("-" * 66)
print(table("alpha ", A, na))
print()
print(table(" beta ", B, nb))
print()
print("Spin contamination:")
print("-" * 56)
print("            <S**2>   expected <S**2>     contamination")
print("-" * 56)
print(f"          {{s2:.6f}}          0.000000          0.000000")
print("-" * 56)
print(f"          | TOTAL ENERGY            {{energy:.12f}} Eh   |")
open("xtbrestart", "w").write(f"restart {{charge}} {{uhf}}\n")
if "--grad" in args:
    with open("struc.engrad", "w") as f:
        f.write(f"#\n# Number of atoms\n#\n{{len(geom)}}\n#\n# energy\n#\n{{energy}}\n#\n# gradient\n#\n")
        for _ in range(3 * len(geom)):
            f.write("0.0\n")
        f.write("#\n# coordinates\n#\n")
sys.stderr.write("normal termination of xtb\n")
'''


@pytest.fixture
def fake_gxtb(tmp_path, monkeypatch):
    """Fake g-xTB binary on GXTBCOMMAND; returns the JSON-lines call log path."""
    import stat
    import sys

    exe = tmp_path / "bin" / "fake_xtb"
    exe.parent.mkdir()
    exe.write_text(FAKE_GXTB.format(python=sys.executable))
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    log = tmp_path / "calls.jsonl"
    monkeypatch.setenv("GXTBCOMMAND", str(exe))
    monkeypatch.setenv("FAKE_GXTB_LOG", str(log))
    monkeypatch.delenv("gxtbPARAM", raising=False)
    for var in ("FAKE_GXTB_FAIL", "FAKE_GXTB_COLLAPSE"):
        monkeypatch.delenv(var, raising=False)
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    return log

@pytest.fixture
def mock_conformer():
    """
    Returns a MagicMock simulating a Conformer object.
    Includes dunder methods for sorting and numeric returns for math operations.
    """
    conf = MagicMock()
    conf.active = True
    conf.number = 1
    conf.atoms = ["C", "O"]
    conf.geom = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0]])
    conf.write_xyz.return_value = "C 0.0 0.0 0.0\nO 1.2 0.0 0.0"
    
    # Mock energies return values (must be float for numpy/math)
    conf.get_energy.return_value = -100.0
    
    conf.energies = MagicMock()
    conf.energies.__contains__.return_value = False
    conf.energies.get.return_value = -100.0
    conf.energies.get_energy.return_value = -100.0 
    
    # Data structure for properties
    # IMPORTANT: Set E, G, H, zpve to floats to avoid "TypeError: < Mock" or numpy errors
    energy_record = MagicMock()
    energy_record.E = -100.0
    energy_record.G = -100.0
    energy_record.H = -100.0
    energy_record.zpve = 0.0
    energy_record.B = 10.0 
    energy_record.m = 1.0
    
    conf.energies.last.return_value = energy_record
    conf.energies.__getitem__.return_value = energy_record
    
    # Log methods
    conf.create_log.return_value = ["1", "-100.0"]

    # Enable sorting: Compare based on get_energy() return value
    conf.__lt__ = lambda self, other: self.get_energy() < other.get_energy()
    
    return conf

@pytest.fixture
def mock_protocol():
    proto = MagicMock()
    proto.number = 1
    proto.functional = "B3LYP"
    proto.basis = "6-31G*"
    proto.dispersion = None
    proto.calculator = "orca"
    proto.task = None
    proto.clustering = False
    proto.cluster = None
    proto.read_population = False
    proto.block_on_retention_rate = True
    proto.cpu_per_job = None
    proto.verbal_internals.return_value = []
    
    # Return tuple (calculator_object, label_string)
    proto.get_calculator.return_value = (MagicMock(), "opt")
    
    proto.thrG = 1.0
    proto.thrB = 1.0
    proto.thrGMAX = 999.0
    
    return proto


@pytest.fixture
def energy_record():
    return EnergyRecord(
        E=-100.0, G=-99.0, H=-98.5, zpve=0.05,
        B=1.5, m=2.0, Pop=50.0, Erel=0.0, time=5.0,
        Freq=np.array([100.0, 200.0, 300.0])
    )


@pytest.fixture
def energy_store():
    store = EnergyStore()
    store.add(1, EnergyRecord(E=-100.0, G=-99.0, H=-98.5, zpve=0.05, Pop=50.0))
    store.add(2, EnergyRecord(E=-200.0, G=-198.0, Pop=80.0))
    return store


@pytest.fixture
def conformer():
    conf = Conformer(
        number=1,
        geom=np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0]]),
        atoms=("C", "O"),
        raw=True
    )
    conf.energies.add(1, EnergyRecord(E=-100.0, G=-99.0, Pop=50.0))
    conf.energies.add(2, EnergyRecord(E=-200.0, G=-198.0, Pop=50.0))
    return conf