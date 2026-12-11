"""g-xTB through the xtb binary: output reader, ASE calculator, QE step and Δg-xTB.

The binary is replaced by the ``fake_gxtb`` fixture (test/conftest.py): same output
layout as xtb_ST-gxtb, synthetic numbers. Closed-shell molecule with 4 occupied
orbitals per spin; orbital energies (Eh)
alpha [-0.60, -0.50, -0.40, -0.30 | 0.05, 0.25, 0.35],
beta  [-0.58, -0.48, -0.38, -0.28 | 0.12, 0.27, 0.37];
E = -10.0 (neutral), -10.1 (anion), -9.6 (cation); MOM: S = -9.85 + 0.02 (n+m),
T = -9.87 + 0.02 (n+m).
"""

import json
from types import SimpleNamespace
from unittest.mock import MagicMock

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import CalculationFailed
from ase.units import Hartree

from enan_calculators._gxtb import (
    GxtbCalculator, create_gxtb_calc, exchange_from_method, gxtb_command, occ_lines, write_exchange_params,
)
from enan_calculators._gxtb_output import GxtbOutput, GxtbOutputError, read_engrad
from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.protocol import deltascf as ds
from ensemble_analyzer.protocol import qe
from ensemble_analyzer.protocol.protocol import Protocol

EV = qe.EH_TO_EV


def _atoms():
    return Atoms("CO", positions=[[0, 0, 0], [0, 0, 1.2]])


def _calls(log):
    return [json.loads(line) for line in log.read_text().splitlines()]


def _executor():
    cfg = SimpleNamespace(temperature=298.15, linear=False, cut_off=100, alpha=4, P=101.325)
    return SimpleNamespace(logger=MagicMock(), config=cfg)


def _conf(n=1):
    return Conformer(number=n, geom=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.2]]), atoms=("C", "O"))


# --- method names, parameter file, .OCC ----------------------------------------------------

def test_exchange_from_method():
    assert exchange_from_method("g-xTB") == {}
    assert exchange_from_method("gxtb") == {}
    assert exchange_from_method("AX120-g-xTB") == {"frscale": 0.12, "lrscale": 0.88}
    assert exchange_from_method("fx250-gxtb") == {"omega": 0.25}
    with pytest.raises(ValueError):
        exchange_from_method("B3LYP")


def test_write_exchange_params_only_touches_exchange(tmp_path):
    src = tmp_path / "p.toml"
    src.write_text("[other]\nfrscale = 9.0\n[exchange]\nfrscale = 0.15\nomega = 0.2\nlrscale = 0.85\n"
                   "[exchange.mulliken]\ngexp = 1.0\n")
    out = write_exchange_params(src, {"frscale": 0.12, "lrscale": 0.88}, tmp_path / "ax.toml")
    text = out.read_text()
    assert "[other]\nfrscale = 9.0" in text
    assert "frscale = 0.1200000000000000" in text and "lrscale = 0.8800000000000000" in text
    assert "omega = 0.2\n" in text
    with pytest.raises(ValueError):
        write_exchange_params(src, {"nothere": 1.0}, tmp_path / "x.toml")


def test_occ_lines_match_the_si_examples():
    assert occ_lines([("alpha", 0, "alpha", 0)]) == ("1 1 0 1 0 0\n1 1 1 0 0 0\n", 0)
    assert occ_lines([("beta", 0, "alpha", 0)]) == ("1 1 1 1 0 0\n1 1 0 0 0 0\n", 2)
    assert occ_lines([("alpha", 1, "alpha", 1)])[0].splitlines()[0] == "1 0 1 0 1 0"
    text, uhf = occ_lines([("alpha", 3, "alpha", 0)])
    assert text.splitlines()[0] == "0 1 1 1 1 0 0 0" and uhf == 0


def test_command_from_env_with_arguments(monkeypatch):
    monkeypatch.setenv("GXTBCOMMAND", "/opt/run.sh --flag")
    assert gxtb_command() == ["/opt/run.sh", "--flag"]


def test_solvent_rejected():
    with pytest.raises(ValueError, match="solvation"):
        create_gxtb_calc(0, 1, "g-xTB", solvent="water")


# --- output reader --------------------------------------------------------------------------

def test_reader_and_calculator(fake_gxtb, tmp_path):
    atoms = _atoms()
    atoms.calc = GxtbCalculator(directory="run", charge=-1, uhf=1, spinpol=True)
    assert atoms.get_potential_energy() == pytest.approx(-10.1 * Hartree)
    out = atoms.calc.output
    assert out.n_electrons() == (5, 4)
    assert out.frontier("alpha", "HOMO") == pytest.approx(0.05)
    assert out.frontier("alpha", "HOMO", 1) == pytest.approx(-0.30)
    assert out.frontier("beta", "LUMO", 1) == pytest.approx(0.27)
    with pytest.raises(GxtbOutputError, match="not printed"):
        out.frontier("alpha", "HOMO", 3)          # orbital 2: skipped row ("...")
    assert out.s2() == pytest.approx(0.75)
    call = _calls(fake_gxtb)[-1]
    assert call["args"][:2] == ["struc.xyz", "--gxtb"] and "--spinpol" in call["args"]
    assert (tmp_path / "work" / "run" / ".CHRG").read_text().strip() == "-1"
    assert (tmp_path / "work" / "run" / ".UHF").read_text().strip() == "1"


def test_forces_from_engrad(fake_gxtb):
    atoms = _atoms()
    atoms.calc = GxtbCalculator(directory="run")
    assert np.allclose(atoms.get_forces(), 0.0)
    assert "--grad" in _calls(fake_gxtb)[-1]["args"]
    energy, grad = read_engrad("run/struc.engrad")
    assert energy == pytest.approx(-10.0) and grad.shape == (2, 3)


def test_failure_raises(fake_gxtb, monkeypatch):
    monkeypatch.setenv("FAKE_GXTB_FAIL", "all")
    atoms = _atoms()
    atoms.calc = GxtbCalculator(directory="run")
    with pytest.raises(CalculationFailed, match="SCF not converged"):
        atoms.get_potential_energy()


def test_tuned_exchange_writes_a_param_copy(fake_gxtb, tmp_path):
    params = tmp_path / "gxtb.toml"
    params.write_text("[exchange]\nfrscale = 0.15\nomega = 0.2\nlrscale = 0.85\n")
    atoms = _atoms()
    atoms.calc = GxtbCalculator(directory="run", method="AX120-g-xTB", param_file=str(params))
    atoms.get_potential_energy()
    used = _calls(fake_gxtb)[-1]["args"][2]
    assert used.endswith("ax120_g_xtb.toml") and "frscale = 0.12" in open(used).read()


def test_guess_copied_only_for_the_first_run(fake_gxtb, tmp_path):
    guess = tmp_path / "guess"
    guess.write_text("orbitals S0\n")
    occ, uhf = occ_lines([("alpha", 0, "alpha", 0)])
    atoms = _atoms()
    atoms.calc = GxtbCalculator(directory="run", uhf=uhf, occ=occ, guess=str(guess))
    assert atoms.get_potential_energy() == pytest.approx((-10.0 + 0.15) * Hartree)
    assert "--mom" in _calls(fake_gxtb)[-1]["args"]
    atoms.positions[1, 2] += 0.01
    atoms.get_potential_energy()                  # second geometry: keeps its own restart
    assert open("run/xtbrestart").read().startswith("restart")


def test_mom_without_guess_fails(fake_gxtb):
    occ, uhf = occ_lines([("alpha", 0, "alpha", 0)])
    atoms = _atoms()
    atoms.calc = GxtbCalculator(directory="run", uhf=uhf, occ=occ)
    with pytest.raises(CalculationFailed):
        atoms.get_potential_energy()


# --- QE formulas and settings ----------------------------------------------------------------

def test_qe_formulas():
    plus = qe.from_anion(-10.1, a_homo=0.05, a_homo1=-0.30, b_homo=-0.28)
    assert plus["E_S0"] == pytest.approx(-10.15)
    assert plus["S1_eV"] == pytest.approx(0.35 * EV)
    assert plus["T1_eV"] == pytest.approx(0.33 * EV)
    assert plus["dEST_eV"] == pytest.approx(plus["S1_eV"] - plus["T1_eV"])
    minus = qe.from_cation(-9.6, b_lumo=-0.28, b_lumo1=0.12, a_lumo=0.05)
    assert minus["E_S0"] == pytest.approx(-9.88)
    assert minus["dEST_eV"] == pytest.approx(minus["S1_eV"] - minus["T1_eV"])


def test_mixed_rule_and_classes():
    s = dict(qe.DEFAULTS)
    assert qe.choose({"n+1": {"dEST_eV": 0.30}, "n-1": {"dEST_eV": 0.15}}, s)[0] == "n+1"
    assert qe.choose({"n+1": {"dEST_eV": 0.30}, "n-1": {"dEST_eV": 0.05}}, s)[0] == "n-1"
    assert qe.choose({"n-1": {"dEST_eV": 0.3}}, s) == ("n-1", "N+1 failed")
    assert qe.choose({"n+1": {"dEST_eV": 0.3}}, {**s, "reference": "n-1"})[0] == "n-1"
    assert [qe.classify(x, [-0.05, 0.05]) for x in (-0.2, 0.0, 0.3)] == ["N", "NZ", "P"]


def test_qe_protocol_validation():
    p = Protocol(number=1, functional="g-xTB", calculator="gxtb", qe={"reference": "N+1"})
    assert p.qe["reference"] == "n+1" and p.calculation_level == "QE-g-xTB"
    again = Protocol(number=1, functional="g-xTB", calculator="gxtb", qe=p.qe)   # restart
    assert again.qe == p.qe
    with pytest.raises(ValueError, match="gxtb"):
        Protocol(number=1, functional="b3lyp", calculator="orca", qe={})
    with pytest.raises(ValueError, match="mult"):
        Protocol(number=1, functional="g-xTB", calculator="gxtb", mult=3, qe={})
    with pytest.raises(ValueError, match="single point"):
        Protocol(number=1, functional="g-xTB", calculator="gxtb", opt=True, qe={})
    with pytest.raises(ValueError, match="unknown"):
        Protocol(number=1, functional="g-xTB", calculator="gxtb", qe={"foo": 1})
    with pytest.raises(ValueError, match="solvation"):
        Protocol(number=1, functional="g-xTB", calculator="gxtb", solvent={"solvent": "water"})


# --- QE runner + report ----------------------------------------------------------------------------

def test_qe_runner_mixed(fake_gxtb):
    from ensemble_analyzer._managers.qe_report import process_qe_step
    from ensemble_analyzer._managers.qe_runner import QERunner

    conf = _conf()
    p = Protocol(number=1, functional="g-xTB", calculator="gxtb", qe={})
    ex = _executor()
    assert QERunner(ex).run(conf, p, cpu=1)
    rec = conf.properties.get(1)
    # N+1 (9 e): ε^β_H - ε^α_H-1 = -0.28 + 0.30; N-1 (7 e): ε^β_L+1 - ε^α_L = 0.12 - 0.05 -> N+1 kept
    assert rec.values["dEST_eV_np1"] == pytest.approx(0.02 * EV)
    assert rec.values["dEST_eV_nm1"] == pytest.approx(0.07 * EV)
    assert rec.labels["reference"] == "n+1" and rec.labels["class"] == "P"
    assert conf.energies["1"].E == pytest.approx(-10.15)
    charges = sorted(open(f"{c['cwd']}/.CHRG").read().strip() for c in _calls(fake_gxtb))
    assert charges == ["-1", "1"]

    summary = process_qe_step([conf], p, ex.logger, 298.15)
    assert summary["boltzmann_average"]["dEST_eV"] == pytest.approx(0.02 * EV)
    assert summary["counts"] == {"P": 1, "NZ": 0, "N": 0}


def test_qe_runner_falls_back_and_fails(fake_gxtb, monkeypatch):
    from ensemble_analyzer._managers.qe_runner import QERunner

    p = Protocol(number=1, functional="g-xTB", calculator="gxtb", qe={})
    monkeypatch.setenv("FAKE_GXTB_FAIL", "-1")
    conf = _conf()
    assert QERunner(_executor()).run(conf, p, cpu=1)
    assert conf.properties.get(1).labels["reference"] == "n-1"
    monkeypatch.setenv("FAKE_GXTB_FAIL", "all")
    conf = _conf(2)
    assert not QERunner(_executor()).run(conf, p, cpu=1)
    assert not conf.active


# --- Δg-xTB ---------------------------------------------------------------------------------------

def test_deltascf_gxtb_settings():
    s = ds.normalize_settings({}, 1, "gxtb")
    assert s["excitation"] == "window:2x2" and s["spin_purify"] is False
    assert ds.normalize_settings({"spin_purify": True}, 1, "gxtb")["spin_purify"] is True
    assert ds.normalize_settings({"excitation": "Window:3x1"}, 1, "gxtb")["excitation"] == "window:3x1"
    with pytest.raises(ValueError, match="gxtb only"):
        ds.normalize_settings({"excitation": "window:2x2"}, 1, "orca")
    assert ds.window_excitations(2, 2) == [(0, 0), (0, 1), (1, 0), (1, 1)]


def test_deltascf_gxtb_checks_mult():
    p = Protocol(number=1, functional="g-xTB", calculator="gxtb", mult=3, deltascf={})
    with pytest.raises(ValueError, match="mult 1"):
        ds.check_protocols([p])


def test_deltascf_gxtb_window(fake_gxtb, monkeypatch):
    from ensemble_analyzer._managers.gxtb_deltascf import GxtbDeltaSCF

    monkeypatch.setenv("FAKE_GXTB_COLLAPSE", "S00")     # S(HOMO->LUMO) collapses to S0
    p = Protocol(number=1, functional="g-xTB", calculator="gxtb", deltascf={})
    ds.check_protocols([p])
    conf = _conf()
    assert GxtbDeltaSCF(_executor()).run(conf, p, cpu=1)
    rec = conf.properties.get(1)
    assert rec.values["S1_eV"] == pytest.approx(0.17 * EV)      # lowest surviving singlet: (0,1)/(1,0)
    assert rec.values["T1_eV"] == pytest.approx(0.13 * EV)      # T(HOMO->LUMO)
    assert rec.values["dEST_eV"] == pytest.approx(0.04 * EV)
    assert conf.energies["1"].E == pytest.approx(-9.83)         # broken-symmetry S1 (default)
    data = json.loads(open("conf_1/protocol_1/deltascf/excitation.json").read())
    assert (data["n"], data["m"]) in ((0, 1), (1, 0))
    mom_calls = [c for c in _calls(fake_gxtb) if "--mom" in c["args"]]
    assert len(mom_calls) == 8                                  # 2x2 window, S and T


def test_deltascf_gxtb_spin_purified(fake_gxtb):
    from ensemble_analyzer._managers.gxtb_deltascf import GxtbDeltaSCF

    p = Protocol(number=1, functional="g-xTB", calculator="gxtb",
                 deltascf={"excitation": "HOMO->LUMO", "spin_purify": True})
    conf = _conf()
    assert GxtbDeltaSCF(_executor()).run(conf, p, cpu=1)
    # Yamaguchi: E_S = (E_BS <S2>_T - E_T <S2>_BS) / (<S2>_T - <S2>_BS) = 2 E_BS - E_T
    assert conf.energies["1"].E == pytest.approx(2 * -9.85 - -9.87)
    assert conf.properties.get(1).labels["singlet"] == "AP"


def test_deltascf_gxtb_all_collapsed(fake_gxtb, monkeypatch):
    from ensemble_analyzer._managers.gxtb_deltascf import GxtbDeltaSCF

    monkeypatch.setenv("FAKE_GXTB_COLLAPSE", "S00")
    p = Protocol(number=1, functional="g-xTB", calculator="gxtb", deltascf={"excitation": "HOMO->LUMO"})
    conf = _conf()
    assert not GxtbDeltaSCF(_executor()).run(conf, p, cpu=1)
    assert not conf.active


def test_mom_reference_at_every_geometry(fake_gxtb, monkeypatch):
    occ, uhf = occ_lines([("alpha", 0, "alpha", 0)])
    atoms = _atoms()
    atoms.calc = GxtbCalculator(directory="run", uhf=uhf, occ=occ, mom_reference=True, min_gap_ev=0.1)
    atoms.get_potential_energy()
    atoms.positions[1, 2] += 0.01
    atoms.get_potential_energy()
    calls = _calls(fake_gxtb)
    # S0 (restricted) before each MOM run, MOM restarted from it
    assert ["--mom" in c["args"] for c in calls] == [False, True, False, True]
    assert all(c["cwd"].endswith("run/s0") for c in calls[::2])
    assert atoms.calc.results["e_s0"] == pytest.approx(-10.0)
    monkeypatch.setenv("FAKE_GXTB_COLLAPSE", "S00")
    atoms.positions[1, 2] += 0.01
    with pytest.raises(CalculationFailed, match="collapse"):
        atoms.get_potential_energy()


def test_deltascf_gxtb_opt(fake_gxtb):
    from ensemble_analyzer._managers.gxtb_deltascf import GxtbDeltaSCF

    p = Protocol(number=1, functional="g-xTB", calculator="gxtb", opt=True,
                 deltascf={"excitation": "HOMO->LUMO"})
    conf = _conf()
    assert GxtbDeltaSCF(_executor()).run(conf, p, cpu=1)
    rec = conf.properties.get(1)
    assert rec.values["S1_eV"] == pytest.approx(0.15 * EV)
    assert rec.values["dEST_eV"] == pytest.approx(0.02 * EV)
    opt_calls = [c for c in _calls(fake_gxtb) if "/deltascf/opt" in c["cwd"]]
    assert opt_calls and any(c["cwd"].endswith("opt/s0") for c in opt_calls)
