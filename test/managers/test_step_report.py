"""End-of-step report: the output.out block of a step and step_<n>.json (step_report)."""

import io
import json
import logging
import os
from pathlib import Path

import numpy as np
import pytest

from ensemble_analyzer._logger.logger import Logger
from ensemble_analyzer._managers.pruning_manager import PruningManager
from ensemble_analyzer._managers.step_report import StepReport, step_header, step_type
from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.conformer.energy_data import EnergyRecord, copy_thermochemical_corrections
from ensemble_analyzer.conformer.spectral_data import SpectralRecord
from ensemble_analyzer.protocol.protocol import Protocol

EXPECTED = Path(__file__).parent / "data" / "step_report_expected.txt"
T = 298.15


@pytest.fixture
def log():
    """Real Logger at INFO, writing bare messages to a buffer (log.text())."""
    buf = io.StringIO()
    lg = Logger(f"step_report_{id(buf)}", level=logging.INFO)
    h = logging.StreamHandler(buf)
    h.setFormatter(logging.Formatter("%(message)s"))
    lg.addHandler(h)
    lg.text = buf.getvalue
    return lg


@pytest.fixture(autouse=True)
def _in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def _conf(n, E, G_E=None, B=0.05, freq=None, step=0):
    c = Conformer(number=n, geom=np.array([[0.0, 0.0, 0.0], [1.1 + 0.01 * n, 0.0, 0.0]]), atoms=("C", "O"), raw=True)
    thermo = G_E is not None
    c.energies.add(str(step), EnergyRecord(
        E=E, G=E + G_E if thermo else np.nan, G_E=G_E if thermo else np.nan,
        zpve=0.1 if thermo else np.nan, H=0.12 if thermo else np.nan, B=B, time=300.0 + n,
        Freq=np.array(freq, dtype=float) if freq is not None else None))
    return c


def _prune(log, confs, protocol):
    pm = PruningManager(log)
    pm.prune_ensemble(confs, protocol)
    pm.calculate_relative_energies(confs, T, protocol)
    return pm


def _report(log, confs, protocol, pm=None, **kw):
    entered = kw.pop("entered", [c.number for c in confs])
    rep = StepReport(conformers=confs, protocol=protocol, logger=log, temperature=T, entered=entered,
                     pruning=pm, **kw)
    fname = rep.render()
    return rep, json.loads(Path(fname).read_text())


def _table_header(text, first="Conf", index=0):
    """Column names of the index-th table whose first column is ``first``."""
    heads = [l for l in text.splitlines() if l.startswith(first + " ")]
    return [h.strip() for h in heads[index].split("    ") if h.strip()]


def _opt_freq():
    p = Protocol(number=0, functional="r2SCAN-3c", opt=True, freq=True, thrGMAX=3.5)
    confs = [_conf(1, -684.705655, 0.11347, 0.05782, [12.0, 50.0]),
             _conf(2, -684.703985, 0.11318, 0.06078, [-35.2, 40.0]),
             _conf(3, -684.703980, 0.11318, 0.06078, [20.0]),     # duplicate of 2
             _conf(4, -684.690000, 0.11200, 0.05500, [30.0])]     # above the window
    return p, confs


# ---------------------------------------------------------------------------
# Header
# ---------------------------------------------------------------------------

def test_step_type_and_header():
    p = Protocol(number=2, functional="CAM-B3LYP", basis="def2-TZVP", nroots=30,
                 solvent={"solvent": "acetonitrile", "smd": False}, cpu_per_job=4, comment="UV")
    assert step_type(p) == "SP + TD-DFT"
    header, sub = step_header(p, cpu=8)
    assert header == "CAM-B3LYP/def2-TZVP | orca | CPCM(acetonitrile) | charge 0, mult 1"
    assert sub == "2 jobs at a time, 4 CPU each | nroots 30 | UV"
    ts = Protocol(number=1, functional="r2SCAN-3c", freq=True, ts=True)
    assert step_type(ts) == "OPT+FREQ (TS)"       # a TS step always optimises
    assert step_header(ts)[1] is None


# ---------------------------------------------------------------------------
# Energy table per step type
# ---------------------------------------------------------------------------

def test_opt_freq_table_and_json(log):
    p, confs = _opt_freq()
    pm = _prune(log, confs, p)
    _, data = _report(log, confs, p, pm)
    text = log.text()
    assert _table_header(text) == ["Conf", "∆G [kcal/mol]", "Pop [%]", "∆E [kcal/mol]", "B [cm⁻¹]", "imag"]
    rows = [l.split() for l in text.splitlines() if l[:1].isdigit()]
    assert [r[0] for r in rows] == ["1", "2"]                # sorted by ∆G
    assert rows[1][-1] == "1"                                # one imaginary frequency
    assert "Population: Boltzmann on G at 298.15 [K] over 2 active conformers" in text
    assert "Boltzmann averages: E = " in text and "[Eh]" in text
    # JSON from the same data
    assert data["n_in"] == 4 and data["n_out"] == 2
    assert data["conformers"]["2"]["imag"] == [-35.2]
    assert data["conformers"]["3"]["removed_by"].startswith("duplicate of 2")
    assert data["conformers"]["4"]["removed_by"].startswith("energy window")
    assert data["pruning"]["energy_window"]["removed"].keys() == {"4"}
    assert data["pruning"]["duplicates"][0]["check"] == 3
    assert sum(c["Pop"] for c in data["conformers"].values() if c["active"]) == pytest.approx(100)


def test_pruning_lines(log):
    p, confs = _opt_freq()
    pm = _prune(log, confs, p)
    assert pm.summary_lines() == ["energy window 3.5 [kcal/mol]: 1 removed (CONF 004 8.90)", "duplicates: 1 removed"]
    assert pm.pruned_by()[3].startswith("duplicate of 2 (E+B)")
    table = pm.duplicates_table()
    assert list(table) == ["Check", "Ref", "∆E [kcal/mol]", "∆B [cm⁻¹]", "∆m [D]", "RMSD [Å]", "Criterion"]
    assert table["∆m [D]"] == ["-"]                          # no dipole: no 'nan'


def test_ts_column_and_check(log):
    p = Protocol(number=2, functional="r2SCAN-3c", freq=True, ts=True, no_prune=True)
    confs = [_conf(1, -10.0, 0.1, 0.01, [-404.39, 20.0], step=2), _conf(5, -9.999, 0.1, 0.01, [-419.41, -30.0], step=2)]
    pm = _prune(log, confs, p)
    rep, _ = _report(log, confs, p, pm)
    text = log.text()
    assert "ν‡ [cm⁻¹]" in _table_header(text) and "imag" not in _table_header(text)
    assert "TS check: 1/2 conformers with exactly one imaginary frequency" in text
    assert "Warnings: TS without exactly one imaginary frequency: CONF 005" in text
    assert rep.summary_row(12.0)["warnings"] == 1


def test_sp_without_thermochemistry(log):
    """SP with no earlier frequencies: ∆E only, one aggregated warning instead of one per conformer."""
    p = Protocol(number=0, functional="wB97X-D4rev", basis="def2-QZVPP")
    confs = [_conf(1, -685.29, B=1), _conf(2, -685.289, B=1)]
    for c in confs:
        log.missing_previous_thermo(c.number)
    pm = _prune(log, confs, p)
    _report(log, confs, p, pm)
    text = log.text()
    assert _table_header(text) == ["Conf", "∆E [kcal/mol]", "Pop [%]"]   # no G, no placeholder B
    assert "Population: Boltzmann on E" in text
    assert text.count("without previous thermochemistry") == 1
    assert "2/2 conformers without previous thermochemistry, weighted on E (CONF 001, 002)" in text


def test_sp_with_thermochemistry_from_earlier_step(log):
    p0, confs = _opt_freq()
    p1 = Protocol(number=1, functional="wB97X-D4rev", basis="def2-QZVPP")
    for c in confs[:2]:
        c.energies.add("1", EnergyRecord(E=c.energies["0"].E - 0.58, B=c.energies["0"].B))
        copy_thermochemical_corrections(c, 1)
    confs = confs[:2]
    pm = _prune(log, confs, p1)
    _, data = _report(log, confs, p1, pm)
    assert "Boltzmann on G = E(step 1) + (G-E)(step 0)" in log.text()
    assert data["population_from"] == "G = E(step 1) + (G-E)(step 0)"


def test_ml_step(log):
    p = Protocol(number=0, functional="aimnet2", calculator="aimnet", opt=True)
    confs = [_conf(n, -684.5 + 0.001 * n) for n in (1, 2, 3)]
    pm = _prune(log, confs, p)
    _report(log, confs, p, pm)
    assert _table_header(log.text()) == ["Conf", "∆E [kcal/mol]", "Pop [%]", "B [cm⁻¹]"]


def test_internals_and_clusters(log):
    p = Protocol(number=0, functional="r2SCAN-3c", opt=True, monitor_internals=[[0, 1]], no_prune=True)
    confs = [_conf(1, -1.0), _conf(2, -0.999)]
    confs[0].cluster, confs[1].cluster = 0, 1
    pm = _prune(log, confs, p)
    _report(log, confs, p, pm)
    header = _table_header(log.text())
    assert header[-2:] == ["B 0-1 [Å]", "Cluster"]


def test_units_in_brackets(log):
    """Every column with a unit writes it as [unit]."""
    p, confs = _opt_freq()
    _report(log, confs, p, _prune(log, confs, p))
    for h in _table_header(log.text()):
        assert "(" not in h or "[" in h


def test_failed_conformers_in_warnings_and_json(log):
    p, confs = _opt_freq()
    confs[3].active = False
    pm = _prune(log, confs[:3], p)
    _, data = _report(log, confs, p, pm, failed={4: "abnormal termination"})
    assert "Warnings: 1/4 failed (CONF 004)" in log.text()
    assert data["conformers"]["4"]["removed_by"] == "abnormal termination"
    assert data["warnings"] == ["1/4 failed (CONF 004)"]


# ---------------------------------------------------------------------------
# Excited states, spectra, QE
# ---------------------------------------------------------------------------

def _tddft(emax=(6.85, 6.21)):
    p = Protocol(number=1, functional="CAM-B3LYP", basis="def2-TZVP", nroots=10, no_prune=True)
    confs = []
    for n, e in zip((1, 2), emax):
        c = _conf(n, -1184.9 + 0.001 * n, step=1)
        x = np.linspace(3.9, e, 10)
        f = np.full(10, 0.01); f[6] = 0.73
        r = np.linspace(-10, 10, 10); r[4] = -45.3
        c.graphs_data.add(1, "UV", SpectralRecord(X=x, Y=f))
        c.graphs_data.add(1, "ECD", SpectralRecord(X=x, Y=r))
        confs.append(c)
    return p, confs


def test_excited_states_table(log):
    p, confs = _tddft()
    rep, data = _report(log, confs, p, _prune(log, confs, p))
    text = log.text()
    assert _table_header(text, index=1) == ["Conf", "Pop [%]", "S1 [eV] (f)", "Brightest [eV] (f)", "|R| max [eV] (R)",
                                   "Roots", "E max [eV]"]
    assert "Boltzmann averages: S1 = 3.900 [eV]" in text
    assert "Coverage" not in text and "increase nroots" not in text
    assert not {"complete", "short", "coverage_eV", "window_hi_eV"} & set(data["excited_states"])
    assert data["excited_states"]["conformers"]["2"]["E_max_eV"] == pytest.approx(6.21)
    assert not rep.summary_row(1.0)["warnings"]


def test_excited_states_with_experimental_spectrum(log):
    p, confs = _tddft(emax=(6.0, 6.02))
    spectra = [{"graph_type": "UV", "shift": 0.12, "fwhm": 0.31, "unit": "eV", "reference": "uv_ref.dat",
                "similarity": 87.1, "similarity_unweighted": 80.0, "converged": True,
                "file": "UV_p1_comp.xy"}]
    _, data = _report(log, confs, p, _prune(log, confs, p), spectra=spectra)
    text = log.text()
    assert "Coverage" not in text
    assert "UV   shift +0.12 [eV], FWHM 0.31 [eV], similarity 87.1 [%]" in text
    assert data["spectra"]["UV"]["file"] == "UV_p1_comp.xy"


def test_no_excited_states_for_deltascf(log):
    p, confs = _tddft()
    p.deltascf = {"states": ["S1"]}
    p.calculator = "orca"
    _report(log, confs, p, _prune(log, confs, p))
    assert "Excited states" not in log.text()


def test_report_failure_does_not_stop_the_step(log, monkeypatch):
    from ensemble_analyzer._managers import step_report as sr
    p, confs = _opt_freq()

    def boom(rep, notes):
        raise RuntimeError("broken section")

    monkeypatch.setattr(sr, "SECTIONS", [boom] + sr.SECTIONS)
    _report(log, confs, p, _prune(log, confs, p))
    assert "boom report of protocol 0 failed: broken section" in log.text()
    assert "Population:" in log.text()


# ---------------------------------------------------------------------------
# Snapshot of a two-step block (OPT+FREQ, then SP + TD-DFT)
# ---------------------------------------------------------------------------

def _two_steps(log) -> str:
    p0, confs = _opt_freq()
    header, sub = step_header(p0, cpu=8)
    log.protocol_start(0, step_type(p0), p0.functional, p0.basis, 4, header=header, subtitle=sub)
    log.begin_jobs(4)
    for c in confs:
        r = c.energies["0"]
        log.calculation_success(c.number, 0, r.E, r.G, r.time, r.Freq)
    pm = _prune(log, confs, p0)
    log.pruning_summary(0, 4, 2, 2, details=pm.summary_lines())
    log.table(None, pm.duplicates_table(), "keys")
    _report(log, confs, p0, pm, spectra=[{"graph_type": "IR", "shift": 1.0, "fwhm": 10.0, "unit": "cm⁻¹",
                                          "reference": None, "converged": True, "file": "IR_p0_comp.xy"}])

    p1 = Protocol(number=1, functional="CAM-B3LYP", basis="def2-TZVP", nroots=10,
                  solvent={"solvent": "acetonitrile", "smd": False})
    active = [c for c in confs if c.active]
    for c, e in zip(active, (6.85, 6.21)):
        c.energies.add("1", EnergyRecord(E=c.energies["0"].E - 0.5, time=1000.0, B=c.energies["0"].B))
        copy_thermochemical_corrections(c, 1)
        x = np.linspace(3.9, e, 10)
        f = np.full(10, 0.01); f[6] = 0.73
        r = np.linspace(-10, 10, 10); r[4] = -45.3
        c.graphs_data.add(1, "UV", SpectralRecord(X=x, Y=f))
        c.graphs_data.add(1, "ECD", SpectralRecord(X=x, Y=r))
    header, sub = step_header(p1, cpu=8)
    log.protocol_start(1, step_type(p1), p1.functional, p1.basis, len(active) + 1, header=header, subtitle=sub)
    log.begin_jobs(len(active) + 1)   # CONF 009 fails
    log.calculation_failed(9, "abnormal termination")
    for c in active:
        r = c.energies["1"]
        log.calculation_success(c.number, 1, r.E, r.G, r.time, None)
    pm = _prune(log, confs, p1)
    log.pruning_summary(1, 2, 2, 0, details=pm.summary_lines())
    _report(log, confs, p1, pm, entered=[1, 2, 9], failed={9: "abnormal termination"})
    return log.text()


def test_snapshot_two_steps(log):
    text = _two_steps(log)
    if os.environ.get("ENAN_UPDATE_SNAPSHOT"):   # regenerate, then review the diff by hand
        EXPECTED.write_text(text, encoding="utf-8")
    assert text == EXPECTED.read_text(encoding="utf-8")


def test_warnings_count_ml_retries():
    from types import SimpleNamespace
    from unittest.mock import MagicMock
    from ensemble_analyzer._managers.step_report import section_warnings
    rep = SimpleNamespace(entered=[1, 2, 3], failed={}, warnings=[], logger=MagicMock())
    section_warnings(rep, {"ml_retry": [2]})
    assert "1/3 ML optimisations retried with half maxstep (CONF 002)" in rep.logger.warning.call_args.args[0]
