"""ΔSCF spectrum (deltascf + nroots, ORCA >= 7 AutoDeltaSCF): runner, stored data, report.

ORCA is not run: ``execute`` copies a real ORCA 7.0.0 output (test/parsers/data/orca7/enan).
"""

import json
import shutil
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import numpy as np
import pytest

from ensemble_analyzer._managers.autodscf_report import process_autodscf_step
from ensemble_analyzer._managers.autodscf_runner import AutoDeltaSCFRunner
from ensemble_analyzer._managers.calculation_executor import CalculationExecutor
from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.protocol.protocol import Protocol

DATA = Path(__file__).parents[1] / "parsers" / "data" / "orca7" / "enan"
H2CO = np.array([[0, 0, 0], [0, 0, 1.205], [0, 0.943, -0.587], [0, -0.943, -0.587]], dtype=float)


@pytest.fixture(autouse=True)
def _orca7(monkeypatch, tmp_path):
    monkeypatch.setenv("ORCAVERSION", "7.0.0")
    monkeypatch.chdir(tmp_path)


def _executor():
    cfg = SimpleNamespace(temperature=298.15, linear=False, cut_off=100, alpha=4, P=101.325)
    return SimpleNamespace(logger=MagicMock(), config=cfg)


def _protocol(n=2, **deltascf):
    return Protocol(number=n, functional="B3LYP", basis="def2-SVP", calculator="orca",
                    deltascf=deltascf, nroots=3, add_input="%scf TolE 1e-8 end")


def _run(conf, protocol, fixture, executor=None):
    """Run the step; ORCA is replaced by a copy of ``fixture``. Returns (ok, input text)."""
    seen = {}

    def fake_execute(directory, profile):
        directory = Path(directory)
        seen["input"] = (directory / "orca.inp").read_text()
        shutil.copy(DATA / f"{fixture}.out", directory / "orca.out")
        (directory / "orca_Compound_1.gbw").write_bytes(b"gbw")

    with patch("enan_calculators._orca.shutil.which", return_value="orca"), \
         patch("ase.calculators.orca.OrcaTemplate.execute", side_effect=fake_execute):
        ok = AutoDeltaSCFRunner(executor or _executor()).run(conf, protocol, cpu=1)
    return ok, seen.get("input", "")


def test_runner_input_and_stored_spectrum():
    conf = Conformer(number=1, geom=H2CO, atoms=("C", "O", "H", "H"))
    conf.energies.add("1", MagicMock(G_E=np.nan))
    p = _protocol(gmh=True)
    ok, text = _run(conf, p, "12_h2co_autodscf_spinpur")
    assert ok and conf.active
    # input: step keywords in every Compound step, spin purification, user blocks kept
    assert "AutoDeltaSCF vDSCF(SpinPurification = true);" in text
    assert "AutoDeltaSCFNRoots = 3" in text and "PrintGMH = true" in text
    assert text.count("! UKS B3LYP def2-SVP") >= 4 and "TolE 1e-8" in text and "%pal nprocs 1" in text
    assert "* xyzfile 0 3 geom.xyz" in text and "* xyzfile 0 1 geom.xyz" in text
    assert (Path("conf_1/protocol_2/autodscf/geom.xyz").read_text().splitlines()[0] == "4")
    # energy of the ground-state step, UV sticks of the purified singlets, no ECD
    assert conf.energies["2"].E == pytest.approx(-114.356152524528)
    uv = conf.graphs_data[2, "UV"]
    np.testing.assert_allclose(uv.X, [3.661686, 8.208906, 9.48463])
    assert not conf.graphs_data.has_graph_type(2, "ECD")
    rec = conf.properties.get(2)
    assert rec.kind == "autodscf" and rec.values["n_kept"] == 3 and rec.values["GMH2_eV"] == pytest.approx(3.226569)
    assert rec.labels["occ2"] == "0,0,1"
    assert Path("conf_1/protocol_2/orca.gbw").exists()
    assert Path("conf_1/protocol_2/1_p2_orca.out").exists()
    states = json.loads(Path("conf_1/protocol_2/autodscf/states.json").read_text())
    assert len(states) == 6 and sum(s["kept"] for s in states) == 3


def test_runner_moread_from_reference_step():
    conf = Conformer(number=1, geom=H2CO, atoms=("C", "O", "H", "H"))
    conf.energies.add("1", MagicMock(G_E=np.nan))
    Path("conf_1/protocol_1").mkdir(parents=True)
    Path("conf_1/protocol_1/orca.gbw").write_bytes(b"gbw")
    p = _protocol()
    p.deltascf["reference_step"] = 1
    _, text = _run(conf, p, "12_h2co_autodscf_spinpur")
    gs = text.split("Step_End")[0]
    assert "MORead" in gs and "protocol_1/orca.gbw" in gs


def test_runner_without_table_deactivates():
    conf = Conformer(number=1, geom=H2CO, atoms=("C", "O", "H", "H"))
    ex = _executor()
    ok, _ = _run(conf, _protocol(), "07_h2co_deltascf", ex)
    assert not ok and not conf.active
    assert "no 'DeltaSCF ABSORPTION SPECTRUM'" in str(ex.logger.warning.call_args)


def test_executor_dispatches_spectrum_steps():
    ex = CalculationExecutor.__new__(CalculationExecutor)
    ex.logger = MagicMock()
    conf = Conformer(number=1, geom=H2CO, atoms=("C", "O", "H", "H"))
    with patch("ensemble_analyzer._managers.autodscf_runner.AutoDeltaSCFRunner.run", return_value=True) as spec, \
         patch("ensemble_analyzer._managers.deltascf_runner.DeltaSCFRunner.run", return_value=True) as single:
        assert ex._run_single(1, conf, _protocol(), cpu=1, attempt=0)
        assert spec.called and not single.called
        single_state = Protocol(number=3, functional="B3LYP", basis="def2-SVP", calculator="orca", deltascf={})
        assert ex._run_single(1, conf, single_state, cpu=1, attempt=0)
        assert single.called and spec.call_count == 1


def test_report():
    confs = []
    for n, fixture in ((1, "12_h2co_autodscf_spinpur"), (2, "11_h2co_autodscf")):
        conf = Conformer(number=n, geom=H2CO, atoms=("C", "O", "H", "H"))
        conf.energies.add("1", MagicMock(G_E=np.nan))
        _run(conf, _protocol(), fixture)
        conf.energies["2"].Pop = 50.0   # EnergyRecord.Pop is in %
        confs.append(conf)
    log = MagicMock()
    data = process_autodscf_step(confs, _protocol(), log)
    assert data["conformers"]["1"]["Pop"] == pytest.approx(50.0)
    assert sum(ln["kept"] for ln in data["conformers"]["1"]["lines"]) == 3
    title, rows, headers = log.table.call_args.args
    assert rows[0][:2] == ["1", "50.00"] and headers[-2:] == ["Kept", "E max [eV]"]
    assert not log.warning.called
    assert not list(Path(".").glob("autodscf_summary_protocol_*.json"))


def test_runner_removes_stale_output_of_a_crashed_run():
    conf = Conformer(number=1, geom=H2CO, atoms=("C", "O", "H", "H"))
    run_dir = Path("conf_1/protocol_2/autodscf")
    run_dir.mkdir(parents=True)
    shutil.copy(DATA / "12_h2co_autodscf_spinpur.out", run_dir / "orca.out")   # left by an earlier run
    ex = _executor()
    with patch("enan_calculators._orca.shutil.which", return_value="orca"), \
         patch("ase.calculators.orca.OrcaTemplate.execute", side_effect=RuntimeError("orca not found")):
        ok = AutoDeltaSCFRunner(ex).run(conf, _protocol(), cpu=1)
    assert not ok and not conf.active
    assert "orca not found" in str(ex.logger.warning.call_args_list[0])
