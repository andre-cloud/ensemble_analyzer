"""ML optimisation: a constraint failure is retried with half the step, then
deactivates only that conformer (FIX_ML_OPT_CRASH.md)."""

from types import SimpleNamespace
from unittest.mock import MagicMock

import numpy as np
import pytest
from ase.build import molecule
from ase.calculators.emt import EMT

from ensemble_analyzer._managers.calculation_executor import CalculationExecutor
from ensemble_analyzer.calculators._ml_base import BaseMlCalc

ERR = "FixInternals.adjust_positions did not converge."


def _calc(tmp_path, monkeypatch, constraints, fail_on):
    """BaseMlCalc on EMT ethanol whose optimiser raises for the maxsteps in ``fail_on``."""
    monkeypatch.chdir(tmp_path)
    atoms = molecule("CH3CH2OH")
    protocol = SimpleNamespace(number=1, constraints=constraints, ts=False, freq=False,
                               maxstep=0.2, fmax=0.05, maxiter=50, charge=0, mult=1)
    conf = SimpleNamespace(folder="conf_1", get_ase_atoms=lambda calc: atoms, last_geometry=None)
    notes = []
    calc = BaseMlCalc(protocol=protocol, cpu=1, conf=conf, on_retry=notes.append)
    calc.label = "fake"
    calc.notes = notes
    monkeypatch.setattr(calc, "_get_ml_calculator", lambda *a, **k: EMT())
    calls = []

    def fake_run(at, maxstep, logdir):
        calls.append(maxstep)
        at.positions += 0.5          # a partial, failing optimisation moves the atoms
        if maxstep in fail_on:
            raise ValueError(ERR)

    monkeypatch.setattr(calc, "_run_optimiser", fake_run)
    return calc, atoms, conf, calls


def test_constraint_failure_recovered_with_half_step(tmp_path, monkeypatch):
    calc, atoms, conf, calls = _calc(tmp_path, monkeypatch, [[1, 2, 3, 4]], fail_on={0.2})
    start = atoms.get_positions().copy()
    calc.optimisation()
    assert calls == [0.2, 0.1]
    assert calc.notes == [f"retried with maxstep 0.1 after: {ERR}"]
    # the retry starts from the input geometry, not from the failed one
    np.testing.assert_allclose(conf.last_geometry, start + 0.5)


def test_constraint_failure_twice_propagates(tmp_path, monkeypatch):
    calc, _, _, calls = _calc(tmp_path, monkeypatch, [[1, 2, 3, 4]], fail_on={0.2, 0.1})
    with pytest.raises(ValueError, match=r"FixInternals.*also after the retry with maxstep 0\.1"):
        calc.optimisation()
    assert calls == [0.2, 0.1]


def test_no_retry_without_constraints(tmp_path, monkeypatch):
    calc, _, _, calls = _calc(tmp_path, monkeypatch, [], fail_on={0.2})
    with pytest.raises(ValueError):
        calc.optimisation()
    assert calls == [0.2]
    assert calc.notes == []


def test_executor_deactivates_only_the_failing_conformer():
    ex = CalculationExecutor.__new__(CalculationExecutor)
    ex.logger = MagicMock()
    ex.failure_reason = {}
    ex.config = SimpleNamespace(cpu=1, temperature=298.15, linear=False, cut_off=100, alpha=4, P=101.325)
    protocol = MagicMock(calculator="aimnet", qe=None, deltascf=None, nroots=None, number=2)
    protocol.get_calculator.side_effect = ValueError(ERR)
    conf = MagicMock(number=7)
    assert ex._run_single(1, conf, protocol, cpu=1, attempt=0) is False
    assert ex.failure_reason[7] == f"ValueError: {ERR}"


def test_executor_logs_the_retry_and_times_the_optimisation(monkeypatch):
    """The ✓ line says the optimisation was retried, the step Warnings count it,
    and the time includes the optimisation run inside get_calculator."""
    import time as _time
    from ensemble_analyzer.conformer.conformer import Conformer
    ex = CalculationExecutor.__new__(CalculationExecutor)
    ex.logger = MagicMock()
    ex.failure_reason = {}
    ex.config = SimpleNamespace(cpu=1, temperature=298.15, linear=False, cut_off=100, alpha=4, P=101.325)
    atoms = molecule("CH4")
    atoms.calc = EMT()

    def get_calculator(cpu, conf, on_retry=None, **kw):
        _time.sleep(0.2)                       # the optimisation
        on_retry("retried with maxstep 0.1 after: " + ERR)
        return atoms.calc, "fake"

    protocol = MagicMock(calculator="aimnet", qe=None, deltascf=None, nroots=None, number=2, opt=False, freq=False)
    protocol.get_calculator.side_effect = get_calculator
    conf = Conformer(number=4, geom=atoms.get_positions(), atoms=tuple(atoms.get_chemical_symbols()))
    monkeypatch.setattr(conf, "get_ase_atoms", lambda calc: atoms)
    assert ex._run_single(1, conf, protocol, cpu=1, attempt=0)
    kw = ex.logger.calculation_success.call_args.kwargs
    assert kw["note"].startswith("retried with maxstep 0.1")
    assert kw["elapsed_time"] >= 0.2
    ex.logger.note.assert_called_with("ml_retry", 4)
