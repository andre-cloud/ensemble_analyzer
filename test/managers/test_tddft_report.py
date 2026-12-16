"""Excited states of a TD-DFT step (tddft_report)."""

import numpy as np
import pytest

from ensemble_analyzer._managers import tddft_report as td
from ensemble_analyzer.conformer.conformer import Conformer
from ensemble_analyzer.conformer.spectral_data import SpectralRecord


def _conf(n, x, f, r=None, step=3):
    c = Conformer(number=n, geom=np.zeros((1, 3)), atoms=("H",), raw=True)
    c.graphs_data.add(step, "UV", SpectralRecord(X=np.array(x), Y=np.array(f)))
    if r is not None:
        c.graphs_data.add(step, "ECD", SpectralRecord(X=np.array(x), Y=np.array(r)))
    return c


def test_conformer_states_uv_and_ecd():
    c = _conf(1, [5.1, 3.9, 6.8, 4.4], [0.73, 0.012, 0.2, 0.05], [10.0, -2.0, 3.0, -45.3])
    s = td.conformer_states(c, 3)
    assert s["n_roots"] == 4
    assert (s["S1_eV"], s["S1_f"]) == (3.9, 0.012)          # lowest root, not the first printed
    assert (s["bright_eV"], s["bright_f"]) == (5.1, 0.73)
    assert (s["Rmax_eV"], s["Rmax_R"]) == (4.4, -45.3)      # largest |R|, sign kept
    assert s["E_max_eV"] == 6.8


def test_conformer_states_uv_only_and_missing():
    s = td.conformer_states(_conf(1, [4.0, 5.0], [0.1, 0.2]), 3)
    assert "Rmax_eV" not in s
    assert td.conformer_states(_conf(1, [4.0], [0.1]), 2) is None   # no sticks in this step


def test_zero_placeholder_is_not_an_excited_state():
    """Steps without TD-DFT carry a single zero stick: no excited states, no table."""
    c = _conf(1, [0.0], [0.0], [0.0])
    assert td.conformer_states(c, 3) is None
    assert td.analyse([c], 3) is None


def test_analyse_conformers_and_ecd_flag():
    confs = [_conf(1, [4.0, 6.85], [0.1, 0.1], [1.0, -2.0]), _conf(10, [4.0, 6.21], [0.1, 0.1])]
    res = td.analyse(confs, 3)
    assert set(res) == {"conformers", "has_ecd"}          # no coverage keys
    assert res["has_ecd"] is True
    assert res["conformers"][10]["E_max_eV"] == pytest.approx(6.21)


def test_analyse_none_without_sticks():
    c = Conformer(number=1, geom=np.zeros((1, 3)), atoms=("H",), raw=True)
    assert td.analyse([c], 3) is None
