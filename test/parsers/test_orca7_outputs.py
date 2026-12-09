"""Real ORCA 7.0.0 outputs (inputs in data/orca7/enan): the ORCA 6 layout still parses."""
from pathlib import Path
from unittest.mock import MagicMock

import numpy as np
import pytest

from ensemble_analyzer.parsers.orca import OrcaParser
from ensemble_analyzer._nmr.parsing import parse_nmr_output
from ensemble_analyzer.protocol.nmr import normalize_settings

DATA = Path(__file__).parent / "data" / "orca7" / "enan"
FLUOROETHANE = ["C", "C", "F", "H", "H", "H", "H", "H"]


def _parser(name):
    return OrcaParser(str(DATA / f"{name}.out"), MagicMock())


def test_opt_freq_vcd():
    p = _parser("01_methyloxirane_opt_freq_vcd")
    assert p.version == "7" and p.correct_exiting and p.opt_done()
    assert p.parse_energy() == pytest.approx(-192.861115739311, abs=1e-9)
    assert p.parse_geom().shape == (10, 3)
    freq, ir, vcd = p.parse_freq()
    assert len(freq) == 24 and freq[0] == pytest.approx(212.72)
    assert ir.shape == (24, 2) and vcd.shape == (24, 2)
    np.testing.assert_allclose(vcd[1], [366.4, -13.31])
    assert p.parse_normal_modes(10).shape == (24, 10, 3)


def test_tddft_iroot0():
    p = _parser("02_methyloxirane_td_iroot0")
    assert p.parse_energy() == pytest.approx(-192.867168017895, abs=1e-9)
    uv, ecd = p.parse_tddft()
    assert uv.shape == ecd.shape == (10, 2)
    np.testing.assert_allclose(uv[0], [8.372896, 0.002565433])
    assert ecd[1, 1] == pytest.approx(-36.21516)


def test_tddft_followed_root_is_removed():
    p = _parser("03_methyloxirane_td_iroot1")
    assert p.parse_energy(excited_state=True) == pytest.approx(-192.559469740093, abs=1e-9)
    assert p.parse_energy() == pytest.approx(-192.867168018093, abs=1e-9)


def test_tddft_soc_tables():
    uv, ecd = _parser("04_h2cs_td_soc").parse_tddft()
    assert uv.shape == ecd.shape == (24, 2)  # 6 singlets + 6 triplets x 3 sublevels


def test_nmr():
    text = (DATA / "05_fluoroethane_nmr.out").read_text()
    nuclei = ["1H", "13C", "19F"]
    settings = normalize_settings({"shielding": True, "coupling": True, "nuclei": nuclei, "atoms": None,
                                   "references": [{"name": "x", "smiles": "C", "nuclei": nuclei}]}, 1, "orca")
    r = parse_nmr_output("orca", text, settings, FLUOROETHANE)
    assert r.shielding[0] == pytest.approx(162.074) and r.shielding[2] == pytest.approx(396.504)
    assert len(r.coupling) == 28
    assert r.j(1, 2) == pytest.approx(-171.633, abs=1e-3)


def test_optts_imaginary_mode():
    p = _parser("06_hcn_hnc_optts_freq")
    assert p.opt_done()
    freq, ir, _ = p.parse_freq()
    assert len(freq) == 3 and freq[0] == pytest.approx(-1116.65)
    assert ir.shape == (2, 2)  # ORCA leaves imaginary modes out of the IR table


def test_deltascf():
    p = _parser("07_h2co_deltascf")
    assert p.parse_s2() == pytest.approx(1.009527)
    assert p.parse_n_electrons() == (8, 8)
    assert p.deltascf_status() is None


def test_unrestricted_excited_states():
    states = _parser("08_h2co_uks_tddft").parse_excited_states()
    assert len(states) == 6
    assert states[0].root == 1 and states[0].energy_ev == pytest.approx(3.300)
    assert len(states[0].transitions) == 2


def test_scf_not_converged():
    p = _parser("10_scf_not_converged")
    assert not p.correct_exiting
    assert p.deltascf_status() == "SCF not converged"
