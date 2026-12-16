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


# --- ΔSCF spectra (Compound AutoDeltaSCF, inputs written by protocol/autodscf.build_input) ---

from ensemble_analyzer.protocol import autodscf as ad  # noqa: E402

H2CO_GS = -114.356152524528


def _text(name):
    return (DATA / f"{name}.out").read_text()


def test_autodscf_unpurified_with_gmh():
    states = ad.parse_states(_text("11_h2co_autodscf"))
    assert [s.mult for s in states] == [1, 1, 1]
    assert [s.occupation for s in states] == ["0,1", "0,1,1", "0,0,1"]
    assert states[1].energy_ev == pytest.approx(7.735747) and states[1].fosc == pytest.approx(0.225970827)
    assert states[1].dipole == pytest.approx((-0.0, -0.0, -1.09193))
    assert [s.gmh_ev for s in states] == pytest.approx([0.000001, 3.820738, 2.712461])


def test_autodscf_spin_purified():
    text = _text("12_h2co_autodscf_spinpur")
    states = ad.screen(ad.parse_states(text), ad.failed_steps(text), min_gap_ev=0.1, dup_tol_ev=0.001)
    assert [s.mult for s in states] == [3, 1, 3, 3, 1, 1]
    assert all(not s.kept for s in states if s.mult == 3)
    sticks = ad.sticks(states)
    np.testing.assert_allclose(sticks, [[3.661686, 0.0], [8.208906, 0.217957119], [9.48463, 0.554115799]])
    # spin purification ~doubles the intensity of the mixed-spin determinant (11: 0.106 for 0,0,1)
    assert {s.occupation: s.fosc for s in states if s.mult == 1}["0,0,1"] > 1.9 * 0.106429558


def test_autodscf_parser_uses_ground_state_step():
    p = _parser("12_h2co_autodscf_spinpur")
    assert p.version == "7" and p.correct_exiting
    assert p.parse_energy() == pytest.approx(H2CO_GS, abs=1e-9)       # not the last (triplet) step
    uv, ecd = p.parse_tddft()
    assert uv.shape == (3, 2) and ecd.size == 0                         # no rotatory strengths


def test_autodscf_rohf():
    states = ad.parse_states(_text("13_h2co_autodscf_rohf"))
    singlets = [s for s in states if s.mult == 1]
    assert [s.occupation for s in singlets] == ["1,1", "1,0,1", "1,2,1"]
    assert singlets[0].energy_ev == pytest.approx(3.187177)


def test_autodscf_energy_interval_and_cpcm():
    interval = ad.sticks(ad.screen(ad.parse_states(_text("14_h2co_autodscf_interval")), [],
                                   min_gap_ev=0.1, dup_tol_ev=0.001))
    nroots = ad.sticks(ad.screen(ad.parse_states(_text("12_h2co_autodscf_spinpur")), [],
                                 min_gap_ev=0.1, dup_tol_ev=0.001))
    np.testing.assert_allclose(interval, nroots)
    cpcm = ad.sticks(ad.screen(ad.parse_states(_text("15_h2co_autodscf_cpcm")), [],
                               min_gap_ev=0.1, dup_tol_ev=0.001))
    assert cpcm.shape == (3, 2) and cpcm[0, 0] == pytest.approx(3.700933)


def test_autodscf_translation_invariant():
    """Non-orthogonal ΔSCF states, dipoles about the centre of mass: fosc independent of the origin."""
    a = ad.sticks(ad.screen(ad.parse_states(_text("12_h2co_autodscf_spinpur")), [], min_gap_ev=0.1, dup_tol_ev=0.001))
    b = ad.sticks(ad.screen(ad.parse_states(_text("17_h2co_autodscf_shifted")), [], min_gap_ev=0.1, dup_tol_ev=0.001))
    np.testing.assert_allclose(a, b, atol=1e-5)


def test_autodscf_failed_and_duplicate_lines():
    text = _text("12_h2co_autodscf_spinpur")
    # synthetic: the triplet partner of "0,0,1" did not converge (ORCA's message inside its job)
    mark = next(m for m in ad._MARK.finditer(text) if m.group(2) == "0,0,1" and m.group(3) == "triplet")
    header_end = text.index("\n", text.index("COMPOUND JOB", mark.end())) + 1
    broken = text[:header_end] + "                   SCF NOT CONVERGED AFTER 200 CYCLES\n" + text[header_end:]
    assert ad.failed_steps(broken) == [("0,0,1", "triplet")]
    states = ad.screen(ad.parse_states(broken), ad.failed_steps(broken), min_gap_ev=0.1, dup_tol_ev=0.001)
    assert {s.occupation: s.kept for s in states if s.mult == 1} == {"0,1": True, "0,0,1": False, "0,1,1": True}
    dup = ad.screen(ad.parse_states(text), [], min_gap_ev=0.1, dup_tol_ev=5.0)
    assert [s.kept for s in dup if s.mult == 1] == [True, False, True]
    gap = ad.screen(ad.parse_states(text), [], min_gap_ev=4.0, dup_tol_ev=0.001)
    assert [s.kept for s in gap if s.mult == 1] == [False, True, True]


def test_autodscf_missing_table_raises():
    with pytest.raises(ValueError, match="no 'DeltaSCF ABSORPTION SPECTRUM'"):
        ad.parse_states(_text("07_h2co_deltascf"))


def test_deltascf_gmf_reaches_the_default_state():
    """ORCA 7 ladder: GMF and the bare (freeze-and-release) ΔSCF give the same state."""
    gmf, default = _parser("16_h2co_deltascf_gmf"), _parser("07_h2co_deltascf")
    assert gmf.parse_energy() == pytest.approx(default.parse_energy(), abs=1e-6)
    assert gmf.parse_s2() == pytest.approx(default.parse_s2(), abs=1e-4)
    assert "Freeze-and-release" in default.fl


@pytest.mark.parametrize("name", ["11_h2co_autodscf", "12_h2co_autodscf_spinpur", "13_h2co_autodscf_rohf",
                                  "14_h2co_autodscf_interval", "15_h2co_autodscf_cpcm",
                                  "17_h2co_autodscf_shifted"])
def test_autodscf_fixture_inputs_are_the_enan_ones(name):
    """The fixture inputs are exactly what build_input writes (header and %maxcore apart)."""
    inp = (DATA / f"{name}.inp").read_text().splitlines()
    body = "\n".join(inp[2:]) + "\n"
    kw = {
        "11_h2co_autodscf": dict(nroots=3, spin_purify=False, gmh=True),
        "12_h2co_autodscf_spinpur": dict(nroots=3, gmh=True),
        "13_h2co_autodscf_rohf": dict(nroots=3, rohf=True, gmh=True, simple="HF def2-SVP TightSCF"),
        "14_h2co_autodscf_interval": dict(nroots=None, energy_interval=10.0),
        "15_h2co_autodscf_cpcm": dict(nroots=3, simple="B3LYP def2-SVP TightSCF CPCM(water)"),
        "17_h2co_autodscf_shifted": dict(nroots=3, xyz="h2co_shift.xyz"),
    }[name]
    kw = {"simple": "B3LYP def2-SVP TightSCF", "xyz": "h2co.xyz", **kw}
    assert body == ad.build_input(blocks="", charge=0, **kw)


def test_autodscf_real_non_converged_steps():
    """IgnoreConv: ORCA 7 warns 'the SCF did not converge, but SCFConvIgnored is TRUE'."""
    text = _text("19_h2co_autodscf_notconv")
    failed = ad.failed_steps(text)
    assert set(failed) == {("0,0,1", "triplet"), ("0,1,1", "triplet")}
    states = ad.screen(ad.parse_states(text), failed, min_gap_ev=0.1, dup_tol_ev=0.001)
    kept = {s.occupation: s.kept for s in states if s.mult == 1}
    assert kept == {"0,1": True, "0,0,1": False, "0,1,1": False}
    assert ad.failed_steps(_text("12_h2co_autodscf_spinpur")) == []
