"""ORCA 7.0.0 is used exactly like ORCA 6.*: same input choices, same parser layout."""

from unittest.mock import MagicMock

import pytest

from enan_calculators._orca import orca_major_version, orca_pal_block
from ensemble_analyzer.calculators.orca import OrcaCalc
from ensemble_analyzer.parsers.orca import OrcaParser
from ensemble_analyzer.protocol import deltascf as ds


@pytest.mark.parametrize("cpu", [1, 4, 8, 12])
def test_pal_block_same_for_orca6_and_orca7(cpu):
    assert orca_pal_block(cpu, "", 7) == orca_pal_block(cpu, "", 6)


def test_major_version_from_env(monkeypatch):
    monkeypatch.setenv("ORCAVERSION", "7.0.0")
    assert orca_major_version() == 7


def test_deltascf_ladder_orca7_is_the_orca61_one(monkeypatch):
    monkeypatch.setenv("ORCAVERSION", "6.1.1")
    orca61 = ds.ladder("orca", {})
    monkeypatch.setenv("ORCAVERSION", "7.0.0")
    assert ds.ladder("orca", {}) == orca61
    assert ds.ladder("orca", {}) != ds.ORCA60_LADDER


def test_deltascf_accepts_orca7(monkeypatch):
    monkeypatch.setenv("ORCAVERSION", "7.0.0")
    settings = ds.normalize_settings({"excitation": "HOMO->LUMO"}, 1, "orca")
    assert settings["excitation"] == "HOMO->LUMO"


def test_vcd_enabled_for_orca7(monkeypatch):
    monkeypatch.setattr(OrcaCalc, "VERSION", 7)
    calc = OrcaCalc.__new__(OrcaCalc)
    target = MagicMock()
    target.parameters = {"orcablocks": ""}
    calc._maybe_add_vcd(target)
    assert "vcd true" in target.parameters["orcablocks"]


def test_parser_uses_orca6_layout_for_orca7(tmp_path):
    out = tmp_path / "orca.out"
    out.write_text(
        "Program Version 7.0.0 -  RELEASE  -\n"
        "FINAL SINGLE POINT ENERGY      -1.000000000\n"
        "****ORCA TERMINATED NORMALLY****\n"
    )
    parser = OrcaParser(str(out), MagicMock())
    assert parser.regex is OrcaParser.REGEX["6"]
