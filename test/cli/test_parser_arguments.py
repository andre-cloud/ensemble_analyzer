import importlib.metadata

import pytest

from ensemble_analyzer._parser_arguments import parser_arguments


@pytest.mark.parametrize("flag", ["--version", "-v"])
def test_version_flag_prints_version_and_exits(monkeypatch, capsys, flag):
    monkeypatch.setattr("sys.argv", ["ensemble_analyzer", flag])

    with pytest.raises(SystemExit) as exc_info:
        parser_arguments()

    assert exc_info.value.code in (None, 0)
    assert importlib.metadata.version("ensemble-analyzer") in capsys.readouterr().out


def test_cite_flag_prints_bibtex_and_doi(monkeypatch, capsys):
    monkeypatch.setattr("sys.argv", ["ensemble_analyzer", "--cite"])

    with pytest.raises(SystemExit) as exc_info:
        parser_arguments()

    assert exc_info.value.code in (None, 0)
    output = capsys.readouterr().out
    assert "@article{" in output
    assert "10.1021/acs.jcim.6c00273" in output
