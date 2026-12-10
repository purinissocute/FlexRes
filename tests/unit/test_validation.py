from __future__ import annotations

import pytest

from flexres.api.rcsb import validate_pdb_id


def test_validate_pdb_id_normalizes() -> None:
    assert validate_pdb_id("2q8f") == "2Q8F"


@pytest.mark.parametrize("bad", ["", "123", "12345", "AB-C"])
def test_validate_pdb_id_rejects_bad_values(bad: str) -> None:
    with pytest.raises(ValueError):
        validate_pdb_id(bad)


@pytest.mark.parametrize("selector,value", [
    ("--ligand-name", "ATP"), ("--ligand-chain", "A"), ("--ligand-residue", "0"),
    ("--ligand-insertion-code", "B"), ("--output-format", " , , "),
])
def test_invalid_analysis_options_fail_before_retrieval(monkeypatch, tmp_path, selector, value):
    from typer.testing import CliRunner
    from flexres import cli

    monkeypatch.setattr(cli, "run_analysis", lambda *_: pytest.fail("invalid options started an analysis"))
    result = CliRunner().invoke(cli.app, ["analyse", "--pdb", "1ABC", "--chain", "A", "--output", str(tmp_path),
                                          "--all-residues", selector, value])
    assert result.exit_code == 2
