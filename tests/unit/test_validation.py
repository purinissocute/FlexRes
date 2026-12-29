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


@pytest.mark.parametrize("field", ["pocket_radius", "alignment_rmsd_cutoff", "backbone_mask_cutoff"])
@pytest.mark.parametrize("value", ["-1", "nan", "inf", "-inf", "0"])
def test_finite_nonnegative_distances(monkeypatch, tmp_path, field, value):
    from typer.testing import CliRunner
    from pydantic import ValidationError
    from flexres import cli
    from flexres.models import AnalysisSettings

    kwargs = dict(pdb_id="1ABC", chain_id="A", output_dir=tmp_path, all_residues=True)
    calls = []
    monkeypatch.setattr(cli, "run_analysis", calls.append)
    result = CliRunner().invoke(cli.app, ["analyse", "--pdb", "1ABC", "--chain", "A",
        "--output", str(tmp_path), "--all-residues", "--" + field.replace("_", "-"), value])
    if value == "0":
        assert result.exit_code == 0 and getattr(calls[0], field) == 0
        assert getattr(AnalysisSettings(**kwargs, **{field: 0}), field) == 0
    else:
        assert result.exit_code == 2 and not calls
        with pytest.raises(ValidationError):
            AnalysisSettings(**kwargs, **{field: float(value)})


@pytest.mark.parametrize("options,error", [
    (["--alignment-scope", "PoCkEt", "--all-residues"], "pocket alignment requires"),
    (["--alignment-scope", "global", "--alignment-radius", "8", "--ligand", "ATP"], "requires --alignment-scope pocket"),
    (["--alignment-scope", "pocket", "--alignment-radius", "0", "--ligand", "ATP"], "greater than zero"),
    (["--alignment-scope", "pocket", "--alignment-radius", "nan", "--ligand", "ATP"], "finite"),
    (["--alignment-scope", "PoCkEt", "--ligand", "ATP"], None),
])
def test_alignment_scope_validation(tmp_path, monkeypatch, options, error):
    from typer.testing import CliRunner
    from flexres import cli

    calls = []
    monkeypatch.setattr(cli, "run_analysis", calls.append)
    result = CliRunner().invoke(cli.app, ["analyse", "--pdb", "1ABC", "--chain", "A",
                                          "--output", str(tmp_path), *options])
    if error:
        assert result.exit_code == 2 and error in result.output, result.output
    else:
        assert result.exit_code == 0 and calls[0].alignment_scope == "pocket"


@pytest.mark.parametrize("args,expected", [
    (["--ligand", "ATP"], ("pocket", 8.0)),
    (["--all-residues"], ("global", None)),
    (["--ligand", "ATP", "--alignment-scope", "global"], ("global", None)),
    (["--ligand", "ATP", "--alignment-radius", "9"], ("pocket", 9.0)),
    (["--all-residues", "--alignment-radius", "9"], None),
    (["--ligand", "ATP", "--homolog-min-identity", "0.85"], None),
    (["--ligand", "ATP", "--include-homologs", "--homolog-min-identity", "nan"], None),
    (["--ligand", "ATP", "--include-homologs", "--homolog-min-identity", "0.29"], None),
    (["--ligand", "ATP", "--include-homologs", "--homolog-min-identity", "1.01"], None),
])
def test_mode_defaults_and_homolog_options(monkeypatch, tmp_path, args, expected):
    from typer.testing import CliRunner
    from flexres import cli

    calls = []
    monkeypatch.setattr(cli, "run_analysis", calls.append)
    run = CliRunner().invoke(cli.app, ["analyse", "--pdb", "1ABC", "--chain", "A", "--output", str(tmp_path), *args])
    if expected is None:
        assert run.exit_code == 2 and not calls
    else:
        assert run.exit_code == 0, run.output
        assert (calls[0].alignment_scope, calls[0].alignment_radius) == expected
