"""Command-line interface."""

from __future__ import annotations

from math import isfinite
from pathlib import Path
from typing import Literal

import typer
from rich.console import Console

from flexres.api.rcsb import validate_pdb_id
from flexres.exceptions import FlexresError
from flexres.models import AnalysisSettings
from flexres.pipeline import run_analysis

app = typer.Typer(help="Identify residues with experimentally observed side-chain conformational variation.")
console = Console()


def _finite_distance(value: float | None) -> float | None:
    if value is not None and not isfinite(value):
        raise typer.BadParameter("distance must be finite")
    return value


@app.callback()
def main() -> None:
    """Flexres command group."""


@app.command()
def analyse(
    ctx: typer.Context,
    pdb: str | None = typer.Option(None, "--pdb", help="Reference PDB ID."),
    input_path: Path | None = typer.Option(None, "--input", exists=True, dir_okay=False, readable=True,
        help="Local reference PDB or mmCIF coordinates."),
    uniprot: str | None = typer.Option(None, "--uniprot", help="UniProt accession for the reference chain."),
    ligand: str | None = typer.Option(None, "--ligand", help="Select the closest ligand with this residue name."),
    exclude_pdb: list[str] | None = typer.Option(None, "--exclude-pdb", help="Comparison PDB IDs to skip (repeatable or comma-separated)."),
    chain: str = typer.Option(..., "--chain", help="Reference protein chain ID."),
    output: Path = typer.Option(..., "--output", help="Output directory."),
    all_residues: bool = typer.Option(False, "--all-residues", help="Analyse all comparable residues."),
    ligand_name: str | None = typer.Option(None, "--ligand-name", help="Reference ligand residue name."),
    ligand_chain: str | None = typer.Option(None, "--ligand-chain", help="Reference ligand chain ID."),
    ligand_residue: int | None = typer.Option(None, "--ligand-residue", help="Reference ligand residue number."),
    ligand_insertion_code: str | None = typer.Option(None, "--ligand-insertion-code", help="Reference ligand insertion code."),
    pocket_radius: float = typer.Option(5.0, "--pocket-radius", min=0.0, callback=_finite_distance, help="Pocket heavy-atom radius in angstroms."),
    include_reference_entry: bool = typer.Option(True, "--include-reference-entry/--exclude-reference-entry"),
    cache_dir: Path | None = typer.Option(None, "--cache-dir", help="Cache directory."),
    force_redownload: bool = typer.Option(False, "--force-redownload", help="Ignore cached API responses and mmCIF files."),
    max_workers: int = typer.Option(4, "--max-workers", min=1),
    alignment_scope: Literal["global", "pocket"] | None = typer.Option(None, "--alignment-scope", case_sensitive=False,
        help="Pocket mode defaults to pocket alignment at 8.0 Å; --all-residues defaults to global."),
    alignment_radius: float | None = typer.Option(None, "--alignment-radius", callback=_finite_distance,
        help="Pocket alignment radius in angstroms (default 8.0 Å in pocket mode; unused with global alignment)."),
    alignment_backend: Literal["pymol", "kabsch", "biopython"] = typer.Option("pymol", "--alignment-backend", help="Structural alignment backend."),
    pymol_executable: str = typer.Option("pymol", "--pymol-executable", help="PyMOL executable path when using --alignment-backend pymol."),
    alignment_rmsd_cutoff: float = typer.Option(3.0, "--alignment-rmsd-cutoff", min=0.0, callback=_finite_distance, help="Skip comparison chains with global C-alpha alignment RMSD above this value."),
    backbone_mask_cutoff: float | None = typer.Option(None, "--backbone-mask-cutoff", min=0.0, callback=_finite_distance,
        help="Mask residue observations above this backbone RMSD (angstroms)."),
    backbone_relative_sidechain_rmsd: bool = typer.Option(False, "--backbone-relative-sidechain-rmsd",
        help="Also compute side-chain RMSD after fitting each residue's N, CA and C."),
    include_homologs: bool = typer.Option(False, "--include-homologs/--no-include-homologs",
        help="Include cross-species orthologs/homologs found via RCSB sequence search (mapped onto reference UniProt numbering)."),
    homolog_min_identity: float = typer.Option(0.85, "--homolog-min-identity", min=0.3, max=1.0,
        help="Minimum sequence identity (0.3–1.0) for RCSB MMseqs2 homolog search when --include-homologs is enabled."),
    mmseqs_threshold: int | None = typer.Option(None, "--mmseqs-threshold", min=0,
        help="Also search RCSB by sequence when at most this many additional experimental entries pass alignment."),
    output_format: str = typer.Option("csv,json", "--output-format", help="Comma-separated output formats: csv,json."),
    exclude_mutations: bool = typer.Option(True, "--exclude-mutations/--include-mutations", help="Require mapped residues to match the canonical UniProt sequence."),
    log_level: str = typer.Option("INFO", "--log-level"),
    resume: bool = typer.Option(False, "--resume", help="Reserved for resumable runs."),
) -> None:
    """Run residue variability analysis."""
    if not include_homologs and ctx.get_parameter_source("homolog_min_identity").name == "COMMANDLINE":
        raise typer.BadParameter("--homolog-min-identity requires --include-homologs")
    if not isfinite(homolog_min_identity):
        raise typer.BadParameter("--homolog-min-identity must be finite")
    alignment_scope = alignment_scope or ("global" if all_residues else "pocket")
    if alignment_scope == "pocket" and (all_residues or not (ligand or ligand_name)):
        raise typer.BadParameter("pocket alignment requires pocket mode: --ligand or --ligand-name/--ligand-chain/--ligand-residue")
    if alignment_radius is not None:
        if alignment_scope != "pocket":
            raise typer.BadParameter("--alignment-radius requires --alignment-scope pocket")
        if alignment_radius <= 0:
            raise typer.BadParameter("--alignment-radius must be greater than zero")
    ligand_complete = ligand_name is not None and ligand_chain is not None and ligand_residue is not None
    ligand_selected = any(value is not None for value in (ligand_name, ligand_chain, ligand_residue, ligand_insertion_code))
    if input_path and input_path.suffix.lower() not in {".pdb", ".cif", ".mmcif"}:
        raise typer.BadParameter("expected a .pdb, .cif or .mmcif file", param_hint="--input")
    if not pdb and not (input_path and uniprot):
        raise typer.BadParameter("supply --pdb or both --input and --uniprot")
    try:
        excluded = {validate_pdb_id(item.strip()) for group in exclude_pdb or [] for item in group.split(",")}
    except ValueError as exc:
        raise typer.BadParameter(str(exc), param_hint="--exclude-pdb") from exc
    if ligand and ligand_selected:
        raise typer.BadParameter("choose --ligand or the explicit ligand selectors")
    if (all_residues and (ligand_selected or ligand)) or (not all_residues and not (ligand or ligand_complete)):
        raise typer.BadParameter("choose exactly one of --all-residues or complete ligand options")
    formats = {item.strip().lower() for item in output_format.split(",") if item.strip()}
    if not formats:
        raise typer.BadParameter("choose at least one output format: csv or json", param_hint="--output-format")
    unknown = formats - {"csv", "json"}
    if unknown:
        raise typer.BadParameter(f"unsupported output format(s): {', '.join(sorted(unknown))}")
    settings = AnalysisSettings(
        pdb_id=pdb or "LOCAL",
        input_path=input_path,
        uniprot=uniprot,
        ligand=ligand,
        exclude_pdb=excluded,
        chain_id=chain,
        output_dir=output,
        all_residues=all_residues,
        ligand_name=ligand_name,
        ligand_chain=ligand_chain,
        ligand_residue=ligand_residue,
        ligand_insertion_code=ligand_insertion_code or "",
        pocket_radius=pocket_radius,
        include_reference_entry=include_reference_entry,
        cache_dir=cache_dir,
        force_redownload=force_redownload,
        max_workers=max_workers,
        alignment_backend=alignment_backend,
        alignment_scope=alignment_scope,
        alignment_radius=alignment_radius,
        pymol_executable=pymol_executable,
        backbone_mask_cutoff=backbone_mask_cutoff,
        backbone_relative_sidechain_rmsd=backbone_relative_sidechain_rmsd,
        mmseqs_threshold=mmseqs_threshold,
        include_homologs=include_homologs,
        homolog_min_identity=homolog_min_identity,
        alignment_rmsd_cutoff=alignment_rmsd_cutoff,
        output_formats=formats,
        exclude_mutations=exclude_mutations,
        resume=resume,
        log_level=log_level,
    )
    try:
        run_analysis(settings)
    except FlexresError as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(1) from exc
    except Exception as exc:  # noqa: BLE001
        console.print(f"[red]Unexpected error:[/red] {exc}")
        raise typer.Exit(1) from exc
    console.print(f"Wrote flexres outputs to {output}")


if __name__ == "__main__":
    app()
