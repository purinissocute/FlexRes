"""Command-line interface."""

from __future__ import annotations

from math import isfinite
from pathlib import Path
from typing import Literal

import typer
from rich.console import Console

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
    pdb: str = typer.Option(..., "--pdb", help="Reference PDB ID."),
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
    alignment_backend: Literal["pymol", "kabsch", "biopython"] = typer.Option("pymol", "--alignment-backend", help="Structural alignment backend."),
    pymol_executable: str = typer.Option("pymol", "--pymol-executable", help="PyMOL executable path when using --alignment-backend pymol."),
    alignment_rmsd_cutoff: float = typer.Option(3.0, "--alignment-rmsd-cutoff", min=0.0, callback=_finite_distance, help="Skip comparison chains with global C-alpha alignment RMSD above this value."),
    backbone_mask_cutoff: float | None = typer.Option(None, "--backbone-mask-cutoff", min=0.0, callback=_finite_distance,
        help="Mask residue observations above this backbone RMSD (angstroms)."),
    backbone_relative_sidechain_rmsd: bool = typer.Option(False, "--backbone-relative-sidechain-rmsd",
        help="Also compute side-chain RMSD after fitting each residue's N, CA and C."),
    alphafold_fallback: bool = typer.Option(False, "--alphafold-fallback"),
    alphafold_threshold: int = typer.Option(2, "--alphafold-threshold", min=0),
    combined_ranking: bool = typer.Option(False, "--combined-ranking"),
    output_format: str = typer.Option("csv,json", "--output-format", help="Comma-separated output formats: csv,json."),
    exclude_mutations: bool = typer.Option(True, "--exclude-mutations/--include-mutations", help="Require mapped residues to match the canonical UniProt sequence."),
    log_level: str = typer.Option("INFO", "--log-level"),
    resume: bool = typer.Option(False, "--resume", help="Reserved for resumable runs."),
) -> None:
    """Run residue variability analysis."""
    ligand_complete = ligand_name is not None and ligand_chain is not None and ligand_residue is not None
    ligand_selected = any(value is not None for value in (ligand_name, ligand_chain, ligand_residue, ligand_insertion_code))
    if (all_residues and ligand_selected) or (not all_residues and not ligand_complete):
        raise typer.BadParameter("choose exactly one of --all-residues or complete ligand options")
    formats = {item.strip().lower() for item in output_format.split(",") if item.strip()}
    if not formats:
        raise typer.BadParameter("choose at least one output format: csv or json", param_hint="--output-format")
    unknown = formats - {"csv", "json"}
    if unknown:
        raise typer.BadParameter(f"unsupported output format(s): {', '.join(sorted(unknown))}")
    settings = AnalysisSettings(
        pdb_id=pdb,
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
        pymol_executable=pymol_executable,
        backbone_mask_cutoff=backbone_mask_cutoff,
        backbone_relative_sidechain_rmsd=backbone_relative_sidechain_rmsd,
        alphafold_fallback=alphafold_fallback,
        alphafold_threshold=alphafold_threshold,
        combined_ranking=combined_ranking,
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
