"""End-to-end analysis pipeline."""

from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from flexres.analysis.alignment import align_chain_biopython, align_chain_kabsch, align_chain_pymol, mapped_fit_residues
from flexres.analysis.comparisons import compare_residues
from flexres.analysis.pocket import detect_pocket_residues
from flexres.analysis.regions import backbone_regions, REGION_COLUMNS
from flexres.analysis.summaries import summarize_residue_comparisons
from flexres.api.predictions import AlphaFoldDB, Prediction, PredictionProvider
from flexres.api.rcsb import RCSBClient, validate_pdb_id
from flexres.api.sifts import SIFTSClient
from flexres.api.uniprot import UniProtClient
from flexres.cache.manager import CacheManager
from flexres.exceptions import AlignmentError, FlexresError, UnderdeterminedAlignmentError
from flexres.mapping.reference import reference_uniprot, validate_reference_chain
from flexres.mapping.sequence import canonical_mismatch_positions, complete_position_map, mapped_letters
from flexres.models import AnalysisSettings, ComparisonTarget, SkippedComparison, SkippedResidue
from flexres.output.csv_writer import write_csv
from flexres.output.json_writer import write_json
from flexres.output.manifest import build_manifest
from flexres.output.schemas import (
    RESIDUE_COMPARISON_COLUMNS,
    SKIPPED_COMPARISON_COLUMNS,
    SKIPPED_RESIDUE_COLUMNS,
    flatten_comparison,
    flatten_skipped_comparison,
    flatten_skipped_residue,
)
from flexres.structures.parser import af2_chain_plddt, author_position_map, find_ligand_heavy_atoms, parse_chain_observation, polymer_sequences, read_structure

LOGGER = logging.getLogger("flexres")


def run_analysis(settings: AnalysisSettings) -> dict:
    settings.pdb_id = validate_pdb_id(settings.pdb_id)
    settings.output_dir.mkdir(parents=True, exist_ok=True)
    _configure_logging(settings.output_dir / "flexres.log", settings.log_level)
    cache = CacheManager(settings.cache_dir)
    if settings.cache_dir is None:
        settings.cache_dir = cache.root
    rcsb = RCSBClient(cache)
    sifts = SIFTSClient(cache)
    uniprot = UniProtClient(cache)

    LOGGER.info("Downloading reference %s", settings.pdb_id)
    ref_path = rcsb.download_mmcif(settings.pdb_id, force=settings.force_redownload)
    validate_reference_chain(ref_path, settings.pdb_id, settings.chain_id)
    ref_sequence = polymer_sequences(ref_path).get(settings.chain_id)
    uniprot_id = reference_uniprot(sifts, settings.pdb_id, settings.chain_id, force=settings.force_redownload)
    canonical_sequence = uniprot.canonical_sequence(uniprot_id, force=settings.force_redownload)
    ref_positions = complete_position_map(ref_sequence or "", canonical_sequence,
        sifts.polymer_position_map(settings.pdb_id, settings.chain_id, uniprot_id, force=settings.force_redownload))
    ref_map = author_position_map(read_structure(ref_path)[0][settings.chain_id], ref_positions, uniprot_id)
    reference = parse_chain_observation(ref_path, settings.pdb_id, settings.chain_id, uniprot_id, ref_map)
    ref_letters = mapped_letters(ref_sequence, ref_positions, reference)
    reference_mismatches: list[tuple[int, str]] = []
    if settings.exclude_mutations:
        reference_mismatches = canonical_mismatch_positions(reference, canonical_sequence, limit=len(canonical_sequence))
        if reference_mismatches:
            LOGGER.warning(
                "Reference chain differs from canonical UniProt sequence at mapped residue(s): %s",
                ", ".join(label for _, label in reference_mismatches),
            )

    if not reference.residues:
        raise FlexresError("reference has no reliably mapped protein coordinates")

    if settings.all_residues:
        pocket_distances: dict[int, float] = {}
        residue_numbers = set(reference.residues)
    else:
        if not (settings.ligand_name and settings.ligand_chain and settings.ligand_residue is not None):
            raise FlexresError("pocket mode requires --ligand-name, --ligand-chain and --ligand-residue")
        ligand_atoms = find_ligand_heavy_atoms(
            ref_path,
            settings.ligand_chain,
            settings.ligand_name,
            settings.ligand_residue,
            settings.ligand_insertion_code,
        )
        pocket_distances = detect_pocket_residues(reference, ligand_atoms, settings.pocket_radius)
        residue_numbers = set(pocket_distances)
    reference_mismatch_residues = {resno for resno, _ in reference_mismatches}
    if reference_mismatch_residues:
        residue_numbers -= reference_mismatch_residues

    targets = rcsb.search_uniprot(uniprot_id, force=settings.force_redownload)
    if settings.include_reference_entry:
        targets.append(ComparisonTarget(pdb_id=settings.pdb_id, chain_id=settings.chain_id))
    excluded_entry = None if settings.include_reference_entry else settings.pdb_id
    targets = _dedupe_targets(targets, excluded_entry)

    comparisons = []
    skipped_comparisons: list[SkippedComparison] = []
    skipped_residues = [
        SkippedResidue(
            reference_pdb_id=settings.pdb_id,
            reference_chain=settings.chain_id,
            reference_residue_number=reference.residues[resno].key.residue_number if resno in reference.residues else None,
            uniprot_residue_number=resno,
            reason="reference_sequence_mismatch_mutation",
            missing_reference_atoms=label,
        )
        for resno, label in reference_mismatches
    ]
    alignments = []

    sequence_reports = []
    eligible_entries = set()

    def collect_experimental(batch: list[ComparisonTarget]) -> None:
        with ThreadPoolExecutor(max_workers=max(1, settings.max_workers)) as executor:
            futures = {
                executor.submit(_analyse_target, settings, cache.root, target, reference, uniprot_id, canonical_sequence, residue_numbers, pocket_distances, ref_sequence, ref_letters): target
                for target in batch
            }
            for future in as_completed(futures):
                target = futures[future]
                try:
                    result = future.result()
                except Exception as exc:  # noqa: BLE001
                    skipped_comparisons.append(
                        SkippedComparison(
                            pdb_id=target.pdb_id,
                            chain=target.chain_id,
                            stage="comparison",
                            reason="unsupported_structure",
                            details=str(exc),
                        )
                    )
                    continue
                sequence_reports.extend(result.get("sequence_reports", []))
                if result.get("eligible") and target.pdb_id != settings.pdb_id:
                    eligible_entries.add(target.pdb_id)
                comparisons.extend(result["comparisons"])
                skipped_residues.extend(result["skipped_residues"])
                skipped_comparisons.extend(result["skipped_comparisons"])
                alignments.extend(result["alignments"])

    collect_experimental(targets)
    if (settings.alphafold_fallback and len(eligible_entries) <= settings.alphafold_threshold
            and ref_sequence and len(ref_sequence) >= 25):
        # Search hits are hints only. Apply the same mmCIF and SIFTS checks.
        known = {(target.pdb_id, target.chain_id) for target in targets}
        try:
            hits = rcsb.search_sequence(ref_sequence, force=settings.force_redownload)
        except Exception as exc:
            skipped_comparisons.append(SkippedComparison(
                pdb_id=settings.pdb_id, stage="mmseqs2", reason="search_failed", details=str(exc)))
        else:
            additional = [hit for hit in _dedupe_targets(hits, excluded_entry) if (hit.pdb_id, hit.chain_id) not in known]
            collect_experimental(additional)
            targets.extend(additional)

    fallback_active = settings.alphafold_fallback and len(eligible_entries) <= settings.alphafold_threshold
    if fallback_active:
        provider: PredictionProvider = AlphaFoldDB(cache)
        try:
            predictions = provider.discover(uniprot_id, settings.force_redownload)
            if not predictions:
                skipped_comparisons.append(SkippedComparison(pdb_id=uniprot_id, stage="prediction", reason="no_prediction"))
        except Exception as exc:
            predictions = []
            skipped_comparisons.append(SkippedComparison(pdb_id=uniprot_id, stage="prediction", reason="retrieval_failed", details=str(exc)))
        for prediction in predictions:
            if not prediction.covers_protein(canonical_sequence):
                skipped_comparisons.append(SkippedComparison(pdb_id=prediction.identifier, stage="sequence", reason="prediction_range_or_sequence_mismatch", details=f"{prediction.start}-{prediction.end}"))
                continue
            try:
                path = provider.retrieve(prediction, settings.force_redownload)
                sequences = polymer_sequences(path)
                if not sequences:
                    raise ValueError("missing protein sequence metadata")
                for chain in sequences:
                    target = ComparisonTarget(pdb_id=prediction.identifier, chain_id=chain)
                    result = _analyse_target(settings, cache.root, target, reference, uniprot_id,
                                             canonical_sequence, residue_numbers, pocket_distances,
                                             ref_sequence, ref_letters, path, prediction)
                    sequence_reports.extend(result.get("sequence_reports", []))
                    comparisons.extend(result["comparisons"])
                    alignments.extend(result["alignments"])
                    skipped_comparisons.extend(result["skipped_comparisons"])
                    skipped_residues.extend(result["skipped_residues"])
            except Exception as exc:
                skipped_comparisons.append(SkippedComparison(pdb_id=prediction.identifier, stage="prediction", reason="retrieval_failed", details=str(exc)))

    ranked_rows = sorted(
        comparisons,
        key=lambda row: (row["side_chain_rmsd_angstrom"] is None, -(row["side_chain_rmsd_angstrom"] or 0), row["comparison_pdb_id"], row["comparison_model"], row["comparison_chain"], row["uniprot_residue_number"]),
    )
    comparison_rows = [row for row in ranked_rows if row["structure_source"] == "experimental"]
    predicted_rows = [row for row in ranked_rows if row["structure_source"] != "experimental"]
    rankable = [row for row in comparison_rows if row["side_chain_rmsd_angstrom"] is not None]
    summary_rows = summarize_residue_comparisons(rankable)
    masked_outputs = {}
    if settings.backbone_mask_cutoff is not None:
        masked_outputs["residue_summary_masked"] = summarize_residue_comparisons(
            [row for row in rankable if not row["backbone_masked"]])
        masked_outputs["backbone_rearranged_regions"] = backbone_regions(ranked_rows)

    skipped_comparison_rows = sorted([flatten_skipped_comparison(row) for row in skipped_comparisons], key=lambda r: (r["pdb_id"], r.get("model") or 0, r.get("chain") or "", r["reason"]))
    skipped_residue_rows = sorted([flatten_skipped_residue(row) for row in skipped_residues], key=lambda r: (r.get("comparison_pdb_id") or "", r.get("comparison_model") or 0, r.get("comparison_chain") or "", r.get("uniprot_residue_number") or -1, r["reason"]))

    sequence_reports.sort(key=lambda r: (r["pdb_id"], r["chain"], r["model"]))
    if "csv" in settings.output_formats:
        write_csv(settings.output_dir / "sequence_reports.csv", sequence_reports, [
            "pdb_id", "chain", "model", "structure_source", "sequence_identity", "reference_sequence_coverage",
            "comparison_sequence_coverage", "mutated_positions",
        ])
        if settings.alphafold_fallback:
            write_csv(settings.output_dir / "predicted_residue_comparisons.csv", predicted_rows, RESIDUE_COMPARISON_COLUMNS)
        if settings.combined_ranking:
            write_csv(settings.output_dir / "combined_residue_comparisons.csv", ranked_rows, RESIDUE_COMPARISON_COLUMNS)
        write_csv(settings.output_dir / "residue_comparisons.csv", comparison_rows, RESIDUE_COMPARISON_COLUMNS)
        write_csv(settings.output_dir / "residue_summary.csv", summary_rows)
        if masked_outputs:
            summary_columns = list(summary_rows[0]) if summary_rows else [
                "uniprot_id", "uniprot_residue_number", "reference_residue_name", "reference_residue_number",
                "comparison_count", "mean_side_chain_rmsd_angstrom", "sd_side_chain_rmsd_angstrom",
                "max_side_chain_rmsd_angstrom", "p90_side_chain_rmsd_angstrom"]
            write_csv(settings.output_dir / "residue_summary_masked.csv",
                      masked_outputs["residue_summary_masked"], summary_columns)
            write_csv(settings.output_dir / "backbone_rearranged_regions.csv",
                      masked_outputs["backbone_rearranged_regions"], REGION_COLUMNS)
        write_csv(settings.output_dir / "skipped_comparisons.csv", skipped_comparison_rows, SKIPPED_COMPARISON_COLUMNS)
        write_csv(settings.output_dir / "skipped_residues.csv", skipped_residue_rows, SKIPPED_RESIDUE_COLUMNS)

    counts = {
        "eligible_additional_experimental_entries": len(eligible_entries),
        "predicted_residue_comparisons": len(predicted_rows),
        "number_of_pdb_entries_found": len({t.pdb_id for t in targets}),
        "number_of_chains_found": len(targets),
        "number_of_models_analysed": len({(r["comparison_pdb_id"], r["comparison_model"], r["comparison_chain"]) for r in ranked_rows}),
        "number_of_comparisons_completed": len({(r["comparison_pdb_id"], r["comparison_model"], r["comparison_chain"]) for r in ranked_rows}),
        "number_of_comparisons_skipped": len(skipped_comparison_rows),
    }
    manifest = build_manifest(settings, uniprot_id, counts)
    analysis_json = {
        "reference": {"pdb_id": settings.pdb_id, "chain": settings.chain_id, "model": 1},
        "uniprot_mapping": {"uniprot_id": uniprot_id},
        "pocket": {"enabled": not settings.all_residues, "radius_angstrom": settings.pocket_radius, "residues": sorted(pocket_distances)},
        "settings": settings.model_dump(mode="json"),
        "retrieval_summary": {"targets": [t.model_dump() for t in targets]},
        "comparison_summary": counts,
        "sequence_reports": sequence_reports,
        "alignments": alignments,
        "residue_comparisons": comparison_rows,
        "residue_summary": summary_rows,
        **masked_outputs,
        "skipped_comparisons": skipped_comparison_rows,
        "skipped_residues": skipped_residue_rows,
    }
    if settings.alphafold_fallback:
        analysis_json.update(predicted_residue_comparisons=predicted_rows, fallback_activated=fallback_active)
    if settings.combined_ranking:
        analysis_json["combined_residue_comparisons"] = ranked_rows
    if "json" in settings.output_formats:
        write_json(settings.output_dir / "analysis.json", analysis_json)
        write_json(settings.output_dir / "manifest.json", manifest)
    return analysis_json


def _analyse_target(
    settings: AnalysisSettings,
    cache_root: Path,
    target: ComparisonTarget,
    reference,
    uniprot_id: str,
    canonical_sequence: str,
    residue_numbers: set[int],
    pocket_distances: dict[int, float],
    ref_sequence: str | None,
    ref_letters: dict[int, str],
    path: Path | None = None,
    prediction: Prediction | None = None,
) -> dict:
    cache = CacheManager(cache_root)
    rcsb = RCSBClient(cache)
    sifts = SIFTSClient(cache)
    skipped_comparisons: list[SkippedComparison] = []
    skipped_residues = []
    comparisons = []
    alignments = []
    try:
        path = path or rcsb.download_mmcif(target.pdb_id, force=settings.force_redownload)
        sequence = polymer_sequences(path).get(target.chain_id)
        structure = read_structure(path)
        if prediction:
            if sequence != canonical_sequence:
                raise ValueError("prediction sequence disagrees with its declared UniProt range")
            positions = {i: i for i in range(1, len(sequence) + 1)}
        else:
            accessions = sifts.chain_uniprot_accessions(target.pdb_id, target.chain_id, force=settings.force_redownload)
            accessions = accessions | set(target.uniprot_accessions)
            if accessions != {uniprot_id}:
                skip = SkippedComparison(pdb_id=target.pdb_id, chain=target.chain_id, stage="mapping",
                                         reason="uniprot_accession_mismatch", details=", ".join(sorted(accessions)))
                return {"comparisons": [], "skipped_residues": [], "skipped_comparisons": [skip], "alignments": []}
            anchors = sifts.polymer_position_map(target.pdb_id, target.chain_id, uniprot_id, force=settings.force_redownload)
            positions = complete_position_map(sequence or "", canonical_sequence, anchors)
    except Exception as exc:  # noqa: BLE001
        return {"comparisons": [], "skipped_residues": [], "skipped_comparisons": [SkippedComparison(pdb_id=target.pdb_id, chain=target.chain_id, stage="download_parse", reason="parse_failed", details=str(exc))], "alignments": []}
    reports = []
    eligible = False
    for model_id in range(1, (len(structure) if prediction else 1) + 1):
        if target.pdb_id.upper() == settings.pdb_id.upper() and target.chain_id == settings.chain_id and model_id == 1:
            continue
        try:
            chain = structure[model_id - 1].find_chain(target.chain_id)
            if not chain:
                continue
            mapping = author_position_map(chain, positions, uniprot_id)
            confidence = {}
            if prediction:
                model = structure[model_id - 1]
                model_number = model.num if hasattr(model, "num") else int(model.name)
                plddt = af2_chain_plddt(path, target.chain_id, model_number) if prediction.source == "alphafold2" else {}
                confidence = {key: plddt.get(position) for key, (_, position) in mapping.items()}
            comp = parse_chain_observation(path, target.pdb_id, target.chain_id, uniprot_id, mapping, model_id=model_id)
            letters = mapped_letters(sequence, positions, comp)
            shared = ref_letters.keys() & letters.keys()
            differences = {i: f"{ref_letters[i]}{i}{letters[i]}" for i in sorted(shared)
                           if ref_letters[i] != letters[i]}
            report = {
                "pdb_id": target.pdb_id, "chain": target.chain_id,
                "sequence_identity": (len(shared) - len(differences)) / len(shared) if shared else None,
                "reference_sequence_coverage": len(shared) / len(ref_sequence) if ref_sequence else None,
                "comparison_sequence_coverage": len(shared) / len(sequence) if sequence else None,
                "mutated_positions": list(differences.values()),
                "structure_source": prediction.source if prediction else "experimental",
            }
            report["model"] = model_id
            reports.append(report)
            if not shared or not comp.residues:
                raise ValueError("no reliably mapped protein residues in common")
            mutated_residues = differences.copy()
            if settings.exclude_mutations:
                mutated_residues.update(canonical_mismatch_positions(comp, canonical_sequence, limit=len(canonical_sequence)))
            metadata = {
                "model_id": model_id,
                "polymer_entity_id": target.entity_id,
                "author_chain_id": target.author_chain_id,
                "sequence_identity": report["sequence_identity"],
                "reference_sequence_coverage": report["reference_sequence_coverage"],
                "comparison_sequence_coverage": report["comparison_sequence_coverage"],
                "experimental_method": target.experimental_method,
                "resolution_angstrom": target.resolution_angstrom,
                "release_date": target.release_date,
            }
            comp = comp.model_copy(update=metadata)
            if settings.alignment_backend == "pymol":
                aligned, alignment = align_chain_pymol(
                    ref_path_for_worker(settings, cache_root),
                    path,
                    settings.chain_id,
                    target.chain_id,
                    lambda aligned_path: parse_chain_observation(aligned_path, target.pdb_id, target.chain_id, uniprot_id, mapping, model_id=1),
                    settings.pymol_executable, comparison_model=model_id,
                    fit_residues=mapped_fit_residues(reference, comp),
                )
                aligned = aligned.model_copy(update=metadata)
            elif settings.alignment_backend == "biopython":
                aligned, alignment = align_chain_biopython(reference, comp)
            else:
                aligned, alignment = align_chain_kabsch(reference, comp)
            if alignment.global_ca_rmsd_angstrom > settings.alignment_rmsd_cutoff:
                skipped_comparisons.append(
                    SkippedComparison(
                        pdb_id=target.pdb_id,
                        model=model_id,
                        chain=target.chain_id,
                        stage="alignment",
                        reason="poor_global_alignment",
                        details=(
                            f"global C-alpha RMSD {alignment.global_ca_rmsd_angstrom:.4f} A "
                            f"exceeds cutoff {settings.alignment_rmsd_cutoff:.4f} A; "
                            f"fit used {alignment.aligned_ca_count}/{alignment.paired_ca_count} paired C-alpha atoms"
                        ),
                    )
                )
                continue
            eligible = True
            rows, skips = compare_residues(reference, aligned, alignment, residue_numbers, pocket_distances,
                                           mutated_residues, mask_cutoff=settings.backbone_mask_cutoff,
                                           local_rmsd=settings.backbone_relative_sidechain_rmsd)
            provenance = {
                "structure_source": prediction.source if prediction else "experimental",
                "sequence_identical": sequence == ref_sequence if sequence and ref_sequence else None,
                "sequence_length": len(sequence) if sequence else None,
                "prediction_provider": prediction.provider if prediction else None,
                "prediction_model_identifier": prediction.identifier if prediction else None,
            }
            for row in rows:
                flat = flatten_comparison(row)
                flat.update(provenance, comparison_model=model_id, prediction_confidence=confidence.get(
                    (row.comparison.residue_number, row.comparison.insertion_code)))
                comparisons.append(flat)
            skipped_residues.extend(skips)
            alignments.append({"pdb_id": target.pdb_id, "chain": target.chain_id, "model": model_id, **alignment.model_dump(), **provenance})
        except AlignmentError as exc:
            reason = "underdetermined_alignment" if isinstance(exc, UnderdeterminedAlignmentError) else "alignment_failed"
            skipped_comparisons.append(SkippedComparison(pdb_id=target.pdb_id, model=model_id, chain=target.chain_id, stage="alignment", reason=reason, details=str(exc)))
        except Exception as exc:  # noqa: BLE001
            skipped_comparisons.append(SkippedComparison(pdb_id=target.pdb_id, model=model_id, chain=target.chain_id, stage="comparison", reason="unsupported_structure", details=str(exc)))
    return {"sequence_reports": reports, "eligible": eligible, "comparisons": comparisons, "skipped_residues": skipped_residues, "skipped_comparisons": skipped_comparisons, "alignments": alignments}


def _dedupe_targets(targets: list[ComparisonTarget], excluded_entry: str | None = None) -> list[ComparisonTarget]:
    seen = set()
    result = []
    for target in sorted(targets, key=lambda t: (t.pdb_id, t.chain_id, t.entity_id or "")):
        key = (target.pdb_id.upper(), target.chain_id)
        if key[0] == excluded_entry or key in seen:
            continue
        seen.add(key)
        result.append(target)
    return result


def ref_path_for_worker(settings: AnalysisSettings, cache_root: Path) -> Path:
    return CacheManager(cache_root).structure_path(settings.pdb_id)


def _configure_logging(path: Path, level: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        filename=path,
        level=getattr(logging, level.upper(), logging.INFO),
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
        force=True,
    )
