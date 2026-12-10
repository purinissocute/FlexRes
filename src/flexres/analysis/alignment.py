"""Whole-chain structural alignment."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from flexres.exceptions import AlignmentError, UnderdeterminedAlignmentError
from flexres.models import AlignmentResult, ChainObservation, ResidueObservation
from flexres.structures.atoms import AA3_TO_1


def kabsch(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Return rotation, translation, and RMSD to superpose mobile onto target."""
    if mobile.shape != target.shape or mobile.ndim != 2 or mobile.shape[1] != 3 or mobile.shape[0] == 0:
        raise AlignmentError("cannot align empty or mismatched coordinate arrays")
    mobile_centroid = mobile.mean(axis=0)
    target_centroid = target.mean(axis=0)
    m0 = mobile - mobile_centroid
    t0 = target - target_centroid
    covariance = m0.T @ t0
    v, _, wt = np.linalg.svd(covariance)
    d = np.sign(np.linalg.det(v @ wt))
    correction = np.diag([1.0, 1.0, d])
    rotation = v @ correction @ wt
    translation = target_centroid - mobile_centroid @ rotation
    transformed = mobile @ rotation + translation
    rmsd = float(np.sqrt(np.mean(np.sum((transformed - target) ** 2, axis=1))))
    return rotation, translation, rmsd


def _validate_chain_fit(mobile, target, stage: str) -> None:
    count = len(mobile)
    if count < 3:
        raise UnderdeterminedAlignmentError(f"{stage}: {count} paired C-alpha atoms; at least three required")
    for label, points in (("comparison", mobile), ("reference", target)):
        points = np.asarray(points, dtype=float)
        if np.linalg.matrix_rank(points - points[0]) < 2:
            raise UnderdeterminedAlignmentError(f"{stage}: {label} C-alpha coordinates are collinear or coincident")


def common_ca_arrays(reference: ChainObservation, comparison: ChainObservation) -> tuple[np.ndarray, np.ndarray, list[int]]:
    common = sorted(set(reference.residues) & set(comparison.residues))
    ref_coords: list[list[float]] = []
    comp_coords: list[list[float]] = []
    used: list[int] = []
    for uniprot_resno in common:
        ref_aa = _one_letter(reference.residues[uniprot_resno])
        if ref_aa == "X" or ref_aa != _one_letter(comparison.residues[uniprot_resno]):
            continue
        ref_ca = reference.residues[uniprot_resno].atoms.ca
        comp_ca = comparison.residues[uniprot_resno].atoms.ca
        if ref_ca is None or comp_ca is None:
            continue
        ref_coords.append(ref_ca)
        comp_coords.append(comp_ca)
        used.append(uniprot_resno)
    if not used:
        raise UnderdeterminedAlignmentError("no common mapped C-alpha atoms")
    return np.asarray(ref_coords, dtype=float), np.asarray(comp_coords, dtype=float), used


def align_chain_kabsch(reference: ChainObservation, comparison: ChainObservation) -> tuple[ChainObservation, AlignmentResult]:
    """Align comparison to reference using common mapped C-alpha atoms."""
    target, mobile, used = common_ca_arrays(reference, comparison)
    _validate_chain_fit(mobile, target, "Kabsch fit")
    rotation, translation, rmsd = kabsch(mobile, target)
    transformed_residues = {
        resno: transform_residue(residue, rotation, translation)
        for resno, residue in comparison.residues.items()
    }
    aligned = comparison.model_copy(update={"residues": transformed_residues})
    result = AlignmentResult(
        rotation=rotation.tolist(),
        translation=translation.tolist(),
        global_ca_rmsd_angstrom=rmsd,
        aligned_ca_count=len(used),
        paired_ca_count=len(used),
        fit_ca_fraction=1.0,
        aligned_residue_count=len(used),
        backend="kabsch",
    )
    return aligned, result


def align_chain_biopython(
    reference: ChainObservation,
    comparison: ChainObservation,
    outlier_cutoff_angstrom: float = 2.0,
    report_ca_cutoff_angstrom: float = 5.0,
    max_cycles: int = 5,
) -> tuple[ChainObservation, AlignmentResult]:
    """Align comparison to reference using exact residue pairs and Bio.SVDSuperimposer."""
    try:
        from Bio.SVDSuperimposer import SVDSuperimposer
    except ImportError as exc:
        raise AlignmentError("Biopython is required for --alignment-backend biopython") from exc

    candidate_pairs = _mapped_residue_pairs(reference, comparison)
    fit_pairs = _fit_pairs(candidate_pairs)
    if not fit_pairs:
        raise UnderdeterminedAlignmentError("no same-residue C-alpha atoms after sequence alignment")

    kept_indices = np.arange(len(fit_pairs))
    target_all = np.asarray([pair[0].atoms.ca for pair in fit_pairs], dtype=float)
    mobile_all = np.asarray([pair[1].atoms.ca for pair in fit_pairs], dtype=float)
    _validate_chain_fit(mobile_all, target_all, "initial Biopython fit")
    rotation, translation, rmsd_before = _svd_fit(SVDSuperimposer, mobile_all, target_all)
    rmsd_after = rmsd_before
    cycles = 0
    for cycle in range(1, max_cycles + 1):
        transformed = mobile_all[kept_indices] @ rotation + translation
        distances = np.linalg.norm(transformed - target_all[kept_indices], axis=1)
        next_indices = kept_indices[distances <= outlier_cutoff_angstrom]
        if len(next_indices) == len(kept_indices):
            break
        try:
            _validate_chain_fit(mobile_all[next_indices], target_all[next_indices], "Biopython outlier refinement")
        except UnderdeterminedAlignmentError:
            # Keep the last valid transform and its matching fit statistics.
            break
        kept_indices = next_indices
        rotation, translation, rmsd_after = _svd_fit(
            SVDSuperimposer, mobile_all[kept_indices], target_all[kept_indices])
        cycles = cycle

    all_residuals = mobile_all @ rotation + translation - target_all

    transformed_residues = {
        resno: transform_residue(residue, rotation, translation)
        for resno, residue in comparison.residues.items()
    }
    aligned = comparison.model_copy(update={"residues": transformed_residues})
    residue_pairs = [
        _aligned_pair(reference.chain_id, comparison.chain_id, ref, comp)
        for ref, comp in candidate_pairs
        if _ca_distance_after_transform(ref, comp, rotation, translation) <= report_ca_cutoff_angstrom
    ]
    result = AlignmentResult(
        rotation=rotation.tolist(),
        translation=translation.tolist(),
        global_ca_rmsd_angstrom=float(np.sqrt(np.mean(np.sum(all_residuals ** 2, axis=1)))),
        paired_ca_count=len(fit_pairs),
        fit_ca_fraction=len(kept_indices) / len(fit_pairs),
        aligned_ca_count=int(len(kept_indices)),
        alignment_rmsd_after_outlier_rejection=float(rmsd_after),
        aligned_atom_count_after_outlier_rejection=int(len(kept_indices)),
        alignment_cycles=cycles,
        alignment_rmsd_before_outlier_rejection=float(rmsd_before),
        aligned_atom_count_before_outlier_rejection=int(len(fit_pairs)),
        aligned_residue_count=len(residue_pairs),
        aligned_residue_pairs=residue_pairs,
        backend="biopython",
    )
    return aligned, result


def _mapped_residue_pairs(reference: ChainObservation, comparison: ChainObservation) -> list[tuple[ResidueObservation, ResidueObservation]]:
    return [(reference.residues[resno], comparison.residues[resno]) for resno in sorted(set(reference.residues) & set(comparison.residues))]


def _fit_pairs(candidate_pairs: list[tuple[ResidueObservation, ResidueObservation]]) -> list[tuple[ResidueObservation, ResidueObservation]]:
    return [
        (ref, comp)
        for ref, comp in candidate_pairs
        if _one_letter(ref) == _one_letter(comp) and _one_letter(ref) != "X" and ref.atoms.ca is not None and comp.atoms.ca is not None
    ]


def _one_letter(residue: ResidueObservation) -> str:
    return AA3_TO_1.get(residue.key.residue_name.upper(), "X")


def _svd_fit(superimposer_cls, mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    sup = superimposer_cls()
    sup.set(target, mobile)
    sup.run()
    rotation, translation = sup.get_rotran()
    return np.asarray(rotation, dtype=float), np.asarray(translation, dtype=float), float(sup.get_rms())


def _aligned_pair(reference_chain_id: str, comparison_chain_id: str, ref: ResidueObservation, comp: ResidueObservation) -> dict[str, str | int]:
    return {
        "reference_chain": reference_chain_id,
        "reference_residue_number": ref.key.residue_number,
        "reference_residue_name": ref.key.residue_name,
        "comparison_chain": comparison_chain_id,
        "comparison_residue_number": comp.key.residue_number,
        "comparison_residue_name": comp.key.residue_name,
    }


def _ca_distance_after_transform(ref: ResidueObservation, comp: ResidueObservation, rotation: np.ndarray, translation: np.ndarray) -> float:
    if ref.atoms.ca is None or comp.atoms.ca is None:
        return float("inf")
    transformed = np.asarray(comp.atoms.ca, dtype=float) @ rotation + translation
    return float(np.linalg.norm(transformed - np.asarray(ref.atoms.ca, dtype=float)))


def mapped_fit_residues(reference: ChainObservation, comparison: ChainObservation) -> tuple[list[str], list[str]]:
    """Restrict PyMOL fitting to the reliably paired protein Cα atoms."""
    pairs = _fit_pairs(_mapped_residue_pairs(reference, comparison))
    _validate_chain_fit([comp.atoms.ca for _, comp in pairs], [ref.atoms.ca for ref, _ in pairs], "initial PyMOL fit")
    def resi(residue):
        return f"{residue.key.residue_number}{residue.key.insertion_code}"
    return [resi(ref) for ref, _ in pairs], [resi(comp) for _, comp in pairs]


def align_chain_pymol(
    reference_path: Path,
    comparison_path: Path,
    reference_chain_id: str,
    comparison_chain_id: str,
    parse_aligned_comparison,
    pymol_executable: str = "pymol",
    comparison_model: int = 1,
    fit_residues: tuple[list[str], list[str]] | None = None,
) -> tuple[ChainObservation, AlignmentResult]:
    """Align comparison to reference with PyMOL cmd.align and parse transformed coordinates."""
    pymol_executable = _resolve_pymol_executable(pymol_executable)
    with tempfile.TemporaryDirectory(prefix="flexres_pymol_") as temp_dir:
        temp = Path(temp_dir)
        script_path = temp / "align.py"
        aligned_path = temp / "aligned_mobile.cif"
        metrics_path = temp / "metrics.json"
        script_path.write_text(
            _pymol_script(
                _path_for_pymol(reference_path, pymol_executable),
                _path_for_pymol(comparison_path, pymol_executable),
                reference_chain_id,
                comparison_chain_id,
                _path_for_pymol(aligned_path, pymol_executable),
                _path_for_pymol(metrics_path, pymol_executable),
                comparison_model, fit_residues,
            ),
            encoding="utf-8",
        )
        script_arg = _path_for_pymol(script_path, pymol_executable)
        try:
            completed = subprocess.run(
                [pymol_executable, "-cq", script_arg],
                check=False,
                capture_output=True,
                text=True,
                timeout=300,
            )
        except FileNotFoundError as exc:
            raise AlignmentError(f"PyMOL executable was not found: {pymol_executable}") from exc
        except subprocess.TimeoutExpired as exc:
            raise AlignmentError("PyMOL alignment timed out") from exc
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout or "").strip()
            raise AlignmentError(f"PyMOL alignment failed: {detail}")
        if not metrics_path.exists():
            raise AlignmentError("PyMOL did not produce aligned coordinates")
        metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
        if "underdetermined" in metrics:
            raise UnderdeterminedAlignmentError(metrics["underdetermined"])
        if not aligned_path.exists():
            raise AlignmentError("PyMOL did not produce aligned coordinates")
        _validate_chain_fit(metrics["retained_mobile_ca"], metrics["retained_ref_ca"], "PyMOL outlier refinement")
        aligned = parse_aligned_comparison(aligned_path)
        result = AlignmentResult(
            rotation=np.eye(3).tolist(),
            translation=[0.0, 0.0, 0.0],
            global_ca_rmsd_angstrom=metrics["all_pair_rmsd"],
            paired_ca_count=metrics["paired_ca_count"],
            fit_ca_fraction=metrics["aligned_atom_count_after_refinement"] / metrics["paired_ca_count"],
            aligned_ca_count=int(metrics["aligned_atom_count_after_refinement"]),
            alignment_rmsd_after_outlier_rejection=float(metrics["rmsd_after_refinement"]),
            aligned_atom_count_after_outlier_rejection=int(metrics["aligned_atom_count_after_refinement"]),
            alignment_cycles=int(metrics["cycles"]),
            alignment_rmsd_before_outlier_rejection=float(metrics["rmsd_before_refinement"]),
            aligned_atom_count_before_outlier_rejection=int(metrics["aligned_atom_count_before_refinement"]),
            raw_alignment_score=float(metrics["raw_alignment_score"]),
            aligned_residue_count=int(metrics["aligned_residue_count"]),
            aligned_residue_pairs=metrics.get("aligned_residue_pairs", []),
            backend="pymol",
        )
        return aligned, result


def _path_for_pymol(path: Path, pymol_executable: str) -> str:
    """Return a path string PyMOL can open, converting to Windows paths for .exe launchers."""
    if not pymol_executable.lower().endswith(".exe"):
        return str(path)
    try:
        converted = subprocess.run(
            ["wslpath", "-w", str(path)],
            check=True,
            capture_output=True,
            text=True,
        )
    except Exception:
        return str(path)
    return converted.stdout.strip()


def _resolve_pymol_executable(pymol_executable: str) -> str:
    if Path(pymol_executable).parts and (Path(pymol_executable).is_absolute() or "/" in pymol_executable or "\\" in pymol_executable):
        return pymol_executable
    found = shutil.which(pymol_executable)
    if found:
        return found
    env_bin = Path(sys.executable).parent / pymol_executable
    if env_bin.exists():
        return str(env_bin)
    return pymol_executable


def _pymol_script(
    reference_path: Path,
    comparison_path: Path,
    reference_chain_id: str,
    comparison_chain_id: str,
    aligned_path: Path,
    metrics_path: Path,
    comparison_model: int = 1,
    fit_residues: tuple[list[str], list[str]] | None = None,
) -> str:
    protein_sel = "(polymer.protein or resn MSE+SEC+PYL)"
    return f"""
from __future__ import annotations

import json
from pymol import cmd

cmd.load({str(reference_path)!r}, "ref")
cmd.load({str(comparison_path)!r}, "source_model")
cmd.create("mobile", "source_model and {protein_sel}", {comparison_model}, 1)
cmd.delete("source_model")
ref_fit = "ref and chain {reference_chain_id} and {protein_sel} and name CA and elem C"
mobile_fit = "mobile and chain {comparison_chain_id} and {protein_sel} and name CA and elem C"
fit_residues = {fit_residues!r}
# Select one CA per residue with the parser's occupancy/alternate-location priority.
def underdetermined(message):
    with open({str(metrics_path)!r}, "w", encoding="utf-8") as handle:
        json.dump({{"underdetermined": message}}, handle)
    cmd.quit()
    raise SystemExit(0)

def chosen_ca(selection):
    chosen = {{}}
    for atom in cmd.get_model(selection, state=1).atom:
        priority = (-atom.q, atom.alt != "", atom.alt != "A", atom.alt)
        if atom.resi not in chosen or priority < chosen[atom.resi][0]:
            chosen[atom.resi] = (priority, atom.index)
    return chosen

ref_chosen = chosen_ca(ref_fit)
mobile_chosen = chosen_ca(mobile_fit)
if fit_residues is None:
    ref_indices = [index for _, index in ref_chosen.values()]
    mobile_indices = [index for _, index in mobile_chosen.values()]
else:
    ref_ids, mobile_ids = fit_residues
    if len(ref_ids) != len(mobile_ids):
        raise ValueError("mismatched mapped C-alpha pair lists")
    index_pairs = [(ref_chosen[r][1], mobile_chosen[m][1]) for r, m in zip(ref_ids, mobile_ids)
                   if r in ref_chosen and m in mobile_chosen]
    ref_indices = [r for r, _ in index_pairs]
    mobile_indices = [m for _, m in index_pairs]
if min(len(ref_indices), len(mobile_indices)) < 3:
    underdetermined("initial PyMOL fit: fewer than three available C-alpha atoms")
cmd.select_list("ref_fit", "ref", ref_indices, mode="index")
cmd.select_list("mobile_fit", "mobile", mobile_indices, mode="index")
ref_fit, mobile_fit = "ref_fit", "mobile_fit"
if fit_residues is None:
    # Standalone use without a UniProt map: capture all sequence-aligned pairs before refinement.
    cmd.align(mobile_fit, ref_fit, cycles=0, transform=0, mobile_state=1, target_state=1, object="initial_pairs")
    paired_indices = [dict(column) for column in cmd.get_raw_alignment("initial_pairs")]
    index_pairs = [(p["ref"], p["mobile"]) for p in paired_indices if "ref" in p and "mobile" in p]
    cmd.delete("initial_pairs")
if len(index_pairs) < 3:
    underdetermined("initial PyMOL fit: fewer than three matched C-alpha pairs")
# Validate the retained subset using its original coordinates, before transformation or rounding.
original_ref = {{a.index: a.coord for a in cmd.get_model(ref_fit, state=1).atom}}
original_mobile = {{a.index: a.coord for a in cmd.get_model(mobile_fit, state=1).atom}}
result = cmd.align(
    mobile_fit,
    ref_fit,
    quiet=1, mobile_state=1, target_state=1,
    object="aln",
    reset=1,
)
ref_atoms = {{}}
mobile_atoms = {{}}
cmd.iterate("ref and chain {reference_chain_id} and {protein_sel} and name CA and elem C", "ref_atoms[index]=(chain, resi, resn)", space={{"ref_atoms": ref_atoms}})
cmd.iterate("mobile and chain {comparison_chain_id} and {protein_sel} and name CA and elem C", "mobile_atoms[index]=(chain, resi, resn)", space={{"mobile_atoms": mobile_atoms}})
retained_ref_ca = []
retained_mobile_ca = []
pairs = []
for column in cmd.get_raw_alignment("aln"):
    if len(column) != 2:
        continue
    first, second = column
    atoms = {{first[0]: first[1], second[0]: second[1]}}
    if "ref" not in atoms or "mobile" not in atoms:
        continue
    ref_atom = ref_atoms.get(atoms["ref"])
    mobile_atom = mobile_atoms.get(atoms["mobile"])
    if ref_atom is None or mobile_atom is None:
        continue
    retained_ref_ca.append(original_ref[atoms["ref"]])
    retained_mobile_ca.append(original_mobile[atoms["mobile"]])
    pairs.append({{
        "reference_chain": ref_atom[0],
        "reference_residue_number": ref_atom[1],
        "reference_residue_name": ref_atom[2],
        "comparison_chain": mobile_atom[0],
        "comparison_residue_number": mobile_atom[1],
        "comparison_residue_name": mobile_atom[2],
    }})
# get_model returns coordinates in the final fitted frame. Keep rejected pairs in the score.
ref_xyz = {{a.index: a.coord for a in cmd.get_model(ref_fit, state=1).atom}}
mobile_xyz = {{a.index: a.coord for a in cmd.get_model(mobile_fit, state=1).atom}}
squared = [sum((x - y) ** 2 for x, y in zip(ref_xyz[r], mobile_xyz[m])) for r, m in index_pairs]
cmd.save({str(aligned_path)!r}, "mobile")
metrics = {{
    "retained_ref_ca": retained_ref_ca,
    "retained_mobile_ca": retained_mobile_ca,
    "paired_ca_count": len(squared),
    "all_pair_rmsd": (sum(squared) / len(squared)) ** 0.5,
    "rmsd_after_refinement": result[0],
    "aligned_atom_count_after_refinement": result[1],
    "cycles": result[2],
    "rmsd_before_refinement": result[3],
    "aligned_atom_count_before_refinement": result[4],
    "raw_alignment_score": result[5],
    "aligned_residue_count": result[6],
    "aligned_residue_pairs": pairs,
}}
with open({str(metrics_path)!r}, "w", encoding="utf-8") as handle:
    json.dump(metrics, handle)
cmd.quit()
"""


def transform_point(point: list[float] | None, rotation: np.ndarray, translation: np.ndarray) -> list[float] | None:
    if point is None:
        return None
    return (np.asarray(point, dtype=float) @ rotation + translation).astype(float).tolist()


def transform_residue(residue: ResidueObservation, rotation: np.ndarray, translation: np.ndarray) -> ResidueObservation:
    atoms = residue.atoms.model_copy(
        update={
            "n": transform_point(residue.atoms.n, rotation, translation),
            "ca": transform_point(residue.atoms.ca, rotation, translation),
            "c": transform_point(residue.atoms.c, rotation, translation),
            "o": transform_point(residue.atoms.o, rotation, translation),
        }
    )
    heavy = [transform_point(point, rotation, translation) for point in residue.all_heavy_atoms]
    side_chain = {
        name: transformed
        for name, point in residue.side_chain_heavy_atoms.items()
        if (transformed := transform_point(point, rotation, translation)) is not None
    }
    return residue.model_copy(update={"atoms": atoms, "all_heavy_atoms": [p for p in heavy if p is not None], "side_chain_heavy_atoms": side_chain})
