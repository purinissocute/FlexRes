"""Fit mapped pocket backbone atoms and transfer the rigid transform to the whole chain."""

import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer

from flexres.analysis.alignment import (
    _one_letter, _path_for_pymol, _resolve_pymol_executable, _svd_fit, common_ca_arrays,
    kabsch, transform_residue,
)
from flexres.exceptions import AlignmentError, UnderdeterminedAlignmentError
from flexres.models import AlignmentResult, ChainObservation

# PyMOL receives paired coordinates in correspondence order, including the parser's
# altloc choice. Disabling atom-name matching avoids a second sequence alignment.
_PYMOL_FIT = """
import json
from pymol import cmd
from chempy import Atom
from chempy.models import Indexed

def load_points(name, coords):
    model = Indexed()
    for point in coords:
        atom = Atom()
        atom.coord = point
        model.atom.append(atom)
    cmd.load_model(model, name)

cmd.set("matrix_mode", 1)
with open(input_path) as stream:
    mobile, target = json.load(stream)
load_points("mobile", mobile)
load_points("target", target)
cmd.fit("mobile", "target", matchmaker=-1, cycles=0)
with open(output_path, "w") as stream:
    json.dump(cmd.get_object_matrix("mobile"), stream)
cmd.quit()
"""


def _pymol_fit(mobile, target, executable):
    executable = _resolve_pymol_executable(executable)
    with tempfile.TemporaryDirectory(prefix="flexres_pocket_") as directory:
        root = Path(directory)
        coords, matrix, script = (root / name for name in ("coords.json", "matrix.json", "fit.py"))
        coords.write_text(json.dumps([mobile.tolist(), target.tolist()]))
        script.write_text(f"input_path = {_path_for_pymol(coords, executable)!r}\n"
                          f"output_path = {_path_for_pymol(matrix, executable)!r}\n" + _PYMOL_FIT)
        try:
            proc = subprocess.run([executable, "-cq", _path_for_pymol(script, executable)],
                                  capture_output=True, text=True, timeout=300)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise AlignmentError(f"PyMOL pocket fit failed: {exc}") from exc
        if proc.returncode or not matrix.exists():
            raise AlignmentError(f"PyMOL pocket fit failed: {proc.stderr or proc.stdout}")
        transform = np.asarray(json.loads(matrix.read_text())).reshape(4, 4)
        return transform[:3, :3].T, transform[:3, 3]


def _valid_geometry(mobile, target):
    return all(np.linalg.matrix_rank(points - points[0]) >= 2 for points in (mobile, target))


def align_pocket_backbone(reference: ChainObservation, comparison: ChainObservation,
                          positions: set[int], backend: str, pymol_executable: str):
    mobile, target, numbers, ca_indices = [], [], [], []
    for pos in sorted(positions & reference.residues.keys() & comparison.residues.keys()):
        ref, comp = reference.residues[pos], comparison.residues[pos]
        if _one_letter(ref) == "X" or _one_letter(ref) != _one_letter(comp):
            continue
        for atom in ("n", "ca", "c", "o"):
            left, right = getattr(ref.atoms, atom), getattr(comp.atoms, atom)
            if left is not None and right is not None:
                if atom == "ca":
                    ca_indices.append(len(numbers))
                numbers.append(pos)
                target.append(left)
                mobile.append(right)
    count = len(set(numbers))
    if count < 5 or len(numbers) < 12:
        raise UnderdeterminedAlignmentError(
            f"matched {count} pocket residues and {len(numbers)} backbone atoms; need at least 5 residues and 12 atoms")
    mobile, target, numbers = np.asarray(mobile), np.asarray(target), np.asarray(numbers)
    if not _valid_geometry(mobile, target):
        raise UnderdeterminedAlignmentError("pocket backbone coordinates are collinear or coincident")

    # Select the same inlier residues for every backend. Trim whole residues using
    # their RMS residual and a robust estimate of its spread (scaled median absolute deviation).
    kept = np.ones(len(numbers), dtype=bool)
    rotation, translation, before = kabsch(mobile, target)
    cycles = 0
    for _ in range(5):
        ids, groups, sizes = np.unique(numbers[kept], return_inverse=True, return_counts=True)
        squared = np.sum((mobile[kept] @ rotation + translation - target[kept]) ** 2, axis=1)
        residuals = np.sqrt(np.bincount(groups, weights=squared) / sizes)
        median = np.median(residuals)
        cutoff = max(2.0, median + 3 * 1.4826 * np.median(np.abs(residuals - median)))
        retained = ids[residuals <= cutoff]
        selected = np.isin(numbers, retained)
        if len(retained) == len(ids) or len(retained) < 5 or selected.sum() < 12:
            break
        if not _valid_geometry(mobile[selected], target[selected]):
            break
        kept = selected
        rotation, translation, _ = kabsch(mobile[kept], target[kept])
        cycles += 1

    if backend == "biopython":
        rotation, translation, _ = _svd_fit(SVDSuperimposer, mobile[kept], target[kept])
    elif backend == "pymol":
        rotation, translation = _pymol_fit(mobile[kept], target[kept], pymol_executable)
    aligned = comparison.model_copy(update={"residues": {
        pos: transform_residue(res, rotation, translation) for pos, res in comparison.residues.items()
    }})
    # Keep the existing chain cutoff in whole-chain C-alpha units even for a pocket-derived frame.
    ref_ca, comp_ca, paired = common_ca_arrays(reference, comparison)
    global_sq = np.sum((comp_ca @ rotation + translation - ref_ca) ** 2, axis=1)
    fit_sq = np.sum((mobile[kept] @ rotation + translation - target[kept]) ** 2, axis=1)
    fitted_ca = int(kept[ca_indices].sum())
    return aligned, AlignmentResult(
        backend=backend, rotation=rotation.tolist(), translation=translation.tolist(),
        global_ca_rmsd_angstrom=float(np.sqrt(global_sq.mean())), paired_ca_count=len(paired),
        aligned_ca_count=fitted_ca, fit_ca_fraction=fitted_ca / len(paired),
        aligned_residue_count=len(np.unique(numbers[kept])), alignment_cycles=cycles,
        aligned_atom_count_before_outlier_rejection=len(numbers),
        aligned_atom_count_after_outlier_rejection=int(kept.sum()),
        alignment_rmsd_before_outlier_rejection=before,
        alignment_rmsd_after_outlier_rejection=float(np.sqrt(fit_sq.mean())),
    )
