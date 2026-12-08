"""Residue-level metric calculations."""

from __future__ import annotations

import numpy as np

from flexres.analysis.alignment import kabsch
from flexres.models import ResidueObservation
from flexres.structures.atoms import BACKBONE_ATOMS


def ca_displacement(reference_ca: list[float], comparison_ca: list[float]) -> float:
    """Euclidean C-alpha displacement in angstroms."""
    return float(np.linalg.norm(np.asarray(comparison_ca, dtype=float) - np.asarray(reference_ca, dtype=float)))


def backbone_rmsd(reference_atoms: dict[str, list[float]], comparison_atoms: dict[str, list[float]]) -> float:
    """Backbone N-CA-C-O RMSD after global chain alignment."""
    diffs = []
    for atom in BACKBONE_ATOMS:
        ref = np.asarray(reference_atoms[atom], dtype=float)
        comp = np.asarray(comparison_atoms[atom], dtype=float)
        diffs.append(float(np.sum((comp - ref) ** 2)))
    return float(np.sqrt(sum(diffs) / len(BACKBONE_ATOMS)))


def side_chain_rmsd(reference_atoms: dict[str, list[float]], comparison_atoms: dict[str, list[float]]) -> float:
    """Side-chain heavy-atom RMSD after global chain alignment."""
    common_atoms = sorted(set(reference_atoms) & set(comparison_atoms))
    if not common_atoms:
        raise ValueError("no common side-chain heavy atoms")
    diffs = []
    for atom in common_atoms:
        ref = np.asarray(reference_atoms[atom], dtype=float)
        comp = np.asarray(comparison_atoms[atom], dtype=float)
        diffs.append(float(np.sum((comp - ref) ** 2)))
    return float(np.sqrt(sum(diffs) / len(common_atoms)))


def missing_backbone_atoms(atom_values: object) -> list[str]:
    return [name for name in BACKBONE_ATOMS if getattr(atom_values, name.lower()) is None]


# Each permutation is a single chemical symmetry operation. Both sides of an
# aromatic ring must be exchanged together.
_EQUIVALENT_PAIRS = {
    "ARG": (("NH1", "NH2"),),
    "ASP": (("OD1", "OD2"),),
    "GLU": (("OE1", "OE2"),),
    "LEU": (("CD1", "CD2"),),
    "VAL": (("CG1", "CG2"),),
    "PHE": (("CD1", "CD2"), ("CE1", "CE2")),
    "TYR": (("CD1", "CD2"), ("CE1", "CE2")),
}


def backbone_relative_side_chain_rmsd(reference: ResidueObservation, comparison: ResidueObservation) -> float | None:
    """Fit mobile N, CA and C locally, then score corresponding heavy side-chain atoms."""
    frames = []
    for residue in (comparison, reference):
        coords = [residue.atoms.n, residue.atoms.ca, residue.atoms.c]
        if any(coord is None for coord in coords):
            return None
        frame = np.asarray(coords, dtype=float)
        if not np.isfinite(frame).all() or np.linalg.matrix_rank(frame - frame[0]) < 2:
            return None
        frames.append(frame)
    rotation, translation, _ = kabsch(*frames)
    mobile = {name: np.asarray(coord) @ rotation + translation
              for name, coord in comparison.side_chain_heavy_atoms.items() if name not in {"OXT", "OT1", "OT2"}}
    ref = reference.side_chain_heavy_atoms
    permutations = [mobile]
    pairs = _EQUIVALENT_PAIRS.get(reference.key.residue_name, ())
    if pairs:
        rename = dict(pairs)
        rename.update((b, a) for a, b in pairs)
        permutations.append({rename.get(name, name): xyz for name, xyz in mobile.items()})
    # For incomplete side chains prefer maximum atom coverage before comparing RMSDs.
    scores = [(-len(ref.keys() & atoms.keys()), side_chain_rmsd(ref, atoms))
              for atoms in permutations if ref.keys() & atoms.keys()]
    return min(scores)[1] if scores else None
