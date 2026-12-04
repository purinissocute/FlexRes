"""Sequence identity checks against UniProt residue positions."""

from __future__ import annotations

from Bio.Align import PairwiseAligner

from flexres.models import ChainObservation
from flexres.structures.atoms import AA3_TO_1


def canonical_mismatches(chain: ChainObservation, canonical_sequence: str, limit: int = 20) -> list[str]:
    """Return mapped residues that do not match the canonical UniProt sequence."""
    return [mismatch for _, mismatch in canonical_mismatch_positions(chain, canonical_sequence, limit)]


def canonical_mismatch_positions(chain: ChainObservation, canonical_sequence: str, limit: int = 20) -> list[tuple[int, str]]:
    """Return UniProt residue numbers and labels that differ from the canonical sequence."""
    positioned: list[tuple[int, str]] = []
    for uniprot_resno, residue in sorted(chain.residues.items()):
        if uniprot_resno < 1 or uniprot_resno > len(canonical_sequence):
            continue
        observed = AA3_TO_1.get(residue.key.residue_name.upper())
        expected = canonical_sequence[uniprot_resno - 1]
        if observed is None or observed == expected:
            continue
        mismatch = f"{expected}{uniprot_resno}{observed}"
        positioned.append((uniprot_resno, mismatch))
        if len(positioned) >= limit:
            break
    return positioned


def complete_position_map(sequence: str, canonical: str, anchors: dict[int, int]) -> dict[int, int]:
    """Extend trusted polymer-label to UniProt pairs within gaps between SIFTS anchors."""

    pairs = sorted((q, u) for q, u in anchors.items()
                   if q >= 1 and (not sequence or q <= len(sequence)) and 1 <= u <= len(canonical))
    # Keep undisputed anchors in rearrangements, but do not extrapolate through them.
    previous_max = 0
    disputed = set()
    for q, u in pairs:
        if u <= previous_max:
            disputed.add(q)
        previous_max = max(previous_max, u)
    following_min = len(canonical) + 1
    for q, u in reversed(pairs):
        if u >= following_min:
            disputed.add(q)
        following_min = min(following_min, u)
    if disputed or 0 in anchors.values():
        return {q: u for q, u in pairs if q not in disputed}
    result = dict(pairs)
    if not sequence:
        return result
    aligner = PairwiseAligner(mode="local", match_score=2, mismatch_score=-1,
                              open_gap_score=-5, extend_gap_score=-1)
    boundaries = [(0, 0), *pairs, (len(sequence) + 1, len(canonical) + 1)]
    for (q0, u0), (q1, u1) in zip(boundaries, boundaries[1:]):
        query, target = sequence[q0:q1-1], canonical[u0:u1-1]
        if not query or not target:
            continue
        if query == target:
            result.update((q0+i, u0+i) for i in range(1, len(query)+1))
            continue
        bounded = q0 > 0 and q1 <= len(sequence)
        aligner.mode = "global" if bounded else "local"
        common = None
        for index, alignment in enumerate(aligner.align(query, target)):
            if index == 64:
                common = None  # Too many equivalent placements to certify this interval.
                break
            paired = {(int(q), int(u)) for q, u in alignment.indices.T if q >= 0 and u >= 0}
            common = paired if common is None else common & paired
            if not common:
                break
        if not common:
            continue
        if not bounded and sum(query[q] == target[u] for q, u in common) < 3:
            continue
        result.update((q0 + q + 1, u0 + u + 1) for q, u in common)
    return result


def mapped_letters(sequence: str | None, positions: dict[int, int], observation: ChainObservation) -> dict[int, str]:
    """Prefer observed identities where both sequence and coordinates are available."""
    letters = {u: sequence[q - 1] for q, u in positions.items()} if sequence else {}
    for u, residue in observation.residues.items():
        letters[u] = AA3_TO_1.get(residue.key.residue_name, "X")
    return {u: aa for u, aa in letters.items() if aa != "X"}
