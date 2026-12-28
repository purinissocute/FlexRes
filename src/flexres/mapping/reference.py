"""Reference-chain validation and mapping."""

from __future__ import annotations

from pathlib import Path

from flexres.api.sifts import SIFTSClient
from flexres.exceptions import ChainNotFoundError, ReferenceStructureError
from flexres.mapping.sequence import complete_position_map
from flexres.mapping.validation import require_single_uniprot
from flexres.structures.atoms import AA3_TO_1
from flexres.structures.chains import chain_is_protein, get_chain, get_model
from flexres.structures.parser import author_position_map, polymer_sequences, protein_residue, read_structure, residue_number_and_icode


def validate_reference_chain(path: Path, pdb_id: str, chain_id: str) -> None:
    structure = read_structure(path)
    model = get_model(structure, 1)
    try:
        chain = get_chain(model, chain_id)
    except ChainNotFoundError:
        raise ChainNotFoundError(f"chain {chain_id} was not found in reference PDB {pdb_id}") from None
    if not chain_is_protein(chain):
        raise ReferenceStructureError(f"chain {chain_id} in {pdb_id} is not a protein chain")


def reference_uniprot(sifts: SIFTSClient, pdb_id: str, chain_id: str, force: bool = False) -> str:
    accessions = sifts.chain_uniprot_accessions(pdb_id, chain_id, force=force)
    return require_single_uniprot(accessions, pdb_id, chain_id)


def local_reference_mapping(
    path: Path, chain_id: str, accession: str, canonical: str,
) -> tuple[str, dict[int, int], dict[tuple[int, str], tuple[str, int]]]:
    """Map local coordinates without assuming they use the deposited PDB numbering."""
    chain = read_structure(path)[0][chain_id]
    residues = [res for res in chain if protein_residue(res)]
    sequence = polymer_sequences(path).get(chain_id) if path.suffix.lower() != ".pdb" else None
    if sequence and all(res.label_seq is not None for res in residues):
        positions = complete_position_map(sequence, canonical, {})
        return sequence, positions, author_position_map(chain, positions, accession)

    sequence = "".join(AA3_TO_1[res.name] for res in residues)
    positions = complete_position_map(sequence, canonical, {})
    mapping = {residue_number_and_icode(res): (accession, positions[i])
               for i, res in enumerate(residues, 1) if i in positions}
    return sequence, positions, mapping
