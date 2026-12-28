"""Parse mmCIF files into analysis-ready observations."""

from __future__ import annotations

import logging
from pathlib import Path

import gemmi
from scipy.spatial import cKDTree

from flexres.exceptions import LigandNotFoundError, StructureParseError
from flexres.models import AtomCoordinates, ChainObservation, ResidueKey, ResidueObservation
from flexres.structures.atoms import BACKBONE_ATOMS, TERMINAL_OXYGENS, choose_altloc_atoms, clean_gemmi_text, coord_list, is_amino_acid, is_hydrogen
from flexres.structures.chains import chain_is_protein, get_chain, get_model


def read_structure(path: Path) -> gemmi.Structure:
    try:
        return gemmi.read_structure(str(path))
    except Exception as exc:  # noqa: BLE001
        raise StructureParseError(f"failed to parse {path}: {exc}") from exc


def residue_number_and_icode(residue: object) -> tuple[int, str]:
    seqid = getattr(residue, "seqid")
    return int(seqid.num), clean_gemmi_text(getattr(seqid, "icode", ""))


def residue_label_number(residue: object) -> int | None:
    label_seq = getattr(residue, "label_seq", None)
    return int(label_seq) if label_seq is not None else None


def author_position_map(chain, positions: dict[int, int], accession: str) -> dict:
    """Use the original polymer labels to map exact author numbers and insertion codes."""
    return {
        residue_number_and_icode(residue): (accession, positions[residue.label_seq])
        for residue in chain
        if is_amino_acid(residue) and residue.label_seq in positions
    }


def protein_residue(residue) -> bool:
    if not is_amino_acid(residue) or residue.entity_type in (gemmi.EntityType.NonPolymer, gemmi.EntityType.Water):
        return False
    # Coordinate-only PDBs can lack entity assignments.
    return (residue.entity_type == gemmi.EntityType.Polymer or residue.het_flag != "H"
            or residue.label_seq is not None or residue.name in {"MSE", "SEC", "PYL"})


def parse_chain_observation(
    path: Path,
    pdb_id: str,
    chain_id: str,
    uniprot_id: str,
    residue_map: dict[tuple[int, str], tuple[str, int]],
    model_id: int = 1,
    experimental_method: str | None = None,
    resolution_angstrom: float | None = None,
) -> ChainObservation:
    structure = read_structure(path)
    model = get_model(structure, model_id)
    chain = get_chain(model, chain_id)
    if not chain_is_protein(chain):
        raise StructureParseError(f"chain {chain_id} in {pdb_id} is not a protein chain")
    residues: dict[int, ResidueObservation] = {}
    for residue in chain:
        if not protein_residue(residue):
            continue
        pdb_resno, icode = residue_number_and_icode(residue)
        mapping = residue_map.get((pdb_resno, icode))
        if mapping is None:
            continue
        mapped_accession, uniprot_resno = mapping
        if mapped_accession != uniprot_id:
            continue
        chosen, altloc_used = choose_altloc_atoms(list(residue))
        atom_coords = {name.lower(): coord_list(chosen[name]) if name in chosen else None for name in BACKBONE_ATOMS}
        heavy = [coord_list(atom) for atom in chosen.values() if not is_hydrogen(atom)]
        side_chain = {
            name: coord_list(atom)
            for name, atom in chosen.items()
            if name not in BACKBONE_ATOMS and name not in TERMINAL_OXYGENS and not is_hydrogen(atom)
        }
        key = ResidueKey(
            pdb_id=pdb_id.upper(),
            model_id=model_id,
            chain_id=chain_id,
            residue_number=pdb_resno,
            insertion_code=icode,
            residue_name=str(getattr(residue, "name", "")).strip().upper(),
            uniprot_id=uniprot_id,
            uniprot_residue_number=uniprot_resno,
        )
        residues[uniprot_resno] = ResidueObservation(
            key=key,
            atoms=AtomCoordinates(**atom_coords),
            all_heavy_atoms=heavy,
            side_chain_heavy_atoms=side_chain,
            alternate_location_used=altloc_used,
        )
    return ChainObservation(
        pdb_id=pdb_id.upper(),
        model_id=model_id,
        chain_id=chain_id,
        uniprot_id=uniprot_id,
        residues=residues,
        experimental_method=experimental_method,
        resolution_angstrom=resolution_angstrom,
    )


def find_ligand_heavy_atoms(
    path: Path,
    chain_id: str,
    ligand_name: str,
    ligand_residue: int | None,
    insertion_code: str = "",
    model_id: int = 1,
) -> list[list[float]]:
    structure = read_structure(path)
    model = get_model(structure, model_id)
    protein_atoms = []
    candidates: list[tuple[str, int, str, str, list[list[float]]]] = []
    for chain in model:
        for residue in chain:
            if ligand_residue is None and protein_residue(residue):
                if chain.name == chain_id:
                    chosen, _ = choose_altloc_atoms(residue)
                    protein_atoms.extend(coord_list(atom) for atom in chosen.values() if not is_hydrogen(atom))
                continue
            name = str(getattr(residue, "name", "")).strip().upper()
            if residue.entity_type in (gemmi.EntityType.Polymer, gemmi.EntityType.Water) or residue.is_water():
                continue
            if residue.entity_type == gemmi.EntityType.Unknown and (
                residue.label_seq is not None or (is_amino_acid(residue) and residue.het_flag != "H")
            ):
                continue
            resno, icode = residue_number_and_icode(residue)
            chosen, _ = choose_altloc_atoms(list(residue))
            heavy = [coord_list(atom) for atom in chosen.values() if not is_hydrogen(atom)]
            candidates.append((name, resno, icode, getattr(chain, "name", ""), heavy))
    if ligand_residue is None:
        copies = [item for item in candidates if item[0] == ligand_name.upper() and item[4]]
        if not copies or not protein_atoms:
            raise LigandNotFoundError(f"cannot locate {ligand_name} with heavy atoms near protein chain {chain_id}")
        tree = cKDTree(protein_atoms)
        name, num, code, chain, atoms = min(copies, key=lambda item: (
            tree.query(item[4])[0].min(), item[3], item[1], item[2]))
        logging.getLogger("flexres").info("Selected ligand %s chain %s residue %d%s for protein chain %s",
                                          name, chain, num, code, chain_id)
        return atoms
    matches = [
        heavy
        for name, resno, icode, cid, heavy in candidates
        if name == ligand_name.upper()
        and cid == chain_id
        and resno == ligand_residue
        and icode == insertion_code
    ]
    if len(matches) == 1:
        return matches[0]
    similar = [
        f"- {name}, chain {cid}, residue {resno}{icode}".rstrip()
        for name, resno, icode, cid, _ in candidates
        if name == ligand_name.upper() or resno == ligand_residue
    ]
    detail = "\n".join(similar[:20]) if similar else "No ligand-like residues were found."
    raise LigandNotFoundError(
        f"ligand {ligand_name} {chain_id} {ligand_residue}{insertion_code} was not found uniquely.\n\n"
        f"Possible matching ligands:\n{detail}"
    )


def polymer_sequences(path: Path) -> dict[str, str]:
    """Index deposited protein sequences by author chain, including unobserved positions."""
    block = gemmi.cif.read(str(path)).sole_block()
    sequences = {}
    canonical = dict(block.find("_entity_poly.", ["entity_id", "pdbx_seq_one_letter_code_can"]))
    for entity, kind in block.find("_entity_poly.", ["entity_id", "type"]):
        if not gemmi.cif.as_string(kind).startswith("polypeptide"):
            continue
        sequence = "".join(gemmi.cif.as_string(canonical.get(entity, "?")).split())
        if not sequence:
            # ModelCIF permits the full sequence as numbered monomers instead.
            positions = {}
            for eid, num, mon in block.find("_entity_poly_seq.", ["entity_id", "num", "mon_id"]):
                if eid == entity:
                    aa = gemmi.find_tabulated_residue(mon).one_letter_code.upper()
                    if not aa.strip() or int(num) in positions:
                        positions = {}
                        break
                    positions[int(num)] = aa
            if positions and sorted(positions) == list(range(1, len(positions) + 1)):
                sequence = "".join(positions[i] for i in sorted(positions))
        if sequence and sequence.isalpha():
            sequences[entity] = sequence
    chains = {}
    for auth, entity in block.find("_atom_site.", ["auth_asym_id", "label_entity_id"]):
        if entity in sequences:
            name = gemmi.cif.as_string(auth)
            if chains.setdefault(name, sequences[entity]) != sequences[entity]:
                raise StructureParseError(f"ambiguous protein sequence for chain {name}")
    return chains
