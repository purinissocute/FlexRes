"""Continuous runs of masked observations in UniProt numbering."""

from itertools import groupby
from statistics import fmean

REGION_COLUMNS = ["pdb_id", "chain_id", "model_id", "region_start", "region_end",
                  "number_of_residues", "mean_backbone_rmsd", "max_backbone_rmsd", "structure_source"]


def backbone_regions(rows: list[dict]) -> list[dict]:
    def chain_key(row):
        return (row["comparison_pdb_id"], row["comparison_chain"], row["comparison_model"], row["structure_source"])

    masked = sorted((row for row in rows if row["backbone_masked"]),
                    key=lambda row: (*chain_key(row), row["uniprot_residue_number"]))
    regions = []
    for (pdb, chain, model, source), observations in groupby(masked, key=chain_key):
        # Consecutive positions have the same difference from their running index.
        for _, run in groupby(enumerate(observations), key=lambda item: item[1]["uniprot_residue_number"] - item[0]):
            residues = [row for _, row in run]
            values = [row["backbone_rmsd_angstrom"] for row in residues]
            regions.append(dict(pdb_id=pdb, chain_id=chain, model_id=model, structure_source=source,
                                region_start=residues[0]["uniprot_residue_number"],
                                region_end=residues[-1]["uniprot_residue_number"],
                                number_of_residues=len(values), mean_backbone_rmsd=fmean(values),
                                max_backbone_rmsd=max(values)))
    return regions
