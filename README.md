# FlexRes

FlexRes identifies residues with observed side-chain conformational differences across experimentally determined structures of the same UniProt protein.



## Install

Recommended conda environment, including PyMOL:

```bash
conda env create -f environment.yml
conda activate flexres
```

Pip install with the PyMOL extra:

```bash
python -m pip install "flexres[pymol]"
```

Development install:

```bash
python -m pip install -e ".[test]"
```

PyMOL is the default structural alignment backend. The package also includes an experimental Biopython/SVDSuperimposer backend and a deterministic UniProt-mapped C-alpha Kabsch backend for testing or fallback use in standard Python environments.

## Command-line use

Pocket mode:

```bash
flexres analyse \
  --pdb 8C1D \
  --chain A \
  --ligand-name T2F \
  --ligand-chain A \
  --ligand-residue 401 \
  --pocket-radius 5 \
  --output results/8C1D_A_pocket
```

Whole-protein mode:

```bash
flexres analyse \
  --pdb 8C1D \
  --chain A \
  --all-residues \
  --output results/8C1D_A
```

Use PyMOL for structural superposition:

```bash
flexres analyse \
  --pdb 8C1D \
  --chain A \
  --all-residues \
  --output results/8C1D_A_pymol
```

Use the experimental Biopython backend:

```bash
flexres analyse \
  --pdb 8C1D \
  --chain A \
  --all-residues \
  --alignment-backend biopython \
  --output results/8C1D_A_biopython
```

Exactly one analysis selection is required: `--all-residues`, or the complete ligand specification `--ligand-name`, `--ligand-chain`, and `--ligand-residue`.

## Method

FlexRes identifies the reference protein by UniProt accession. Each experimental chain must map unambiguously to that accession. Tagged and truncated constructs and point mutants can contribute observations. Ligands, cofactors, and waters are excluded from protein matching and fitting. Ligand coordinates are used for the user-selected reference pocket.

Residue correspondence follows PDBe residue-level SIFTS cross-references. For older records with only segment mappings, FlexRes uses ungapped spans in polymer-label numbering. Gaps are filled by aligning the deposited protein sequence to UniProt between known anchors. Ambiguous placements are omitted. Author residue numbers and insertion codes locate atoms within each structure. Residues with different amino acids or without reliable corresponding coordinates are skipped individually. By default, mapped canonical-UniProt substitutions are also excluded. With `--include-mutations`, the same substituted amino acid in both structures can be compared. [PDBe SIFTS documentation](https://www.ebi.ac.uk/pdbe/news/sifts-data-now-included-pdbe-mmcif-files)

In pocket mode, the reference ligand is selected by ligand residue name, ligand chain, and ligand residue number. The reference pocket is every amino-acid residue in the selected reference chain with at least one protein heavy atom within the selected radius of any ligand heavy atom. The default pocket radius is 5 angstroms. Hydrogens are ignored. The resulting UniProt residue set is analysed across all comparison chains, even when the comparison structure lacks the ligand.

For docking-oriented use, select the ligand that defines the binding site or fragment elaboration site you care about. For example, in the Aurora-A 8C1D fragment series, `T2F` chain A residue 401 captures the pocket where R179 and Y199 move; using ADP instead analyses the nucleotide site and can hide that signal.

For each comparison chain and model, the comparison chain is globally aligned to the reference chain. Metrics are then calculated from the aligned comparison coordinates:

- `ca_displacement_angstrom`: Euclidean distance between corresponding C-alpha atoms after global alignment. This is the per-residue CA-only RMSD value.
- `backbone_rmsd_angstrom`: RMSD over N, CA, C, and O without a second residue-level superposition.
- `side_chain_rmsd_angstrom`: RMSD over corresponding side-chain heavy atoms without a second residue-level superposition. This is the primary ranked metric.

Comparison chains with global C-alpha alignment RMSD above `--alignment-rmsd-cutoff` are skipped and reported in `skipped_comparisons.csv`; the default cutoff is 3.0 angstroms.

Missing residues or atoms are not imputed and are not assigned zero. They are reported in `skipped_residues.csv`.

Multiple mapped chains from the same PDB entry are reported separately because they are separate experimental observations. Only coordinate model 1 is analysed for each chain.

## Optional AlphaFold fallback

```bash
flexres analyse --pdb 8C1D --chain A --all-residues --output results/8C1D_AF \
  --alphafold-fallback --alphafold-threshold 2 --combined-ranking
```

The fallback is opt-in. The threshold counts **additional distinct experimental PDB entries** with eligible chains, before alignment and pocket filtering. Multiple chains in one entry count once and are compared independently. When initially at or below the threshold, FlexRes also searches experimental entities with the RCSB MMseqs2 service for query sequences of at least 25 residues. The sequence search uses a 90% local identity discovery cutoff. Hits must independently satisfy the same accession and residue mapping checks. No local sequence-search installation is required. [RCSB Search API](https://search.rcsb.org/)

If the final count is at or below the threshold, FlexRes queries AlphaFold DB by accession for existing AF2 monomer predictions. It caches prediction metadata and versioned ModelCIF files. The declared prediction range must cover the full UniProt sequence, and its chain must agree with that sequence. Experimental constructs may differ in length or sequence. Comparisons use their reliably mapped overlap. Overlapping prediction fragments are excluded. Each eligible predicted chain and coordinate model uses the selected alignment backend (PyMOL by default), the same global RMSD cutoff, and the same side-chain heavy-atom ranking. [AlphaFold DB downloads](https://alphafold.ebi.ac.uk/download)

There is no verified general accession-based AF3 retrieval service for arbitrary UniProt proteins. FlexRes checks the model-generation method and currently retrieves AF2 monomers only. The prediction-provider interface supports adding a documented retrieval source later. No inference is run. [AlphaFold DB FAQ](https://alphafold.ebi.ac.uk/faq)

Experimental comparisons and summaries retain their filenames. With fallback enabled, `predicted_residue_comparisons.csv` and the corresponding JSON array report model differences separately. `--combined-ranking` adds `combined_residue_comparisons.csv` and a combined JSON array sorted by the same metric. Observation rows include source, verified sequence length and equality, provider, versioned model identifier, and per-residue AF2 pLDDT from the Cα confidence field where available. Experimental confidence fields are empty. A prediction provides one structural hypothesis. Model error, uncertain side-chain placement, and omitted binding partners can all produce displacement. A high pLDDT does not establish a conformational change or experimentally validated flexibility.

## Outputs

The analysis directory contains:

- `residue_comparisons.csv`: ranked residue observations, sorted by descending side-chain RMSD.
- `residue_summary.csv`: final per-residue side-chain RMSD table, with one column per comparison PDB/chain plus mean, standard deviation, maximum, and p90, sorted by descending maximum side-chain RMSD.
- `sequence_reports.csv` and the JSON `sequence_reports` array record each mapped comparison chain’s sequence identity, coverage and substitutions relative to the experimental reference (for example, A3V uses UniProt position 3). Identity is the fraction of shared reliably mapped amino acids that agree. Coverage divides the shared position count by each deposited chain’s length. Missing lengths yield empty coverage fields. Deposited sequence includes unresolved residues where metadata permits. These statistics are independent of pocket selection and the structural cutoff.
- `skipped_comparisons.csv`: skipped chains/models and reasons.
- `skipped_residues.csv`: omitted residue metrics and missing atom details.
- `analysis.json`: full precision structured results.
- `manifest.json`: run timestamp, settings, API endpoints, counts, cache path, and dependency versions.
- `flexres.log`: validation, retrieval, alignment, skip, and output log messages.

No output labels residues as flexible, inflexible, recommended, or not recommended.

## Development

```bash
python -m pytest -q
```

Live API tests should be marked separately and are not required for the default suite:

```bash
python -m pytest -q -m live
```

## APIs and cache

Flexres uses RCSB for mmCIF downloads and UniProt-to-PDB search, and PDBe/SIFTS-style mappings for chain and residue mapping. Cached files are stored under the platform cache directory by default, normally `~/.cache/flexres/`, with separate folders for structures, mappings, searches, and metadata. Use `--cache-dir` to override and `--force-redownload` to refresh cached content.
