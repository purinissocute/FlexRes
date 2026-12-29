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

Local reference with a pocket selected by ligand name:

```bash
flexres analyse --input ./reference.pdb --uniprot P12931 --chain A \
  --ligand T4O --pocket-radius 5 --exclude-pdb 2SRC,1Y57 --output results/local_pocket
```

Include cross-species orthologs/homologs (e.g. comparing rat BCKDK `9DI9` against human BCKDK entries such as `4E01` and `4E00`):

```bash
flexres analyse \
  --pdb 9DI9 \
  --chain A \
  --ligand BT2 \
  --include-homologs \
  --homolog-min-identity 0.85 \
  --output results/9DI9_with_homologs
```

Use the accession, chain and ligand name for your file. `--input` accepts PDB and mmCIF coordinates. Supply `--uniprot` directly or give the corresponding `--pdb` ID to resolve the accession through SIFTS. FlexRes aligns the local protein sequence to UniProt and compares reliably mapped positions. Comparison discovery still uses the experimental PDB ensemble.

`--ligand` matches the residue name case-insensitively. If several copies exist in model 1, FlexRes chooses the copy with the shortest heavy-atom distance to the selected protein chain and records its chain and residue number in `flexres.log`. Use the explicit ligand selectors to choose a particular copy. Repeat `--exclude-pdb` or separate IDs with commas to omit entire comparison entries from both discovery routes.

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

Use `--all-residues` alone, select a ligand by name with `--ligand`, or specify its instance with `--ligand-name`, `--ligand-chain`, and `--ligand-residue`. Ligand selectors, including `--ligand-insertion-code`, require pocket mode. `--output-format` must include at least one of `csv` and `json`.

## Method

FlexRes quantifies residue-level conformational variability by comparing a reference protein chain against other experimental structures of the same UniProt protein.

### 1. Structure & Residue Mapping

FlexRes identifies the reference protein by **UniProt accession** and retrieves experimental chains mapping unambiguously to that accession. Tagged, truncated, and point-mutant constructs can contribute observations. Ligands, cofactors, and waters are excluded from protein fitting.

- **Residue correspondence** follows PDBe residue-level SIFTS mappings. FlexRes uses ungapped polymer-label spans for older entries and sequence alignment to fill gaps between anchors. Ambiguous positions are excluded. Missing atoms are never imputed, and `skipped_residues.csv` records omitted residue measurements. [PDBe residue-level SIFTS mappings](https://www.ebi.ac.uk/pdbe/news/sifts-data-now-included-pdbe-mmcif-files)
- **Mutations** relative to the canonical UniProt sequence are excluded by default. Pass `--include-mutations` to compare residues where both structures share the same substituted amino acid.
- **Optional sequence discovery.** Use `--mmseqs-threshold 2` to search for additional experimental entries when at most two distinct PDB entries beyond the reference pass whole-chain alignment. The threshold is configurable. RCSB’s MMseqs2 search requires a reference sequence of at least 25 residues and uses a 90% local identity cutoff. Hits undergo the same accession, mapping, and alignment checks. [RCSB Search API](https://search.rcsb.org/)
- **Multiple chains** within an experimental PDB entry are evaluated independently (model 1 only). By default (`--include-reference-entry`), other eligible chains in the reference PDB are included, while self-comparison is skipped. Pass `--exclude-reference-entry` to compare only against **other** PDB entries.

### 2. Pocket Selection (Pocket Mode)

When ligand options (`--ligand-name`, `--ligand-chain`, `--ligand-residue`) are provided, the binding pocket includes every reference-chain residue with at least one heavy atom within `--pocket-radius` (default **5.0 Å**) of any ligand heavy atom.

- A blank `--ligand-insertion-code` selects only the unlettered residue. Use `--ligand-insertion-code A` to select insertion A.
- Free amino acids can serve as pocket ligands. Element-based filtering excludes hydrogen isotopes while retaining heavy metals such as mercury (`Hg`).
- The resulting UniProt residue set is tracked across all comparison chains, including apo structures lacking the ligand.

> **Docking tip.** Choose the ligand occupying the sub-pocket of interest. In Aurora-A (`8C1D`), selecting fragment `T2F` (chain A, residue 401) captures the pocket where R179 and Y199 shift. Selecting `ADP` targets the nucleotide site and can miss that signal.

### 3. Global Alignment & Metrics

Each comparison chain is globally aligned to the reference using the selected backend (`pymol`, `biopython`, or `kabsch`). A valid fit requires at least three non-collinear Cα pairs. Chains whose global Cα RMSD exceeds `--alignment-rmsd-cutoff` (default **3.0 Å**, evaluated over all paired Cα atoms after fitting) are excluded and logged in `skipped_comparisons.csv`. Alignment records report how many pairs were scored (`paired_ca_count`), how many contributed to the final fit (`aligned_ca_count`), and the fraction used (`fit_ca_fraction`).

| Metric | Description |
|---|---|
| `ca_displacement_angstrom` | Euclidean distance between corresponding Cα atoms after global alignment. |
| `backbone_rmsd_angstrom` | Heavy-atom RMSD over `N`, `CA`, `C`, and `O` in globally aligned coordinates. |
| `side_chain_rmsd_angstrom` | Heavy-atom RMSD over paired side-chain atoms (**primary ranked metric**). Excludes terminal oxygens (`OXT`, `OT1`, `OT2`), handles symmetry-equivalent atom swaps (Arg, Asp, Glu, Leu, Val, Phe, Tyr), and maximizes atom coverage before minimizing RMSD on partial side chains. |

---

## Backbone Masking & Local Side-Chain RMSD

Backbone translation or rotation can raise global side-chain RMSD even when the side chain moves rigidly with the backbone. Two independent options help interpret that displacement.

```bash
flexres analyse --pdb 8C1D --chain A --all-residues --output results/8C1D_masked \
  --alignment-rmsd-cutoff 3.0 --backbone-mask-cutoff 2.0 \
  --backbone-relative-sidechain-rmsd
```

| Flag | Default | Behaviour |
|---|---|---|
| `--alignment-rmsd-cutoff` | 3.0 Å | Applied **first** to the whole-chain Cα fit. Excludes entire comparison chains above the cutoff. |
| `--backbone-mask-cutoff` | Disabled | Masks individual residue observations whose N–CA–C–O backbone RMSD strictly exceeds the threshold. Produces a filtered ranking and a table of contiguous masked UniProt positions. |
| `--backbone-relative-sidechain-rmsd` | Off | Locally fits each residue’s `N`, `CA`, and `C` atoms onto the reference before measuring side-chain RMSD (`sidechain_rmsd_backbone_relative_angstrom`). Works with or without masking. |

> Raw CSV and JSON files retain masked observations with their status, reason, and threshold. `sidechain_rmsd_global_angstrom` mirrors `side_chain_rmsd_angstrom` for backward compatibility. The 2.0 Å cutoff is an example. Because masking can hide coupled backbone and side-chain rearrangements, inspect global and backbone-relative scores together.

---

## Outputs

FlexRes reports measurements for interpreting residue variability. Use `--output-format` to select CSV, JSON, or both (default).

| File | Description |
|---|---|
| `residue_comparisons.csv` | Per-residue experimental observations, sorted by descending side-chain RMSD. |
| `residue_summary.csv` | Per-residue summary with one column per comparison PDB/chain plus mean, SD, maximum, and 90th percentile. Sorted by descending maximum side-chain RMSD. |
| `residue_summary_masked.csv` | Filtered experimental ranking when `--backbone-mask-cutoff` is enabled. |
| `backbone_rearranged_regions.csv` | Contiguous masked UniProt positions per chain and model when masking is enabled. |
| `sequence_reports.csv` | Per-chain sequence identity, coverage, and UniProt-numbered substitutions relative to the reference, independent of pocket selection and the global RMSD cutoff. |
| `skipped_comparisons.csv` | Excluded chains and models with skip reasons. |
| `skipped_residues.csv` | Omitted residue observations and missing-atom details. |
| `analysis.json` | Full-precision structured results, including comparison tables and alignment records. |
| `manifest.json` | Run timestamp, CLI settings, API endpoints, counts, cache path, and dependency versions. |
| `flexres.log` | Run log with retrieval messages and warnings. |

---

## APIs, Cache & Development

FlexRes uses **RCSB** for mmCIF downloads and UniProt/sequence searches, and **PDBe/SIFTS** for chain and residue mapping. Downloads are cached in the platform cache directory, usually `~/.cache/flexres/` on Linux, under `structures/`, `mappings/`, `searches/`, and `metadata/`. Use `--cache-dir` to override the location and `--force-redownload` to refresh cached files.

```bash
python -m pytest -q          # Default offline test suite
python -m pytest -q -m live  # Select tests marked live, when available
```
