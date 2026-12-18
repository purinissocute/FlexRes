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

Use `--all-residues` alone or select a ligand with `--ligand-name`, `--ligand-chain`, and `--ligand-residue`. Ligand selectors, including `--ligand-insertion-code`, require pocket mode. `--output-format` must include at least one of `csv` and `json`.

## Method

FlexRes quantifies residue-level conformational variability by comparing a reference protein chain against other experimental structures of the same UniProt protein.

### 1. Structure & Residue Mapping

FlexRes identifies the reference protein by **UniProt accession** and retrieves experimental chains mapping unambiguously to that accession. Tagged, truncated, and point-mutant constructs can contribute observations. Ligands, cofactors, and waters are excluded from protein fitting.

- **Residue correspondence** follows PDBe residue-level SIFTS mappings. FlexRes uses ungapped polymer-label spans for older entries and sequence alignment to fill gaps between anchors. Ambiguous positions are excluded. Missing atoms are never imputed, and `skipped_residues.csv` records omitted residue measurements. [PDBe residue-level SIFTS mappings](https://www.ebi.ac.uk/pdbe/news/sifts-data-now-included-pdbe-mmcif-files)
- **Mutations** relative to the canonical UniProt sequence are excluded by default. Pass `--include-mutations` to compare residues where both structures share the same substituted amino acid.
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

## Optional AlphaFold Fallback

```bash
flexres analyse --pdb 8C1D --chain A --all-residues --output results/8C1D_AF \
  --alphafold-fallback --alphafold-threshold 2 --combined-ranking
```

When experimental structures are scarce, `--alphafold-fallback` supplements the ensemble in two stages.

1. **Sequence discovery.** Count additional distinct experimental PDB entries with at least one chain passing whole-chain alignment and the global RMSD cutoff. Pocket selection and backbone masking do not affect this count. If the count is at or below `--alphafold-threshold` (default **2**), FlexRes queries RCSB’s MMseqs2 service for reference sequences of at least 25 residues, using a 90% local identity cutoff. Hits undergo the same accession, mapping, and alignment checks. [RCSB Search API](https://search.rcsb.org/)
2. **AlphaFold DB retrieval.** If the count remains at or below the threshold, FlexRes queries AlphaFold DB for existing full-length **AF2 monomer** ModelCIFs. It excludes fragment predictions and performs no local inference. Automatic retrieval currently supports AF2 only. [AlphaFold DB downloads](https://alphafold.ebi.ac.uk/download) · [AlphaFold DB FAQ](https://alphafold.ebi.ac.uk/faq)

Predicted models use the same alignment backend, global RMSD cutoff, and side-chain metric. Results are written separately to `predicted_residue_comparisons.csv` with provider metadata and per-residue Cα pLDDT where available. The `--combined-ranking` option adds a merged, source-labelled ranking.

> A predicted model is a single structural hypothesis. Model error, uncertain side-chain placement, and missing binding partners can all cause displacement. High pLDDT alone cannot establish experimentally validated flexibility.

---

## Outputs

FlexRes reports measurements for interpreting residue variability. Use `--output-format` to select CSV, JSON, or both (default).

| File | Description |
|---|---|
| `residue_comparisons.csv` | Per-residue experimental observations, sorted by descending side-chain RMSD. |
| `residue_summary.csv` | Per-residue summary with one column per comparison PDB/chain plus mean, SD, maximum, and 90th percentile. Sorted by descending maximum side-chain RMSD. |
| `residue_summary_masked.csv` | Filtered experimental ranking when `--backbone-mask-cutoff` is enabled. |
| `backbone_rearranged_regions.csv` | Contiguous masked UniProt positions per chain and model when masking is enabled. |
| `predicted_residue_comparisons.csv` | AF2 observations with provider metadata and pLDDT. Written when `--alphafold-fallback` is enabled, with headers only if there are no predicted observations. |
| `combined_residue_comparisons.csv` | Merged experimental and predicted ranking when `--combined-ranking` is enabled. |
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
