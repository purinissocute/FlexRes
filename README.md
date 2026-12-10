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

FlexRes identifies the reference protein by UniProt accession. Each experimental chain must map unambiguously to that accession. Tagged and truncated constructs and point mutants can contribute observations. Ligands, cofactors, and waters are excluded from protein matching and fitting. Ligand coordinates are used for the user-selected reference pocket.

Residue correspondence follows PDBe residue-level SIFTS cross-references. For older records with only segment mappings, FlexRes uses ungapped spans in polymer-label numbering. Gaps are filled by aligning the deposited protein sequence to UniProt between known anchors. Ambiguous placements are omitted. Author residue numbers and insertion codes locate atoms within each structure. Residues with different amino acids or without reliable corresponding coordinates are skipped individually. By default, mapped canonical-UniProt substitutions are also excluded. With `--include-mutations`, the same substituted amino acid in both structures can be compared. [PDBe SIFTS documentation](https://www.ebi.ac.uk/pdbe/news/sifts-data-now-included-pdbe-mmcif-files)

In pocket mode, the reference ligand is selected by ligand residue name, ligand chain, and ligand residue number. The reference pocket is every amino-acid residue in the selected reference chain with at least one protein heavy atom within the selected radius of any ligand heavy atom. The default pocket radius is 5 angstroms. A blank insertion code selects the unlettered residue; use `--ligand-insertion-code A` to select an A insertion. Free amino acids can serve as pocket ligands. Element assignments distinguish hydrogen isotopes from heavy atoms such as mercury. Hydrogens are ignored. The resulting UniProt residue set is analysed across all comparison chains, even when the comparison structure lacks the ligand.

For docking-oriented use, select the ligand that defines the binding site or fragment elaboration site you care about. For example, in the Aurora-A 8C1D fragment series, `T2F` chain A residue 401 captures the pocket where R179 and Y199 move; using ADP instead analyses the nucleotide site and can hide that signal.

For each comparison chain and model, the comparison chain is globally aligned to the reference chain. Metrics are then calculated from the aligned comparison coordinates:

- `ca_displacement_angstrom`: Euclidean distance between corresponding C-alpha atoms after global alignment. This is the per-residue CA-only RMSD value.
- `backbone_rmsd_angstrom`: RMSD over N, CA, C, and O without a second residue-level superposition.
- `side_chain_rmsd_angstrom`: RMSD over corresponding side-chain heavy atoms without a second residue-level superposition. This is the primary ranked metric. Terminal backbone oxygens (OXT, OT1 and OT2) are excluded from side-chain measurements.

Chain fitting requires at least three non-collinear Cα pairs in both structures, including the final retained set after refinement. A geometrically insufficient fit is recorded as `underdetermined_alignment`. Biopython stops refinement at the last valid fit if pruning would leave fewer than three non-collinear pairs. The global cutoff still evaluates all paired Cα atoms. Pocket radii, global alignment cutoffs and backbone mask cutoffs must be finite and nonnegative.

All three backends apply `--alignment-rmsd-cutoff` to the RMSD of **all reliably paired, amino-acid-matched Cα atoms after the final chain transform**, including atoms omitted during fit refinement. This score covers the whole mapped overlap, including in pocket mode. Values above the cutoff (default 3.0 Å) exclude the comparison and are reported in `skipped_comparisons.csv`. The backends can produce different transforms.

`paired_ca_count` gives the number of pairs scored, `aligned_ca_count` gives the number used in the final fit, and `fit_ca_fraction` is their ratio (fitted / scored). For refined fits, the alignment record in `analysis.json` also gives the retained-pair RMSD. Earlier versions applied the retained-pair RMSD to the cutoff for Biopython and PyMOL, which could admit chains with large displacements outside the fitted core.

Missing residues or atoms are not imputed and are not assigned zero. They are reported in `skipped_residues.csv`.

Multiple mapped chains from the same PDB entry are reported separately because they are separate experimental observations. The default `--include-reference-entry` allows other eligible chains of the reference PDB entry. The reference chain itself is skipped. `--exclude-reference-entry` removes every chain of that entry from both UniProt and MMseqs2 discovery. Only coordinate model 1 is analysed for each chain.

## Optional AlphaFold fallback

```bash
flexres analyse --pdb 8C1D --chain A --all-residues --output results/8C1D_AF \
  --alphafold-fallback --alphafold-threshold 2 --combined-ranking
```

The fallback is opt-in. The threshold counts **additional distinct experimental PDB entries** with at least one chain that aligns successfully and passes the whole-chain RMSD cutoff, before pocket or residue-level masking. Multiple chains in one entry count once and are compared independently. When initially at or below the threshold, FlexRes also searches experimental entities with the RCSB MMseqs2 service for query sequences of at least 25 residues. The sequence search uses a 90% local identity discovery cutoff. Hits must independently satisfy the same accession and residue mapping checks. No local sequence-search installation is required. [RCSB Search API](https://search.rcsb.org/)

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

## Residue-level backbone masking

The default global side-chain RMSD measures corresponding heavy atoms after fitting the comparison chain. Both global and backbone-relative scores allow chemically equivalent label swaps in Arg, Asp, Glu, Leu, Val, Phe and Tyr. The two aromatic ring branches swap together. For partial side chains, atom coverage is maximized before RMSD is minimized. A label swap alone gives zero displacement for identical geometry; earlier same-name global scores can therefore rank some residues higher. Translation or rotation of a residue’s backbone can therefore raise its score even when the side chain moves rigidly with it. Two independent options help interpret that displacement.

```bash
flexres analyse --pdb 8C1D --chain A --all-residues --output results/8C1D_masked \
  --alignment-rmsd-cutoff 3.0 --backbone-mask-cutoff 2.0 \
  --backbone-relative-sidechain-rmsd
```

- `--alignment-rmsd-cutoff` applies first to the whole-chain fit. Its default is 3.0 Å.
- `--backbone-mask-cutoff` is disabled by default. For a chain that passes the global cutoff, FlexRes measures RMSD over N, CA, C and O in the globally aligned coordinates. An observation is masked only when its full-precision backbone RMSD **exceeds** the supplied cutoff. Equality passes. Other observations of the same residue and other residues in the chain are evaluated independently.
- `--backbone-relative-sidechain-rmsd` optionally fits each comparison residue’s N, CA and C onto the corresponding reference atoms by a proper rigid-body transform. It applies the transform to that residue’s side-chain heavy atoms. Missing or collinear fit atoms, or no corresponding side-chain atoms, leave the local score empty. This option works with or without masking.

Raw experimental and prediction files retain masked observations. `sidechain_rmsd_global_angstrom` duplicates the original `side_chain_rmsd_angstrom`; the optional local measurement is `sidechain_rmsd_backbone_relative_angstrom`. Status, reason and threshold appear alongside the measurements. With masking enabled, a complete backbone can contribute to a region even when the side chain cannot be scored. Such a row has an empty global side-chain score and is excluded from both rankings.

Use `residue_summary_masked.csv` as the experimental ranking when masking is enabled. It applies the existing global side-chain ranking to the surviving observations. The original `residue_summary.csv` still includes all rankable experimental measurements. `backbone_rearranged_regions.csv` reports consecutive masked UniProt positions separately by comparison structure, chain, model and source. Missing positions and positions at or below the cutoff break a run. In pocket mode only selected pocket residues contribute. JSON output includes the corresponding masked summary and region arrays. These two reports are produced only when a mask cutoff is supplied.

The 2.0 Å cutoff in the example is a user choice. Coordinate uncertainty, global alignment quality and domain motion can all affect the backbone measurement. A mask can also hide genuine coupled backbone and side-chain rearrangements. Inspect the raw global and local scores together, especially for partial side chains and predicted models.
