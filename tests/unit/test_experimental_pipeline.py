import csv
import shutil
from unittest.mock import Mock

import pytest

from flexres.api.rcsb import RCSBClient
from flexres.api.sifts import SIFTSClient
from flexres.api.uniprot import UniProtClient
from flexres.cache.manager import CacheManager
from flexres.models import AnalysisSettings, ComparisonTarget
from flexres.pipeline import run_analysis


def structure(path, sequence="AAAAAA", chains=("A",), models=1, observed=5):
    # Position six is deposited but has no coordinates.
    fields = ("group_PDB id type_symbol label_atom_id label_alt_id label_comp_id "
              "label_asym_id label_entity_id label_seq_id pdbx_PDB_ins_code "
              "Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id "
              "auth_asym_id pdbx_PDB_model_num").split()
    lines = ["data_test", "_entry.id test", "_entity_poly.entity_id 1",
             "_entity_poly.type 'polypeptide(L)'", f"_entity_poly.pdbx_seq_one_letter_code_can {sequence}",
             "loop_", *["_atom_site." + field for field in fields]]
    for model in range(1, models + 1):
        for chain in chains:
            for i in range(1, observed + 1):
                for j, atom in enumerate(("N", "CA", "C", "O", "CB")):
                    residue = "VAL" if sequence[i-1:i] == "V" else "ALA"
                    lines.append(f"ATOM {len(lines)} {atom[0]} {atom} . {residue} {chain} 1 {i} ? "
                                 f"{i*3+j/3} {i%2+j/4} {i%3} 1 89 {i} {chain} {model}")
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.mark.parametrize("entries", [0, 1, 2, 3])
def test_experimental_entries_and_chains(entries, tmp_path, monkeypatch):
    cache = CacheManager(tmp_path / "cache")
    ref = structure(cache.structure_path("REF1"))
    targets = []
    for n in range(entries):
        pdb = f"EXP{n}"
        structure(cache.structure_path(pdb), sequence="AAVAAA", chains=("A", "B"), models=2)
        targets.extend(ComparisonTarget(pdb_id=pdb, chain_id=c) for c in ("A", "B"))
    for pdb, sequence in [("CHIM", "AAAAAV"), ("OTHR", "AAAAA")]:
        structure(cache.structure_path(pdb), sequence)
        targets.append(ComparisonTarget(pdb_id=pdb, chain_id="A"))
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: targets.copy())
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions", lambda self, pdb, *a, **kw: {"P1","P2"} if pdb == "CHIM" else {"P2"} if pdb == "OTHR" else {"P1"})
    monkeypatch.setattr(SIFTSClient, "polymer_position_map",
                        lambda *a, **kw: {i: i for i in range(1, 7)})
    monkeypatch.setattr(UniProtClient, "canonical_sequence", lambda *a, **kw: "AAAAAA")
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root,
                          output_dir=tmp_path, all_residues=True, alignment_backend="kabsch"))
    assert ref.exists()
    assert result["comparison_summary"]["eligible_additional_experimental_entries"] == entries
    exp = result["residue_comparisons"]
    assert len(exp) == entries * 2 * 4
    assert all(r["structure_source"] == "experimental" for r in exp)
    for report in result["sequence_reports"]:
        assert report["structure_source"] == "experimental"
        assert report["model"] == 1
        assert report["mutated_positions"] == ["A3V"]
        assert report["sequence_identity"] == pytest.approx(5/6)
    assert all(row["uniprot_residue_number"] != 3 for row in exp)


def test_mmseqs_service_discovers_author_chains_and_caches(tmp_path, monkeypatch):
    client = RCSBClient(CacheManager(tmp_path))
    post = Mock(return_value=Mock(status_code=200, json=lambda: {"result_set": [{"identifier": "1ABC_1"}]}))
    monkeypatch.setattr(client, "_post_json", post)
    monkeypatch.setattr(client, "polymer_entity_metadata", lambda *args, force=False: {
        "rcsb_polymer_entity_container_identifiers": {"asym_ids": ["X", "Y"], "auth_asym_ids": ["B", "C"]}})
    for _ in range(2):
        assert [t.chain_id for t in client.search_sequence("A" * 30)] == ["B", "C"]
    post.assert_called_once()
    query = post.call_args.args[1]
    assert query["query"]["service"] == "sequence"
    assert query["request_options"]["results_content_type"] == ["experimental"]


def test_modelcif_numbered_sequence(tmp_path):
    from flexres.structures.parser import polymer_sequences

    path = structure(tmp_path / "model.cif")
    source = path.read_text().replace("_entity_poly.pdbx_seq_one_letter_code_can AAAAAA",
        "loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n"
        + "\n".join(f"1 {i} ALA" for i in range(1, 7)))
    path.write_text(source)
    assert polymer_sequences(path) == {"A": "AAAAAA"}
    path.write_text(source.replace("1 3 ALA", "1 8 ALA"))
    assert polymer_sequences(path) == {}


def test_mmseqs_hits_are_verified(tmp_path, monkeypatch):
    cache = CacheManager(tmp_path / "cache")
    sequence = "A" * 30
    for pdb, seq in [("REF1", sequence), ("HIT1", sequence), ("HIT2", sequence[:-1] + "V")]:
        structure(cache.structure_path(pdb), seq)
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: [])
    hits = [ComparisonTarget(pdb_id=pdb, chain_id="A") for pdb in ("HIT1", "HIT2")]
    monkeypatch.setattr(RCSBClient, "search_sequence", lambda *a, **kw: hits)
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions", lambda self, pdb, *a, **kw: {"P1","P2"} if pdb == "CHIM" else {"P2"} if pdb == "OTHR" else {"P1"})
    monkeypatch.setattr(SIFTSClient, "polymer_position_map",
                        lambda *a, **kw: {i: i for i in range(1, 6)})
    monkeypatch.setattr(UniProtClient, "canonical_sequence", lambda *a, **kw: sequence)
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root,
                          output_dir=tmp_path, all_residues=True, alignment_backend="kabsch",
                          mmseqs_threshold=0))
    assert {r["comparison_pdb_id"] for r in result["residue_comparisons"]} == {"HIT1", "HIT2"}
    assert result["comparison_summary"]["eligible_additional_experimental_entries"] == 2
    variant = next(r for r in result["sequence_reports"] if r["pdb_id"] == "HIT2")
    assert variant["sequence_identity"] == 1.0  # Unanchored terminal substitution lacks a reliable placement.


@pytest.mark.parametrize("backend", ["pymol", "biopython", "kabsch"])
def test_truncated_reference_maps_variant_by_position(tmp_path, monkeypatch, backend):
    if backend == "pymol" and not shutil.which("pymol"):
        pytest.skip("PyMOL executable unavailable")
    cache = CacheManager(tmp_path / "cache")
    structure(cache.structure_path("REF1"), sequence="AAAAA")
    mobile = structure(cache.structure_path("EXP1"), sequence="AAVAAA")
    # Deliberately shift author numbering and give the mutation an insertion code.
    lines = mobile.read_text().splitlines()
    for index, line in enumerate(lines):
        if line.startswith("ATOM"):
            atoms = line.split()
            atoms[15] = str(int(atoms[15]) + 100)
            if atoms[8] == "3":
                atoms[9] = "B"
            lines[index] = " ".join(atoms)
    # A non-polymer calcium ion, same author chain.
    lines.append("HETATM 999 Ca CA . CA Z 2 . ? 800 800 800 1 90 999 A 1")
    mobile.write_text("\n".join(lines) + "\n")
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: [ComparisonTarget(pdb_id="EXP1", chain_id="A")])
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions", lambda *a, **kw: {"P1"})
    monkeypatch.setattr(SIFTSClient, "polymer_position_map", lambda *a, **kw: {1: 1, 5: 5})
    monkeypatch.setattr(UniProtClient, "canonical_sequence", lambda *a, **kw: "AAAAAA")
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root,
        output_dir=tmp_path, all_residues=True, alignment_backend=backend, exclude_mutations=False))
    assert result["comparison_summary"]["eligible_additional_experimental_entries"] == 1
    exp = result["residue_comparisons"]
    assert {r["uniprot_residue_number"] for r in exp} == {1, 2, 4, 5}
    assert all(r["comparison_residue_number"] == r["uniprot_residue_number"] + 100 for r in exp)
    assert all(r["aligned_ca_count"] == 4 for r in exp)
    assert any(r["reason"] == "comparison_sequence_mismatch_mutation" and r["uniprot_residue_number"] == 3
               for r in result["skipped_residues"])


def test_masked_rankings_and_global_filter(tmp_path, monkeypatch):
    cache = CacheManager(tmp_path / "cache")
    structure(cache.structure_path("REF1"))
    path = structure(cache.structure_path("EXP1"), chains=("A", "B"))
    lines = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if line.startswith("ATOM") and fields[6] == "A":
            if fields[8] in {"2", "3"} and fields[3] in {"O", "CB"}:
                fields[12] = str(float(fields[12]) + 5)
            if fields[8] == "5" and fields[3] == "CA":
                fields[10] = str(float(fields[10]) + 0.1)
            line = " ".join(fields)
        lines.append(line)
    path.write_text("\n".join(lines) + "\n")
    targets = [ComparisonTarget(pdb_id="EXP1", chain_id=c) for c in "AB"]
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *args, **kw: targets.copy())
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions", lambda *args, **kw: {"P1"})
    monkeypatch.setattr(SIFTSClient, "polymer_position_map", lambda *args, **kw: {i: i for i in range(1, 7)})
    monkeypatch.setattr(UniProtClient, "canonical_sequence", lambda *args, **kw: "AAAAAA")

    def run(folder, **settings):
        return run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root,
            output_dir=tmp_path / folder, all_residues=True,
            alignment_backend="pymol" if shutil.which("pymol") else "kabsch", **settings))

    baseline = run("default")
    assert not (tmp_path / "default/backbone_rearranged_regions.csv").exists()
    assert not (tmp_path / "default/residue_summary_masked.csv").exists()
    assert "residue_summary_masked" not in baseline
    result = run("mask", backbone_mask_cutoff=2.0)
    assert result["residue_summary"] == baseline["residue_summary"]
    assert all(r["sequence_identical"] for r in result["residue_comparisons"])
    assert len(result["residue_comparisons"]) == 10
    with (tmp_path / "mask/residue_comparisons.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert [(r["comparison_chain"], int(r["uniprot_residue_number"])) for r in rows
            if r["backbone_masked"] == "True"] == [
                (r["comparison_chain"], r["uniprot_residue_number"]) for r in result["residue_comparisons"]
                if r["backbone_masked"]]
    region, = result["backbone_rearranged_regions"]
    assert (region["chain_id"], region["region_start"], region["region_end"]) == ("A", 2, 3)
    counts = {r["uniprot_residue_number"]: r["comparison_count"] for r in result["residue_summary_masked"]}
    assert counts == {1: 2, 2: 1, 3: 1, 4: 2, 5: 2}
    rejected = run("strict_global", alignment_rmsd_cutoff=0.001, backbone_mask_cutoff=2.0)
    assert [s["chain"] for s in rejected["skipped_comparisons"] if s["reason"] == "poor_global_alignment"] == ["A"]
    assert {r["comparison_chain"] for r in rejected["residue_comparisons"]} == {"B"}
    assert rejected["backbone_rearranged_regions"] == []


def mock_chain_mapping(monkeypatch, sequence):
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions", lambda *a, **kw: {"P1"})
    monkeypatch.setattr(SIFTSClient, "polymer_position_map",
                        lambda *a, **kw: {i: i for i in range(1, len(sequence) + 1)})
    monkeypatch.setattr(UniProtClient, "canonical_sequence", lambda *a, **kw: sequence)


@pytest.mark.parametrize("include", [True, False])
def test_reference_entry_from_both_searches(tmp_path, monkeypatch, include):
    cache = CacheManager(tmp_path / "cache")
    sequence = "A" * 30
    structure(cache.structure_path("REF1"), sequence, chains=("A", "B", "C"))
    structure(cache.structure_path("EXP1"), sequence)
    mock_chain_mapping(monkeypatch, sequence)
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: [
        ComparisonTarget(pdb_id="REF1", chain_id="B"), ComparisonTarget(pdb_id="EXP1", chain_id="A")])
    monkeypatch.setattr(RCSBClient, "search_sequence", lambda *a, **kw: [ComparisonTarget(pdb_id="REF1", chain_id="C")])
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root, output_dir=tmp_path,
        all_residues=True, alignment_backend="kabsch", mmseqs_threshold=2, include_reference_entry=include))
    ids = {(r["comparison_pdb_id"], r["comparison_chain"]) for r in result["residue_comparisons"]}
    expected = {("EXP1", "A")}
    if include:
        expected.update({("REF1", "B"), ("REF1", "C")})
    assert ids == expected
    assert result["comparison_summary"]["eligible_additional_experimental_entries"] == 1


@pytest.mark.parametrize("backend", ["pymol", "biopython", "kabsch"])
def test_cutoff_uses_all_pairs_after_final_fit(tmp_path, monkeypatch, backend):
    if backend == "pymol" and not shutil.which("pymol"):
        pytest.skip("PyMOL executable unavailable")
    sequence = "A" * 100
    cache = CacheManager(tmp_path / "cache")
    structure(cache.structure_path("REF1"), sequence, observed=100)
    path = structure(cache.structure_path("EXP1"), sequence, observed=100)
    lines = []
    for line in path.read_text().splitlines():
        if line.startswith("ATOM"):
            fields = line.split()
            # All coordinates translate; five residues also move 20 angstroms relative to the core.
            fields[10] = str(float(fields[10]) + 10 + (20 if int(fields[8]) > 95 else 0))
            line = " ".join(fields)
        lines.append(line)
    path.write_text("\n".join(lines) + "\n")
    mock_chain_mapping(monkeypatch, sequence)
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: [ComparisonTarget(pdb_id="EXP1", chain_id="A")])
    settings = AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root, output_dir=tmp_path,
                                all_residues=True, alignment_backend=backend, alignment_rmsd_cutoff=10)
    result = run_analysis(settings)
    alignment, = result["alignments"]
    rows = result["residue_comparisons"]
    assert len(rows) == alignment["paired_ca_count"] == 100
    measured = (sum(row["ca_displacement_angstrom"] ** 2 for row in rows) / len(rows)) ** 0.5
    assert alignment["global_ca_rmsd_angstrom"] == pytest.approx(measured, abs=0.001)
    assert alignment["fit_ca_fraction"] == alignment["aligned_ca_count"] / 100
    if backend != "kabsch":
        assert alignment["aligned_ca_count"] < 100
        assert alignment["alignment_rmsd_after_outlier_rejection"] < 0.01
    result = run_analysis(settings.model_copy(update={"alignment_rmsd_cutoff": 3.0}))
    assert not result["residue_comparisons"]
    assert any(s["reason"] == "poor_global_alignment" for s in result["skipped_comparisons"])


def test_failed_alignments_excluded_from_eligible_entries(tmp_path, monkeypatch):
    cache = CacheManager(tmp_path / "cache")
    for pdb in ("REF1", "GOOD", "POOR", "TINY"):
        path = structure(cache.structure_path(pdb), observed=2 if pdb == "TINY" else 5)
        if pdb == "POOR":
            lines = []
            for line in path.read_text().splitlines():
                if line.startswith("ATOM") and line.split()[8] == "5":
                    fields = line.split()
                    fields[10] = str(float(fields[10]) + 30)
                    line = " ".join(fields)
                lines.append(line)
            path.write_text("\n".join(lines))
    mock_chain_mapping(monkeypatch, "AAAAAA")
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: [
        ComparisonTarget(pdb_id=p, chain_id="A") for p in ("POOR", "GOOD", "TINY")])
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root, output_dir=tmp_path,
        all_residues=True, alignment_backend="kabsch"))
    assert result["comparison_summary"]["eligible_additional_experimental_entries"] == 1
    reasons = {s["pdb_id"]: s["reason"] for s in result["skipped_comparisons"]}
    assert reasons["POOR"] == "poor_global_alignment"
    assert reasons["TINY"] == "underdetermined_alignment"


def test_terminal_oxygens_and_free_amino_acid_ligands(tmp_path):
    from flexres.structures.parser import parse_chain_observation, find_ligand_heavy_atoms
    from flexres.exceptions import LigandNotFoundError

    path = structure(tmp_path / "test.cif")
    text = path.read_text().replace("_entry.id test", """_entry.id test
loop_
_entity.id
_entity.type
1 polymer
2 non-polymer
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
X 2
Y 2""")
    lines = [line.replace("ALA", "GLY") if line.startswith("ATOM") and line.split()[8] == "5"
             else line for line in text.splitlines()
             if not (line.startswith("ATOM") and line.split()[8] == "5" and line.split()[3] == "CB")]
    for atom in ("OXT", "OT1", "OT2"):
        lines.append(f"ATOM {len(lines)} O {atom} . GLY A 1 5 ? 4 5 6 1 20 5 A 1")
    for asym, icode, x in [("X", "?", 4), ("Y", "A", 8)]:
        for element, atom in [("C", "CA"), ("D", "D1"), ("H", "H1"), ("Hg", "HG"), ("Hf", "HF"), ("Ho", "HO")]:
            lines.append(f"HETATM {len(lines)} {element} {atom} . GLU {asym} 2 . {icode} {x} 2 3 1 20 401 A 1")
    path.write_text("\n".join(lines) + "\n")
    obs = parse_chain_observation(path, "TEST", "A", "P1", {(5, ""): ("P1", 5)})
    assert obs.residues[5].side_chain_heavy_atoms == {}
    assert len(obs.residues[5].all_heavy_atoms) == 7
    assert find_ligand_heavy_atoms(path, "A", "GLU", 401) == [[4, 2, 3]] * 4
    assert find_ligand_heavy_atoms(path, "A", "GLU", 401, "A") == [[8, 2, 3]] * 4
    with pytest.raises(LigandNotFoundError):
        find_ligand_heavy_atoms(path, "A", "ALA", 1)


def test_pymol_missing_selection_keys_and_modified_polymer(tmp_path):
    if not shutil.which("pymol"):
        pytest.skip("PyMOL executable unavailable")
    from flexres.analysis.alignment import align_chain_pymol
    from flexres.exceptions import UnderdeterminedAlignmentError
    from flexres.structures.parser import read_structure

    path = structure(tmp_path / "test.cif")
    lines = [line.replace("ATOM", "HETATM", 1).replace("ALA", "MSE")
             if line.startswith("ATOM") and line.split()[8] == "3" else line for line in path.read_text().splitlines()]
    lines.append("HETATM 999 Ca CA . CA X 2 . ? 100 2 3 1 90 401 A 1")
    lines.append("HETATM 1000 C CA . LIG Y 3 . ? 400 2 3 1 90 402 A 1")
    path.write_text("\n".join(lines) + "\n")
    model, alignment = align_chain_pymol(path, path, "A", "A", read_structure,
        fit_residues=(["1", "404", "2", "3", "4", "5", "401", "402"], ["1", "2", "405", "3", "4", "5", "401", "402"]))
    assert alignment.paired_ca_count == 4
    assert alignment.global_ca_rmsd_angstrom == pytest.approx(0, abs=1e-5)
    assert "MSE" in {res.name for res in model[0]["A"]}
    assert not {"CA", "LIG"}.intersection(res.name for res in model[0]["A"])
    with pytest.raises(UnderdeterminedAlignmentError):
        align_chain_pymol(path, path, "A", "A", read_structure, fit_residues=(["401", "1", "2"], ["401", "1", "2"]))
    tiny = structure(tmp_path / "tiny.cif", observed=2)
    with pytest.raises(UnderdeterminedAlignmentError):
        align_chain_pymol(tiny, tiny, "A", "A", read_structure)


@pytest.mark.parametrize("extension,backend", [("pdb", "kabsch"), ("cif", "biopython"), ("pdb", "pymol")])
def test_local_reference_ligand_and_exclusions(tmp_path, monkeypatch, extension, backend):
    import json

    import gemmi
    from typer.testing import CliRunner
    from flexres.cli import app

    if backend == "pymol" and not shutil.which("pymol"):
        pytest.skip("PyMOL executable unavailable")
    cache = CacheManager(tmp_path / "cache")
    sequence = "A" * 30
    local = structure(tmp_path / "local.cif", sequence, observed=30)
    with local.open("a") as stream:
        # The far copy's hydrogen overlaps residue 1; only its carbon counts.
        stream.write("HETATM 601 C C1 . T4O X 2 . ? 200 0 0 1 20 401 X 1\n")
        stream.write("HETATM 602 H H1 . T4O X 2 . ? 3 1 1 1 20 401 X 1\n")
        stream.write("HETATM 603 C C1 . T4O Y 3 . ? 30 0 1 1 20 402 Y 1\n")
        stream.write("HETATM 604 H H1 . T4O Y 3 . ? 3 1 1 1 20 402 Y 1\n")
    if extension == "pdb":
        pdb = local.with_suffix(".pdb")
        gemmi.read_structure(str(local)).write_pdb(str(pdb))
        local = pdb

    structure(cache.structure_path("GOOD"), sequence, observed=30)
    def targets(ids):
        return [ComparisonTarget(pdb_id=pdb, chain_id="A") for pdb in ids]
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: targets(["BAD1", "GOOD", "BAD2"]))
    monkeypatch.setattr(RCSBClient, "search_sequence", lambda *a, **kw: targets(["BAD3", "BAD2"]))
    calls = []
    def download(self, pdb, **kwargs):
        calls.append(pdb)
        return self.cache.structure_path(pdb)
    monkeypatch.setattr(RCSBClient, "download_mmcif", download)
    mock_chain_mapping(monkeypatch, sequence)
    output = tmp_path / "results"
    run = CliRunner().invoke(app, ["analyse", "--input", str(local), "--uniprot", "P1",
        "--chain", "A", "--ligand", "t4o", "--alignment-backend", backend, "--cache-dir", str(cache.root),
        "--output", str(output), "--mmseqs-threshold", "2", "--exclude-pdb", "bad1,Bad2", "--exclude-pdb", "bad3"])
    assert run.exit_code == 0, run.output
    result = json.loads((output / "analysis.json").read_text())
    assert calls == ["GOOD"]
    assert result["pocket"]["residues"] == [8, 9, 10, 11]
    assert {r["uniprot_residue_number"] for r in result["residue_comparisons"]} == {8, 9, 10, 11}
    assert "Selected ligand T4O chain Y residue 402" in (output / "flexres.log").read_text()


@pytest.mark.parametrize("backend", ["kabsch", "biopython", "pymol"])
def test_binding_site_fit_distal_shift_and_alignment_shell(tmp_path, monkeypatch, backend):
    if backend == "pymol" and not shutil.which("pymol"):
        pytest.skip("PyMOL executable unavailable")
    sequence = "A" * 32
    cache = CacheManager(tmp_path / "cache")
    anchors = [(2, 0, 1), (-2, 1, 0), (0, 2, -1), (1, -2, 1), (-2, -1, -1),
               (6, 0, 0), (0, 6, 0), (0, 0, 7)]
    for pdb in ("REF1", "HING", "TINY"):
        path = structure(cache.structure_path(pdb), sequence, observed=4 if pdb == "TINY" else 32)
        lines = []
        for line in path.read_text().splitlines():
            fields = line.split()
            if line.startswith("ATOM"):
                pos = int(fields[8])
                x, y, z = anchors[pos-1] if pos <= 8 else (pos + 10, pos % 4, pos % 5)
                offsets = {"N": (0, 0, 0), "CA": (0.4, 0, 0), "C": (0.4, 0.6, 0),
                           "O": (0.4, 0.6, 0.4), "CB": (0.3, 0.4, -0.6)}
                dx, dy, dz = offsets[fields[3]]
                x, y, z = x + dx, y + dy, z + dz
                if pdb != "REF1":
                    # One mobile shell residue plus a translated distal domain.
                    x += 12 if pos >= 8 else 0
                    x, y, z = -y + 3, x + 5, z - 2
                fields[10:13] = map(str, (x, y, z))
                line = " ".join(fields)
            lines.append(line)
        if pdb == "REF1":
            lines.append("HETATM 999 C C1 . LIG Z 2 . ? 0 0 0 1 20 401 Z 1")
        path.write_text("\n".join(lines) + "\n")
    mock_chain_mapping(monkeypatch, sequence)
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *args, **kw: [
        ComparisonTarget(pdb_id=pdb, chain_id="A") for pdb in ("HING", "TINY")])
    settings = AnalysisSettings(pdb_id="REF1", chain_id="A", ligand="LIG", cache_dir=cache.root,
        output_dir=tmp_path / "global", alignment_scope="global", alignment_backend=backend, alignment_rmsd_cutoff=20)
    whole = run_analysis(settings)
    local = run_analysis(settings.model_copy(update={"alignment_scope": "pocket", "alignment_radius": 8.0,
                                                      "output_dir": tmp_path / "pocket"}))
    rows = local["residue_comparisons"]
    assert {r["comparison_pdb_id"] for r in rows} == {"HING"}
    assert {r["uniprot_residue_number"] for r in rows} == {1, 2, 3, 4, 5}
    for metric in ("backbone_rmsd_angstrom", "side_chain_rmsd_angstrom"):
        assert max(r[metric] for r in rows) < 0.002
        assert min(r[metric] for r in whole["residue_comparisons"] if r["comparison_pdb_id"] == "HING") > 2
    fit, = local["alignments"]
    assert fit["aligned_atom_count_before_outlier_rejection"] == 32
    assert fit["aligned_atom_count_after_outlier_rejection"] == 28
    assert fit["alignment_cycles"] >= 1
    log = (tmp_path / "pocket" / "flexres.log").read_text()
    assert "Skipping TINY chain A" in log and "matched 4 pocket residues" in log
    assert "alignment_scope=pocket alignment_radius=8" in log

    if backend == "kabsch":
        default = run_analysis(settings.model_copy(update={"alignment_scope": "pocket", "output_dir": tmp_path / "default"}))
        assert default["settings"]["alignment_radius"] == 8
        assert default["alignments"][0]["aligned_atom_count_before_outlier_rejection"] == 32


@pytest.mark.parametrize("include,cutoff,mutations,reason", [
    (False, 0.85, False, "uniprot_accession_mismatch"),
    (True, 0.85, False, None),
    (True, 0.85, True, None),
    (True, 0.99, False, "low_sequence_identity"),
])
def test_cross_accession_pocket_comparisons(tmp_path, monkeypatch, include, cutoff, mutations, reason):
    cache = CacheManager(tmp_path / "cache")
    sequence = "VAVVAAVAAAVVAVVVAVAAAVVAVAAVVAAAVA"
    ref = structure(cache.structure_path("REF1"), sequence, observed=len(sequence))
    with ref.open("a") as f:
        for index, x in enumerate((27, 30, 33, 36)):
            f.write(f"HETATM {900+index} C C{index} . LIG Z 2 . ? {x} 1 1 1 20 401 Z 1\n")
    # The homolog lacks the first three residues and substitutes reference position 10.
    variant = sequence[3:9] + "V" + sequence[10:]
    structure(cache.structure_path("HOMO"), variant, observed=len(variant))
    mock_chain_mapping(monkeypatch, sequence)
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions",
                        lambda self, pdb, *args, **kw: {"P2"} if pdb == "HOMO" else {"P1"})
    def anchors(self, pdb, *args, **kw):
        assert pdb == "REF1"
        return {i: i for i in range(1, len(sequence) + 1)}
    monkeypatch.setattr(SIFTSClient, "polymer_position_map", anchors)
    hit = ComparisonTarget(pdb_id="HOMO", chain_id="A")
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: [] if include else [hit])
    search = Mock(return_value=[hit, hit, ComparisonTarget(pdb_id="OMIT", chain_id="A")])
    monkeypatch.setattr(RCSBClient, "search_sequence", search)
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", ligand="LIG",
        output_dir=tmp_path, cache_dir=cache.root, alignment_backend="kabsch", exclude_pdb={"OMIT"},
        include_homologs=include, homolog_min_identity=cutoff, exclude_mutations=not mutations))
    if include:
        search.assert_called_once_with(sequence, force=False, identity_cutoff=cutoff)
        report, = result["sequence_reports"]
        assert report["structure_source"] == "experimental_homolog"
        assert report["sequence_identity"] == pytest.approx(1 - 1 / len(variant))
        assert report["mutated_positions"] == ["A10V"]
    else:
        search.assert_not_called()
    if reason:
        skip, = result["skipped_comparisons"]
        assert skip["reason"] == reason
        assert result["residue_comparisons"] == []
    else:
        rows = result["residue_comparisons"]
        assert rows and all(r["structure_source"] == "experimental_homolog" for r in rows)
        assert all(r["uniprot_residue_number"] == r["comparison_residue_number"] + 3 for r in rows)
        assert (10 in {r["uniprot_residue_number"] for r in rows}) == mutations
        assert "accessions: P2" in (tmp_path / "flexres.log").read_text()
