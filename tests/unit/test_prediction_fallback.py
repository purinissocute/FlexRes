import csv
import shutil
from unittest.mock import Mock

import pytest

from flexres.api.predictions import AlphaFoldDB, Prediction
from flexres.api.rcsb import RCSBClient
from flexres.api.sifts import SIFTSClient
from flexres.api.uniprot import UniProtClient
from flexres.cache.manager import CacheManager
from flexres.models import AnalysisSettings, ComparisonTarget
from flexres.pipeline import run_analysis


def structure(path, sequence="AAAAAA", chains=("A",), models=1):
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
            for i in range(1, 6):
                for j, atom in enumerate(("N", "CA", "C", "O", "CB")):
                    lines.append(f"ATOM {len(lines)} {atom[0]} {atom} . ALA {chain} 1 {i} ? "
                                 f"{i*3+j/3} {i%2+j/4} {i%3} 1 89 {i} {chain} {model}")
    path.write_text("\n".join(lines) + "\n")
    return path


def test_afdb_cache_and_missing(tmp_path, monkeypatch):
    record = dict(toolUsed="AlphaFold Monomer v2.0 pipeline", uniprotAccession="P1",
                  cifUrl="https://example.org/file.cif", sequenceStart=1, sequenceEnd=6,
                  latestVersion=6, modelEntityId="AF-P1-F1")
    get = Mock(side_effect=[Mock(status_code=200, json=lambda: [record, dict(record, toolUsed="other")]),
                            Mock(content=b"data_model"), Mock(status_code=404)])
    monkeypatch.setattr("flexres.api.predictions.requests.get", get)
    db = AlphaFoldDB(CacheManager(tmp_path))
    hit, = db.discover("P1", False)
    assert db.discover("P1", False) == [hit]
    assert db.retrieve(hit, False).read_bytes() == b"data_model"
    assert db.retrieve(hit, False).exists()
    assert db.discover("P2", False) == []
    assert get.call_count == 3


@pytest.mark.parametrize("entries", [0, 1, 2, 3])
def test_fallback_pipeline(entries, tmp_path, monkeypatch):
    cache = CacheManager(tmp_path / "cache")
    ref = structure(cache.structure_path("REF1"))
    targets = []
    for n in range(entries):
        pdb = f"EXP{n}"
        structure(cache.structure_path(pdb), chains=("A", "B"))
        targets.extend(ComparisonTarget(pdb_id=pdb, chain_id=c) for c in ("A", "B"))
    for pdb, sequence in [("SUB1", "AAAAAV"), ("LEN1", "AAAAA"), ("UNK1", "?")]:
        structure(cache.structure_path(pdb), sequence)
        targets.append(ComparisonTarget(pdb_id=pdb, chain_id="A"))
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: targets.copy())
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions", lambda *a, **kw: {"P1"})
    monkeypatch.setattr(SIFTSClient, "chain_residue_map",
                        lambda *a, **kw: {(i, ""): ("P1", i) for i in range(1, 7)})
    monkeypatch.setattr(UniProtClient, "canonical_sequence", lambda *a, **kw: "AAAAAA")
    hit = Prediction("AF-P1-F1-v6", "alphafold2", "AlphaFold DB", "", 1, 6)
    fragment = Prediction("fragment", "alphafold2", "AlphaFold DB", "", 2, 6)
    discover = Mock(return_value=[hit, fragment])
    monkeypatch.setattr(AlphaFoldDB, "discover", discover)
    predicted = structure(tmp_path / "prediction.cif", chains=("A", "B"), models=2)
    monkeypatch.setattr(AlphaFoldDB, "retrieve", lambda *a: predicted)
    backend = "pymol" if entries == 0 and shutil.which("pymol") else "kabsch"
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root,
                          output_dir=tmp_path, all_residues=True, alignment_backend=backend,
                          alphafold_fallback=True, combined_ranking=True))
    assert ref.exists()
    assert result["fallback_activated"] == (entries <= 2)
    assert discover.call_count == int(entries <= 2)
    assert result["comparison_summary"]["eligible_additional_experimental_entries"] == entries
    exp = result["residue_comparisons"]
    assert len(exp) == entries * 2 * 5
    assert all(r["structure_source"] == "experimental" for r in exp)
    rows = result["predicted_residue_comparisons"]
    assert len(rows) == (20 if entries <= 2 else 0), result["skipped_comparisons"]
    for row in rows:
        assert row["structure_source"] == "alphafold2"
        assert row["prediction_provider"] == hit.provider
        assert row["prediction_model_identifier"] == hit.identifier
        assert row["prediction_confidence"] == 89
        assert row["sequence_identical"] and row["sequence_length"] == 6
        assert row["side_chain_rmsd_angstrom"] == pytest.approx(0, abs=0.001)
    if rows:
        assert {(r["comparison_model"], r["comparison_chain"]) for r in rows} == {
            (1, "A"), (1, "B"), (2, "A"), (2, "B")}
    with (tmp_path / "combined_residue_comparisons.csv").open() as f:
        combined = list(csv.DictReader(f))
    assert len(combined) == len(rows) + len(exp)
    assert [r["structure_source"] for r in combined] == [
        r["structure_source"] for r in result["combined_residue_comparisons"]]


def test_mmseqs_service_discovers_author_chains_and_caches(tmp_path, monkeypatch):
    client = RCSBClient(CacheManager(tmp_path))
    post = Mock(return_value=Mock(status_code=200, json=lambda: {"result_set": [{"identifier": "1ABC_1"}]}))
    monkeypatch.setattr(client, "_post_json", post)
    monkeypatch.setattr(client, "polymer_entity_metadata", lambda *args: {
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


def test_mmseqs_hits_are_verified_before_prediction_threshold(tmp_path, monkeypatch):
    cache = CacheManager(tmp_path / "cache")
    sequence = "A" * 30
    for pdb, seq in [("REF1", sequence), ("HIT1", sequence), ("HIT2", sequence[:-1] + "V")]:
        structure(cache.structure_path(pdb), seq)
    monkeypatch.setattr(RCSBClient, "search_uniprot", lambda *a, **kw: [])
    hits = [ComparisonTarget(pdb_id=pdb, chain_id="A") for pdb in ("HIT1", "HIT2")]
    monkeypatch.setattr(RCSBClient, "search_sequence", lambda *a, **kw: hits)
    monkeypatch.setattr(SIFTSClient, "chain_uniprot_accessions", lambda *a, **kw: {"P1"})
    monkeypatch.setattr(SIFTSClient, "chain_residue_map",
                        lambda *a, **kw: {(i, ""): ("P1", i) for i in range(1, 6)})
    monkeypatch.setattr(UniProtClient, "canonical_sequence", lambda *a, **kw: sequence)
    discover = Mock()
    monkeypatch.setattr(AlphaFoldDB, "discover", discover)
    result = run_analysis(AnalysisSettings(pdb_id="REF1", chain_id="A", cache_dir=cache.root,
                          output_dir=tmp_path, all_residues=True, alignment_backend="kabsch",
                          alphafold_fallback=True, alphafold_threshold=0))
    discover.assert_not_called()
    assert {r["comparison_pdb_id"] for r in result["residue_comparisons"]} == {"HIT1"}
    assert any(r["pdb_id"] == "HIT2" and r["reason"] == "sequence_mismatch"
               for r in result["skipped_comparisons"])
