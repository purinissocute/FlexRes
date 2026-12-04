from __future__ import annotations

from flexres.api.sifts import SIFTSClient


def test_chain_residue_map_prefers_author_numbering() -> None:
    client = SIFTSClient.__new__(SIFTSClient)
    client.mappings = lambda pdb_id, force=False: {  # type: ignore[method-assign]
        "8c1d": {
            "UniProt": {
                "O14965": {
                    "mappings": [
                        {
                            "chain_id": "A",
                            "struct_asym_id": "A",
                            "unp_start": 126,
                            "start": {"author_residue_number": None, "residue_number": 3},
                            "end": {"author_residue_number": 388, "residue_number": 265},
                        }
                    ]
                }
            }
        }
    }
    mapping = client.chain_residue_map("8C1D", "A")
    assert mapping[(126, "")] == ("O14965", 126)
    assert mapping[(199, "")] == ("O14965", 199)
    assert mapping[(388, "")] == ("O14965", 388)


def test_residue_level_sifts_prefers_label_numbers_and_caches(tmp_path):
    from unittest.mock import Mock
    from flexres.cache.manager import CacheManager

    client = SIFTSClient(CacheManager(tmp_path))
    data = b"""data_test
loop_
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.label_seq_id
_atom_site.pdbx_sifts_xref_db_acc
_atom_site.pdbx_sifts_xref_db_num
X A 1 P1 100
X A 3 P1 109
Y A . . .
loop_
_pdbx_sifts_xref_db.asym_id
_pdbx_sifts_xref_db.seq_id
_pdbx_sifts_xref_db.unp_acc
_pdbx_sifts_xref_db.unp_num
X 2 P1 104
"""
    client.session.get = Mock(return_value=Mock(content=data, status_code=200))
    for _ in range(2):
        assert client.polymer_position_map("TEST", "A", "P1") == {1: 100, 2: 104, 3: 109}
    client.session.get.assert_called_once()
