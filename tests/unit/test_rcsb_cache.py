from unittest.mock import Mock, call

import pytest
import requests

from flexres.api.rcsb import RCSBClient
from flexres.cache.manager import CacheManager


def test_polymer_metadata_cache_and_refresh(tmp_path):
    client = RCSBClient(CacheManager(tmp_path))
    old, new = {"version": 1}, {"version": 2}
    client.session.get = Mock(side_effect=[Mock(json=lambda: old), Mock(json=lambda: new)])
    assert client.polymer_entity_metadata("1abc", "2") == old
    assert client.polymer_entity_metadata("1ABC", "2") == old
    client.session.get.assert_called_once()
    assert client.polymer_entity_metadata("1abc", "2", force=True) == new
    assert client.polymer_entity_metadata("1ABC", "2") == new
    assert client.session.get.call_count == 2


@pytest.mark.parametrize("search,query", [("search_uniprot", "P1"), ("search_sequence", "A" * 30)])
def test_search_skips_failed_and_duplicate_entities(tmp_path, caplog, search, query):
    client = RCSBClient(CacheManager(tmp_path))
    ids = ["1ABC_1", "1abc_1", "1ABC_2", "1ABC_2"]
    client.session.post = Mock(return_value=Mock(json=lambda: {"result_set": [{"identifier": i} for i in ids]}))
    good = {"rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": ["A", "B"]}}
    client.polymer_entity_metadata = fetch = Mock(side_effect=[requests.HTTPError("404 Not Found"), good])
    targets = getattr(client, search)(query, force=True)
    assert [(t.pdb_id, t.entity_id, t.chain_id) for t in targets] == [("1ABC", "2", "A"), ("1ABC", "2", "B")]
    assert fetch.call_args_list == [call("1ABC", "1", force=True), call("1ABC", "2", force=True)]
    assert "1ABC_1" in caplog.text and "404 Not Found" in caplog.text


def test_targets_continues_after_exhausted_http_retries(tmp_path, monkeypatch, caplog):
    client = RCSBClient(CacheManager(tmp_path))
    good = {"rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": ["A"]}}
    client.session.get = Mock(side_effect=[requests.Timeout("metadata timed out")] * 3 + [Mock(json=lambda: good)])
    monkeypatch.setattr("time.sleep", lambda _: None)
    targets = client._targets({"result_set": [{"identifier": "1ABC_1"}, {"identifier": "1ABC_2"}]})
    assert [(t.entity_id, t.chain_id) for t in targets] == [("2", "A")]
    assert "1ABC_1" in caplog.text and "metadata timed out" in caplog.text


def test_sequence_search_caches_by_identity(tmp_path):
    client = RCSBClient(CacheManager(tmp_path))
    client._post_json = Mock(return_value=Mock(status_code=204))
    for cutoff in (0.9, 0.85, 0.9, 0.85):
        assert client.search_sequence("V" * 30, identity_cutoff=cutoff) == []
    cutoffs = [request.args[1]["query"]["parameters"]["identity_cutoff"]
               for request in client._post_json.call_args_list]
    assert cutoffs == [0.9, 0.85]
