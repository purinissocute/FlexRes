"""RCSB API and file download helpers."""

from __future__ import annotations

from hashlib import sha256
import logging
import re
from pathlib import Path
from typing import Any
from urllib.parse import quote

import requests

from flexres.cache.manager import CacheManager
from flexres.config import RCSB_DATA_API, RCSB_FILES, RCSB_SEARCH_API, USER_AGENT
from flexres.exceptions import StructureDownloadError
from flexres.models import ComparisonTarget
from flexres.api.retry import retry, stop_after_attempt, wait_exponential

PDB_ID_RE = re.compile(r"^[A-Za-z0-9]{4}$")


def validate_pdb_id(pdb_id: str) -> str:
    """Return a normalized PDB ID or raise ValueError."""
    if not PDB_ID_RE.match(pdb_id):
        raise ValueError(f"invalid PDB ID {pdb_id!r}; expected four alphanumeric characters")
    return pdb_id.upper()


class RCSBClient:
    """Small cache-aware RCSB client."""

    def __init__(self, cache: CacheManager, timeout: float = 30.0) -> None:
        self.cache = cache
        self.timeout = timeout
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": USER_AGENT})

    @retry(stop=stop_after_attempt(3), wait=wait_exponential(multiplier=1, min=1, max=8), reraise=True)
    def _get(self, url: str) -> requests.Response:
        response = self.session.get(url, timeout=self.timeout)
        response.raise_for_status()
        return response

    @retry(stop=stop_after_attempt(3), wait=wait_exponential(multiplier=1, min=1, max=8))
    def _post_json(self, url: str, payload: dict[str, Any]) -> requests.Response:
        response = self.session.post(url, json=payload, timeout=self.timeout)
        response.raise_for_status()
        return response

    def download_mmcif(self, pdb_id: str, force: bool = False) -> Path:
        pdb_id = validate_pdb_id(pdb_id)
        path = self.cache.structure_path(pdb_id)
        if not force and self.cache.is_valid_file(path):
            return path
        url = f"{RCSB_FILES}/{pdb_id}.cif"
        try:
            response = self._get(url)
        except Exception as exc:  # noqa: BLE001
            raise StructureDownloadError(f"failed to download mmCIF for {pdb_id}: {exc}") from exc
        if not response.content:
            raise StructureDownloadError(f"downloaded mmCIF for {pdb_id} was empty")
        self.cache.atomic_write_bytes(path, response.content)
        return path

    def entry_metadata(self, pdb_id: str) -> dict[str, Any]:
        pdb_id = validate_pdb_id(pdb_id)
        return self._get(f"{RCSB_DATA_API}/entry/{pdb_id}").json()

    def polymer_entity_metadata(self, pdb_id: str, entity_id: str, force: bool = False) -> dict[str, Any]:
        pdb_id = validate_pdb_id(pdb_id)
        entity_key = quote(entity_id, safe="")
        path = self.cache.metadata / f"rcsb_polymer_entity_{pdb_id}_{entity_key}.json"
        if not force and self.cache.is_valid_file(path):
            return self.cache.read_json(path)
        metadata = self._get(f"{RCSB_DATA_API}/polymer_entity/{pdb_id}/{entity_key}").json()
        if not isinstance(metadata, dict):
            raise ValueError("expected a JSON object for polymer entity metadata")
        self.cache.write_json(path, metadata)
        return metadata

    def search_sequence(self, sequence: str, force: bool = False, *, identity_cutoff: float = 0.90) -> list[ComparisonTarget]:
        if not 0.3 <= identity_cutoff <= 1.0:
            raise ValueError("identity_cutoff must be between 0.3 and 1.0")
        cache_cutoff = "90" if identity_cutoff == 0.9 else str(identity_cutoff)
        path = self.cache.searches / f"mmseqs_{cache_cutoff}_{sha256(sequence.encode()).hexdigest()}.json"
        if force or not self.cache.is_valid_file(path):
            query = {
                "query": {"type": "terminal", "service": "sequence", "parameters": {
                    "sequence_type": "protein", "value": sequence,
                    "identity_cutoff": identity_cutoff, "evalue_cutoff": 1,
                }},
                "return_type": "polymer_entity",
                "request_options": {"return_all_hits": True, "results_content_type": ["experimental"]},
            }
            response = self._post_json(RCSB_SEARCH_API, query)
            self.cache.atomic_write_json(path, {} if response.status_code == 204 else response.json())
        return self._targets(self.cache.read_json(path), force=force)

    def search_uniprot(self, uniprot_id: str, force: bool = False) -> list[ComparisonTarget]:
        path = self.cache.search_path(uniprot_id)
        if not force and self.cache.is_valid_file(path):
            payload = self.cache.read_json(path)
        else:
            query = {
                "query": {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": uniprot_id,
                    },
                },
                "return_type": "polymer_entity",
                "request_options": {"return_all_hits": True, "results_content_type": ["experimental"]},
            }
            response = self._post_json(RCSB_SEARCH_API, query)
            payload = {} if response.status_code == 204 else response.json()
            self.cache.atomic_write_json(path, payload)
        return self._targets(payload, force=force)

    def _targets(self, payload: dict[str, Any], force: bool = False) -> list[ComparisonTarget]:
        targets: list[ComparisonTarget] = []
        seen = set()
        for row in payload.get("result_set", []):
            identifier = row.get("identifier", "")
            if "_" not in identifier:
                continue
            pdb_id, entity_id = identifier.split("_", 1)
            key = (pdb_id.upper(), entity_id)
            if key in seen:
                continue
            seen.add(key)
            try:
                meta = self.polymer_entity_metadata(pdb_id, entity_id, force=force)
            except (requests.RequestException, ValueError) as exc:
                logging.getLogger("flexres").warning("Skipping RCSB polymer entity %s_%s: %s", pdb_id, entity_id, exc)
                continue
            identifiers = meta.get("rcsb_polymer_entity_container_identifiers", {})
            accessions = sorted({ref["database_accession"]
                                 for ref in identifiers.get("reference_sequence_identifiers") or []
                                 if ref.get("database_name") == "UniProt" and ref.get("database_accession")})
            for chain_id in identifiers.get("auth_asym_ids") or identifiers.get("asym_ids", []):
                targets.append(
                    ComparisonTarget(
                        pdb_id=pdb_id.upper(),
                        chain_id=chain_id,
                        entity_id=entity_id,
                        uniprot_accessions=accessions,
                        author_chain_id=chain_id,
                    )
                )
        return sorted(targets, key=lambda t: (t.pdb_id, t.chain_id, t.entity_id or ""))
