"""Discovery of existing, versioned prediction artifacts."""
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from typing import Literal, Protocol

import requests

from flexres.cache.manager import CacheManager


@dataclass(frozen=True)
class Prediction:
    identifier: str
    source: Literal["alphafold2", "alphafold3"]
    provider: str
    url: str
    start: int
    end: int

    def covers_protein(self, sequence: str) -> bool:
        return self.start == 1 and self.end == len(sequence)


class PredictionProvider(Protocol):
    def discover(self, accession: str, force: bool) -> list[Prediction]: ...
    def retrieve(self, prediction: Prediction, force: bool) -> Path: ...


class AlphaFoldDB:
    def __init__(self, cache: CacheManager):
        self.cache = cache

    def discover(self, accession: str, force: bool) -> list[Prediction]:
        path = self.cache.metadata / f"afdb_{accession}.json"
        if force or not self.cache.is_valid_file(path):
            response = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{accession}", timeout=30)
            if response.status_code == 404:
                return []
            response.raise_for_status()
            records = response.json()
            self.cache.atomic_write_json(path, records)
        else:
            records = self.cache.read_json(path)
        return [
            Prediction(f"{r['modelEntityId']}-v{r['latestVersion']}", "alphafold2", "AlphaFold DB",
                       r["cifUrl"], int(r["sequenceStart"]), int(r["sequenceEnd"]))
            for r in records if r.get("uniprotAccession") == accession
            and r.get("toolUsed", "").startswith("AlphaFold Monomer v2.")
            and r.get("cifUrl")
        ]

    def retrieve(self, prediction: Prediction, force: bool) -> Path:
        key = sha256(prediction.url.encode()).hexdigest()
        path = self.cache.structures / f"afdb_{key}.cif"
        if force or not self.cache.is_valid_file(path):
            response = requests.get(prediction.url, timeout=60)
            response.raise_for_status()
            self.cache.atomic_write_bytes(path, response.content)
        return path
