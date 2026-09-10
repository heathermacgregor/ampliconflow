"""Local directory source: FASTQ/FASTA plus manifest/metadata."""

from __future__ import annotations

from pathlib import Path

from ..models import Run, Sample, Study


class LocalSource:
    name = "local"

    def __init__(self, path: str | Path):
        self.path = Path(path)

    def fetch_study(self, accession: str) -> Study:  # pragma: no cover - P1
        raise NotImplementedError("local ingest lands in P1")

    def fetch_samples(self, study_accession: str) -> list[Sample]:
        raise NotImplementedError("local ingest lands in P1")

    def fetch_runs(self, study_accession: str) -> list[Run]:
        raise NotImplementedError("local ingest lands in P1")

    def search(self, **filters) -> list[Study]:  # noqa: ARG002
        raise NotImplementedError("local search is not a discovery source")
