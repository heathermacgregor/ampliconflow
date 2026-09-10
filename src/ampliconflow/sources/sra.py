"""SRA source (NCBI BioProjects PRJNA / SRA studies SRP, runs SRR)."""

from __future__ import annotations

from ..models import Run, Sample, Study


class SRASource:
    name = "sra"

    def __init__(self, client=None):
        self.client = client

    def fetch_study(self, accession: str) -> Study:  # pragma: no cover - P3
        raise NotImplementedError("SRA ingest lands in P3")

    def fetch_samples(self, study_accession: str) -> list[Sample]:
        raise NotImplementedError("SRA ingest lands in P3")

    def fetch_runs(self, study_accession: str) -> list[Run]:
        raise NotImplementedError("SRA ingest lands in P3")

    def search(self, **filters) -> list[Study]:
        raise NotImplementedError("SRA discovery lands in P3")
