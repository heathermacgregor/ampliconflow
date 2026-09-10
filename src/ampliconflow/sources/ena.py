"""ENA portal-API source (studies PRJEB/ERP, BioProjects PRJNA)."""

from __future__ import annotations

from ..models import Run, Sample, Study


class ENASource:
    name = "ena"

    def __init__(self, client=None):
        self.client = client  # httpx.Client injected in P2

    def fetch_study(self, accession: str) -> Study:  # pragma: no cover - P2
        raise NotImplementedError("ENA ingest lands in P2")

    def fetch_samples(self, study_accession: str) -> list[Sample]:
        raise NotImplementedError("ENA ingest lands in P2")

    def fetch_runs(self, study_accession: str) -> list[Run]:
        raise NotImplementedError("ENA ingest lands in P2")

    def search(self, **filters) -> list[Study]:
        raise NotImplementedError("ENA discovery lands in P2")
