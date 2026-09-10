"""Common source interface. Adapters normalize everything to the core models."""

from __future__ import annotations

from typing import Protocol

from ..models import Run, Sample, Study


class StudySource(Protocol):
    """A backend that can resolve studies, samples and runs."""

    name: str

    def fetch_study(self, accession: str) -> Study: ...

    def fetch_samples(self, study_accession: str) -> list[Sample]: ...

    def fetch_runs(self, study_accession: str) -> list[Run]: ...

    def search(self, **filters) -> list[Study]: ...
