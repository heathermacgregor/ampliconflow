"""A run the operator excludes leaves the release and is recorded, like a not-16S run."""

from __future__ import annotations

import shutil
from pathlib import Path

from test_pipeline import MOCK, _fake_vsearch

from ampliconflow import pipeline


def test_a_run_excluded_on_request_is_not_released(tmp_path: Path) -> None:
    source = tmp_path / "PRJNA999999"
    source.mkdir()
    shutil.copy(MOCK, source / "SRR111.fastq.gz")
    shutil.copy(MOCK, source / "SRR112.fastq.gz")
    result = pipeline.run_pipeline(
        source,
        tmp_path / "out",
        max_reads=200,
        engine="vsearch",
        taxonomy_ref=tmp_path / "ref.udb",
        exclude_runs=("SRR112",),
        engine_runner=_fake_vsearch([]),
        engine_finder=lambda name: "/usr/bin/" + name,
    )
    assert set(result.manifest.excluded_runs) == {"SRR112"}
    assert "on request" in result.manifest.excluded_runs["SRR112"]
    assert any("excluded on request" in note for note in result.manifest.notes)
    table = result.manifest.feature_table
    assert table is not None and table.samples == 1


def test_no_exclusions_leaves_excluded_runs_empty(tmp_path: Path) -> None:
    source = tmp_path / "PRJNA999999"
    source.mkdir()
    shutil.copy(MOCK, source / "SRR111.fastq.gz")
    result = pipeline.run_pipeline(source, tmp_path / "out", max_reads=200)
    assert result.manifest.excluded_runs == {}
