"""A gzipped enrichment artifact is read, not missed."""

from __future__ import annotations

import gzip
import json

from ampliconflow.publish.release import _enrichment


def test_a_gzipped_enrichment_file_is_read(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "metadata").mkdir(parents=True)
    payload = {"accession": "PRJTEST", "samples": {"S1": {"ph": "5.1"}}}
    with gzip.open(run_dir / "metadata" / "PRJTEST.enrichment.json.gz", "wt") as handle:
        json.dump(payload, handle)
    assert _enrichment(run_dir, "PRJTEST") == payload


def test_a_plain_enrichment_file_is_still_read(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "metadata").mkdir(parents=True)
    payload = {"accession": "PRJTEST", "samples": {}}
    (run_dir / "metadata" / "PRJTEST.enrichment.json").write_text(json.dumps(payload))
    assert _enrichment(run_dir, "PRJTEST") == payload


def test_an_absent_enrichment_file_is_empty(tmp_path):
    assert _enrichment(tmp_path, "PRJTEST") == {}
