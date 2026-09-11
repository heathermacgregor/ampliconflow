"""ENA ingest: fetch a study's metadata raw, then map it to tables.

Rue's rule (2026-09-10): fetch every level raw first, keep it, and parse afterwards. This
module is the parse step for a study: it takes the raw records the ENA source kept and
builds a run table and a sample table, each column mapped to our names with the raw field
recoverable in the store.

It does not download reads or run the read-level stages (qc, trim, merge); those need the
FASTQ files. The BioSample attributes (host, collection_date, environment, and the sample
aliases) land in the sample table, which is what maps a run to the paper's sample list.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from . import metadata
from .sources.raw import RawRecord

INGEST_DIR = "metadata"


def _rows(record: RawRecord | None) -> list[dict[str, Any]]:
    payload = record.payload if record is not None else None
    if isinstance(payload, list):
        return [row for row in payload if isinstance(row, dict)]
    if isinstance(payload, dict):
        return [payload]
    return []


def _table(rows: list[dict[str, Any]], key_field: str) -> dict[str, dict[str, Any]]:
    """Map each row to our columns, keyed by its accession."""
    table: dict[str, dict[str, Any]] = {}
    for row in rows:
        key = row.get(key_field)
        if key:
            table[str(key)] = metadata.map_archive_fields(row)
    return table


def ingest_study(
    source: Any, study_accession: str, out: str | Path, *, max_runs: int | None = None
) -> dict[str, Any]:
    """Fetch a study's metadata raw and write the run and sample tables."""
    bundle = source.fetch_study_bundle(study_accession, max_runs=max_runs)
    run_table = _table(_rows(bundle["runs"]), "run_accession")
    sample_table = _table(_rows(bundle["samples"]), "sample_accession")

    out_dir = Path(out) / INGEST_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    runs_path = out_dir / f"{study_accession}.runs.json"
    samples_path = out_dir / f"{study_accession}.samples.json"
    runs_path.write_text(json.dumps(run_table, indent=2, sort_keys=True))
    samples_path.write_text(json.dumps(sample_table, indent=2, sort_keys=True))

    return {
        "study_accession": study_accession,
        "runs": len(run_table),
        "samples": len(sample_table),
        "bundles": len(bundle["bundles"]),
        "runs_path": str(runs_path),
        "samples_path": str(samples_path),
    }
