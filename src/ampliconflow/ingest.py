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


def _sample_accessions(run_table: dict[str, dict[str, Any]]) -> list[str]:
    """The sample accessions the ingested runs point at, in order, de-duplicated."""
    seen: list[str] = []
    for row in run_table.values():
        accession = row.get("sample_accession")
        if accession and str(accession) not in seen:
            seen.append(str(accession))
    return seen


def _sample_custom_columns(source: Any, accessions: list[str]) -> dict[str, dict[str, Any]]:
    """Custom columns from the sample XML (the portal rows do not carry them).

    pH, soil type, nitrate and the rest of the submitted SAMPLE_ATTRIBUTE tags live only
    in the XML, so they are fetched there (batched) and mapped to our column names.
    """
    fetch = getattr(source, "fetch_samples_xml", None)
    if fetch is None or not accessions:
        return {}
    return {
        sample.accession: metadata.map_archive_fields(sample.attributes)
        for sample in fetch(accessions)
        if sample.attributes
    }


def _experiment_columns(
    source: Any, run_table: dict[str, dict[str, Any]]
) -> dict[str, dict[str, Any]]:
    """Library columns from the experiment XML, keyed by experiment accession.

    The library construction protocol, the design description and the targeted loci live in
    the experiment XML, not the flattened run report.
    """
    fetch = getattr(source, "fetch_experiments_xml", None)
    if fetch is None:
        return {}
    accessions: list[str] = []
    for row in run_table.values():
        accession = row.get("experiment_accession")
        if accession and str(accession) not in accessions:
            accessions.append(str(accession))
    if not accessions:
        return {}
    return {
        record["accession"]: record["columns"]
        for record in fetch(accessions)
        if record.get("columns")
    }


def ingest_study(
    source: Any, study_accession: str, out: str | Path, *, max_runs: int | None = None
) -> dict[str, Any]:
    """Fetch a study's metadata raw and write the run and sample tables."""
    bundle = source.fetch_study_bundle(study_accession, max_runs=max_runs)
    run_table = _table(_rows(bundle["runs"]), "run_accession")
    sample_table = _table(_rows(bundle["samples"]), "sample_accession")
    # Which archive each level came from, so it survives into the release tables.
    source_name = getattr(source, "name", None)
    if source_name:
        for row in run_table.values():
            row.setdefault("source", source_name)
        for row in sample_table.values():
            row.setdefault("source", source_name)

    # The experiment XML carries the library construction protocol, the design description
    # and the targeted loci. Each run names its experiment, so the columns merge into the
    # run row; the portal value wins where both carry a column (setdefault).
    experiments_report = bundle.get("experiments")
    experiment_table: dict[str, dict[str, Any]] = {}
    if experiments_report is not None:
        rows = experiments_report.payload if isinstance(experiments_report.payload, list) else []
        experiment_table = _table(rows, "experiment_accession")
    experiments = _experiment_columns(source, run_table)
    for row in run_table.values():
        experiment_columns = experiments.get(str(row.get("experiment_accession")))
        if experiment_columns:
            for key, value in experiment_columns.items():
                row.setdefault(key, value)

    # Custom columns live in the sample XML, not the portal rows (Rue's call, 2026-09-10):
    # pH, soil type, nitrate and the rest of the submitted tags. The portal value wins when
    # a column exists in both; the XML only fills the columns the portal does not carry.
    accessions = _sample_accessions(run_table) or list(sample_table)
    for accession, columns in _sample_custom_columns(source, accessions).items():
        sample_row = sample_table.get(accession)
        if sample_row is None:
            sample_table[accession] = {"sample_accession": accession, **columns}
        else:
            for key, value in columns.items():
                sample_row.setdefault(key, value)

    out_dir = Path(out) / INGEST_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    runs_path = out_dir / f"{study_accession}.runs.json"
    samples_path = out_dir / f"{study_accession}.samples.json"
    experiments_path = out_dir / f"{study_accession}.experiments.json"
    runs_path.write_text(json.dumps(run_table, indent=2, sort_keys=True))
    samples_path.write_text(json.dumps(sample_table, indent=2, sort_keys=True))
    experiments_path.write_text(json.dumps(experiment_table or experiments, indent=2, sort_keys=True))

    return {
        "study_accession": study_accession,
        "runs": len(run_table),
        "samples": len(sample_table),
        "experiments": len(experiment_table or experiments),
        "bundles": len(bundle["bundles"]),
        "runs_path": str(runs_path),
        "samples_path": str(samples_path),
        "experiments_path": str(experiments_path),
    }
