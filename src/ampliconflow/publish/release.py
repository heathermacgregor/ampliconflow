"""Publish an h5ad into the release layout consumed by the web portal.

The layout is defined by ampliconflow-web `docs/DATA-CONTRACT.md` (v0.1).
This is the pipeline-side half of the contract: tables as parquet+zstd,
sequences gzipped, small JSON manifests, mandatory checksums.

Origin: new. Replaces ad-hoc per-study outputs from the legacy tree.
"""

from __future__ import annotations

import hashlib
import re
from datetime import date
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .. import __version__
from ..storage import formats

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
MATE_SUFFIX = re.compile(r"_[12]$")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_parquet(path: Path, columns: dict[str, list[Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    table = pa.table(columns)
    pq.write_table(table, path, compression="zstd")


def _taxonomy_frame(adata: ad.AnnData) -> dict[str, list[Any]]:
    columns: dict[str, list[Any]] = {"feature_id": [str(x) for x in adata.var_names]}
    for rank in RANKS:
        if rank in adata.var.columns:
            values = [
                None if str(v).strip().lower() in ("nan", "none", "") else str(v)
                for v in adata.var[rank]
            ]
        else:
            values = [None] * adata.n_vars
        columns[rank] = values
    return columns


def _top_taxa(adata: ad.AnnData, rank: str, totals: np.ndarray, top: int) -> list[dict[str, Any]]:
    if rank not in adata.var.columns:
        return []
    labels = [str(v) for v in adata.var[rank]]
    sums: dict[str, float] = {}
    for label, value in zip(labels, totals, strict=False):
        if label.strip().lower() in ("nan", "none", ""):
            continue
        sums[label] = sums.get(label, 0.0) + float(value)
    ranked = sorted(sums.items(), key=lambda kv: kv[1], reverse=True)[:top]
    return [{"name": name, "reads": int(value)} for name, value in ranked]


def _nonzero_cells(matrix: Any) -> tuple[list[int], list[int], list[int]]:
    if hasattr(matrix, "tocoo"):
        coo = matrix.tocoo()
        return (
            [int(v) for v in coo.row],
            [int(v) for v in coo.col],
            [int(v) for v in coo.data],
        )
    dense = np.asarray(matrix)
    rows, cols = np.nonzero(dense)
    return (
        [int(v) for v in rows],
        [int(v) for v in cols],
        [int(dense[r, c]) for r, c in zip(rows, cols, strict=False)],
    )


def write_release(
    h5ad_path: Path,
    out_dir: Path,
    *,
    dataset_id: str,
    title: str | None = None,
    description: str = "",
    license_id: str = "CC-BY-4.0",
    license_url: str = "https://creativecommons.org/licenses/by/4.0/",
    citation: str = "",
    schema_version: str = "0.1",
    pipeline_version: str | None = None,
    top_taxa: int = 20,
) -> dict[str, Any]:
    """Convert one h5ad into the contract layout. Returns the manifest."""
    h5ad_path = Path(h5ad_path)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(h5ad_path)

    runs = [str(name) for name in adata.obs_names]
    samples = [MATE_SUFFIX.sub("", run) for run in runs]
    row_totals = np.asarray(adata.X.sum(axis=1)).ravel()
    col_totals = np.asarray(adata.X.sum(axis=0)).ravel()
    rows, cols, counts = _nonzero_cells(adata.X)

    _write_parquet(
        out / "runs.parquet",
        {
            "run_accession": runs,
            "sample_accession": samples,
            "instrument_model": [None] * len(runs),
            "library_layout": [None] * len(runs),
            "read_count": [int(v) for v in row_totals],
            "target_gene": ["16S"] * len(runs),
            "region": [None] * len(runs),
        },
    )
    unique_samples = list(dict.fromkeys(samples))
    _write_parquet(
        out / "samples.parquet",
        {
            "sample_accession": unique_samples,
            "study_accession": [dataset_id] * len(unique_samples),
            "latitude": [None] * len(unique_samples),
            "longitude": [None] * len(unique_samples),
            "geo_source": ["none"] * len(unique_samples),
            "environment_term": [None] * len(unique_samples),
            "collection_date": [None] * len(unique_samples),
        },
    )

    feature_columns = _taxonomy_frame(adata)
    feature_columns["target_gene"] = ["16S"] * adata.n_vars
    feature_columns["region"] = [None] * adata.n_vars
    _write_parquet(out / "features.parquet", feature_columns)

    _write_parquet(
        out / "tables" / f"{dataset_id}.parquet",
        {"sample_index": rows, "feature_index": cols, "count": counts},
    )

    sample_totals_by_accession: dict[str, int] = {}
    for sample, value in zip(samples, row_totals, strict=False):
        sample_totals_by_accession[sample] = sample_totals_by_accession.get(sample, 0) + int(value)
    sample_totals = list(sample_totals_by_accession.values())
    summary = {
        "dataset_id": dataset_id,
        "title": title or dataset_id,
        "counts": {
            "studies": 1,
            "samples": len(set(samples)),
            "runs": len(runs),
            "features": int(adata.n_vars),
            "reads": int(col_totals.sum()),
        },
        "features_nonzero": int((col_totals > 0).sum()),
        "reads_per_sample": {
            "min": min(sample_totals) if sample_totals else 0,
            "median": int(np.median(sample_totals)) if sample_totals else 0,
            "max": max(sample_totals) if sample_totals else 0,
        },
        "top_phylum": _top_taxa(adata, "phylum", col_totals, top_taxa),
        "top_genus": _top_taxa(adata, "genus", col_totals, top_taxa),
        "downloads": [
            {"label": "Count table", "path": f"tables/{dataset_id}.parquet"},
            {"label": "Taxonomy", "path": "features.parquet"},
            {"label": "Sample metadata", "path": "samples.parquet"},
            {"label": "Run metadata", "path": "runs.parquet"},
            {"label": "Manifest", "path": "manifest.json"},
        ],
    }
    formats.write_json(out / "summary.json", summary)

    files = [
        {
            "path": str(item.relative_to(out)),
            "bytes": item.stat().st_size,
            "sha256": _sha256(item),
        }
        for item in sorted(out.rglob("*"))
        if item.is_file() and item.name != "manifest.json"
    ]

    manifest = {
        "dataset_id": dataset_id,
        "title": title or dataset_id,
        "description": description,
        "pipeline_version": pipeline_version or __version__,
        "created_at": date.today().isoformat(),
        "schema_version": schema_version,
        "counts": summary["counts"],
        "license": {"id": license_id, "url": license_url},
        "citation": citation,
        "files": files,
    }
    formats.write_json(out / "manifest.json", manifest)

    checksum_lines = [f"{entry['sha256']}  {entry['path']}" for entry in files]
    (out / "checksums.txt").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")
    return manifest
