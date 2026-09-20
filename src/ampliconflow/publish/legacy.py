"""Import a legacy ``workflow_16s`` h5ad into a run directory the publisher can read.

The old pipeline wrote one h5ad per ENA study: ``obs`` = runs with the portal metadata,
``var`` = features (a hash id, a ``Taxon`` string, a ``Confidence`` and the representative
``sequence``), ``X`` = counts. The web contract forbids h5ad in releases, and the release
must say who made it, so this converts a study into the run-directory layout the publisher
already speaks (``table/counts.parquet``, ``metadata/*.json``, ``manifest.json``) and
records the real producer: these data were processed by the old pipeline, not by
ampliconflow.

Nothing is invented. Ranks come from the file, the region from the file (or the file name),
and a field the file does not carry stays out.
"""

from __future__ import annotations

import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from .. import __version__
from ..errors import ConfigError
from ..models import RunManifest
from ..storage import formats
from ..table import qiime_taxonomy

LEGACY_PRODUCER = "workflow_16s (legacy)"
TABLE_DIR = "table"
METADATA_DIR = "metadata"
STATE_NAME = "legacy_state.json"
MANIFEST_NAME = "manifest.json"
# A per-study table is small; this guard only stops a compendium from being imported by mistake.
MAX_CELLS = 20_000_000
MATE_SUFFIX = re.compile(r"_[12]$")

RUN_COLUMNS = (
    "run_accession",
    "sample_accession",
    "instrument_model",
    "library_layout",
    "read_count",
    "collection_date",
    "country",
    "depth",
    "environment_biome",
    "predicted_region",
)
SAMPLE_COLUMNS = ("lat", "lon", "environment_biome", "collection_date")


def _anndata():
    try:
        import anndata
    except ImportError as error:  # pragma: no cover - depends on the environment
        raise ConfigError(
            "reading a legacy h5ad needs anndata; install ampliconflow[legacy] or anndata>=0.10"
        ) from error
    return anndata


def _text(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return None if text.lower() in ("", "nan", "none", "na", "null") else text


def _row_text(adata: Any, position: int, column: str) -> str | None:
    if column not in adata.obs.columns:
        return None
    return _text(adata.obs[column].iloc[position])


def study_from_path(path: Path) -> str:
    """The study accession in a legacy file name (``PRJDB12980.ILLUMINA...h5ad``)."""
    return path.name.split(".")[0]


def _name_parts(name: str) -> list[str]:
    return name.split(".")


def _base_id(name: str) -> str:
    """Study plus region, the id two files share when they are the same study set."""
    parts = _name_parts(name)
    study = parts[0]
    region = parts[3] if len(parts) > 3 else None
    return f"{study}-{region}" if region else study


def dataset_id_for(path: Path) -> str:
    """A unique dataset id for a legacy file name.

    One ENA study can be processed as several independent sets (a region, a batch), each
    its own file, so the study accession alone collides. Add the region; where two files in
    the directory still collide, the layout distinguishes them.
    """
    base = _base_id(path.name)
    siblings = sorted(p.name for p in path.parent.glob("*.h5ad"))
    clashes = [name for name in siblings if _base_id(name) == base]
    if len(clashes) <= 1:
        return base
    layout = _name_parts(path.name)[2] if len(_name_parts(path.name)) > 2 else None
    return f"{base}-{layout}" if layout else base


def _file_metadata(path: Path) -> dict[str, str | None]:
    """Platform, layout and region the old pipeline put in the file name."""
    parts = path.name.split(".")
    return {
        "platform": parts[1] if len(parts) > 1 else None,
        "layout": parts[2] if len(parts) > 2 else None,
        "region": parts[3] if len(parts) > 3 else None,
    }


def _count_columns(adata: Any) -> tuple[dict[str, list[Any]], dict[str, int]]:
    """The wide count table: feature id, sequence, taxonomy, then one column per run."""
    feature_ids = [str(name) for name in adata.var_names]
    sequences = (
        [_text(value) or "" for value in adata.var["sequence"]]
        if "sequence" in adata.var.columns
        else [""] * len(feature_ids)
    )
    taxonomy = (
        [qiime_taxonomy(str(value)) for value in adata.var["Taxon"]]
        if "Taxon" in adata.var.columns
        else [""] * len(feature_ids)
    )
    matrix = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    columns: dict[str, list[Any]] = {
        "feature_id": feature_ids,
        "sequence": sequences,
        "taxonomy": taxonomy,
    }
    totals: dict[str, int] = {}
    for position, run in enumerate(adata.obs_names):
        row = [int(value) for value in np.rint(matrix[position])]
        columns[str(run)] = row
        totals[str(run)] = sum(row)
    return columns, totals


def import_legacy_h5ad(
    h5ad_path: str | Path,
    out_dir: str | Path,
    *,
    study_accession: str | None = None,
    producer: str = LEGACY_PRODUCER,
    engine_revision: str = "de25d93",
) -> dict[str, Any]:
    """Convert one legacy study h5ad into a run directory. Returns the manifest summary."""
    path = Path(h5ad_path)
    if not path.exists():
        raise ConfigError(f"no h5ad at {path}")
    adata = _anndata().read_h5ad(path)
    study = study_accession or study_from_path(path)
    dataset = dataset_id_for(path)
    if adata.n_obs * adata.n_vars > MAX_CELLS:
        raise ConfigError(
            f"{path.name} holds {adata.n_obs} runs x {adata.n_vars} features; that is a "
            "compendium, not a study. Import a per-study h5ad."
        )

    out = Path(out_dir)
    (out / TABLE_DIR).mkdir(parents=True, exist_ok=True)
    (out / METADATA_DIR).mkdir(parents=True, exist_ok=True)
    count_columns, counts = _count_columns(adata)
    formats.write_table(out / TABLE_DIR / "counts.parquet", count_columns)

    fallback = _file_metadata(path)
    runs = [str(run) for run in adata.obs_names]
    run_rows: dict[str, dict[str, Any]] = {}
    sample_rows: dict[str, dict[str, Any]] = {}
    for position, run in enumerate(runs):
        row = {
            column: _row_text(adata, position, column)
            for column in RUN_COLUMNS
            if _row_text(adata, position, column) is not None
        }
        row["run_accession"] = run
        sample = row.get("sample_accession") or MATE_SUFFIX.sub("", run)
        row["sample_accession"] = sample
        row.setdefault("target_gene", "16S")
        row.setdefault("library_layout", fallback["layout"])
        row["region"] = row.pop("predicted_region", None) or fallback["region"]
        run_rows[run] = row
        sample_rows.setdefault(
            sample,
            {
                "sample_accession": sample,
                **{
                    column: value
                    for column in SAMPLE_COLUMNS
                    if (value := _row_text(adata, position, column)) is not None
                },
            },
        )

    formats.write_json(out / METADATA_DIR / f"{study}.runs.json", run_rows)
    formats.write_json(out / METADATA_DIR / f"{study}.samples.json", sample_rows)

    manifest = RunManifest.model_validate(
        {
            "study_accession": study,
            "dataset_id": dataset,
            "producer": producer,
            "created_at": datetime.now(timezone.utc).isoformat(),
            "tool_versions": {"ampliconflow": __version__, "workflow_16s": engine_revision},
            "counts": counts,
            "notes": [
                f"imported from {path.name} ({producer}); taxonomy and sequences as the "
                "legacy file carries them"
            ],
            "feature_table": {
                "engine": "workflow_16s",
                "engine_version": engine_revision,
                "mode": "asv",
                "samples": len(sample_rows),
                "features": adata.n_vars,
                "reads_mapped": sum(counts.values()),
                "artifacts": {"counts": f"{TABLE_DIR}/counts.parquet"},
            },
        }
    )
    formats.write_json(
        out / MANIFEST_NAME, manifest.model_dump(mode="json"), pretty_under_bytes=None
    )
    formats.write_json(
        out / STATE_NAME,
        {"source": str(path), "producer": producer, "engine_revision": engine_revision},
    )
    return {
        "study_accession": study,
        "dataset_id": dataset,
        "runs": len(runs),
        "samples": len(sample_rows),
        "features": int(adata.n_vars),
        "reads": sum(counts.values()),
        "producer": producer,
    }
