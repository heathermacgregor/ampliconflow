"""Exchange formats the release ships beside parquet: BIOM v2.1 and an RO-Crate.

Parquet is our store. BIOM v2.1 is the lingua franca of amplicon meta-analysis (QIIME 2,
phyloseq, mothur read it), so a release that claims to be combinable has to offer it. An
RO-Crate is the standard wrapper that makes a release reusable and citable. Both are derived
from what the release already contains, so neither invents data.
"""

from __future__ import annotations

import gzip
import json
from collections.abc import Mapping, Sequence
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

BIOM_FORMAT = "Biological Observation Matrix 2.1.0"
BIOM_URL = "http://biom-format.org"
RO_CRATE_CONTEXT = "https://w3id.org/ro/crate/1.1/context"
RO_CRATE_CONFORMS = "https://w3id.org/ro/crate/1.1"


def write_biom(
    path: str | Path,
    *,
    dataset_id: str,
    feature_ids: Sequence[str],
    taxonomy: Mapping[str, Sequence[str | None]],
    column_ids: Sequence[str],
    data: Sequence[tuple[int, int, int]],
    generated_by: str,
) -> Path:
    """BIOM v2.1 as gzipped JSON: rows are features (with a ranked taxonomy), columns samples.

    `data` is sparse `(row_index, column_index, count)`; the indices are into `feature_ids`
    and `column_ids` as given.
    """
    rows = [
        {"id": fid, "metadata": {"taxonomy": [rank for rank in taxonomy.get(fid, ()) if rank]}}
        for fid in feature_ids
    ]
    payload: dict[str, Any] = {
        "id": dataset_id,
        "format": BIOM_FORMAT,
        "format_url": BIOM_URL,
        "type": "OTU table",
        "generated_by": generated_by,
        "date": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "matrix_type": "sparse",
        "matrix_element_type": "int",
        "shape": [len(feature_ids), len(column_ids)],
        "rows": rows,
        "columns": [{"id": column} for column in column_ids],
        "data": [[int(row), int(column), int(value)] for row, column, value in data],
    }
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
    return out


def write_ro_crate(
    path: str | Path,
    *,
    dataset_id: str,
    title: str,
    description: str,
    created_at: str,
    license_id: str,
    license_url: str,
    citation: str,
    files: Sequence[Mapping[str, Any]],
    processing: Mapping[str, Any] | None = None,
    publication: Mapping[str, Any] | None = None,
) -> Path:
    """A minimal RO-Crate 1.1: the dataset, every file with its hash, and the provenance."""
    dataset: dict[str, Any] = {
        "@id": "./",
        "@type": "Dataset",
        "identifier": dataset_id,
        "name": title,
        "datePublished": created_at,
        "license": {"@id": license_url} if license_url else license_id,
        "hasPart": [{"@id": entry["path"]} for entry in files],
    }
    if description:
        dataset["description"] = description
    if citation:
        dataset["citation"] = citation
    graph: list[dict[str, Any]] = [
        {
            "@id": "ro-crate-metadata.json",
            "@type": "CreativeWork",
            "about": {"@id": "./"},
            "conformsTo": {"@id": RO_CRATE_CONFORMS},
        },
        dataset,
    ]
    if publication:
        graph.append(
            {
                "@id": "#publication",
                "@type": "ScholarlyArticle",
                **{key: value for key, value in publication.items() if value},
            }
        )
    if processing:
        graph.append(
            {
                "@id": "#processing",
                "@type": "CreativeWork",
                "name": "Processing (batch effects)",
                "description": json.dumps(processing, sort_keys=True),
            }
        )
    for entry in files:
        graph.append(
            {
                "@id": entry["path"],
                "@type": "File",
                "name": entry["path"],
                "contentSize": entry.get("bytes"),
                "sha256": entry.get("sha256"),
            }
        )
    out = Path(path)
    out.write_text(
        json.dumps({"@context": RO_CRATE_CONTEXT, "@graph": graph}, indent=2), encoding="utf-8"
    )
    return out
