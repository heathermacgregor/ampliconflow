"""Compute the standard analyses for an existing release, without its run directory.

Most releases were published before the analysis stage existed, and their run directories are
gone. The release still holds everything the analyses need: the count table, the sample
metadata, the taxonomy and, when built, the tree. This module reads those, runs the same
`analysis_stage.write_analysis`, and repairs the release contract around the new files.

Nothing here re-derives the counts: the sparse table in `tables/<accession>.parquet` is the
release's own record, indexed against `features.parquet` and `samples.parquet`.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .release_tree import refresh_contract
from .storage import formats


def _read_tables(release_dir: Path) -> tuple[dict[str, dict[str, int]], dict[str, dict[str, Any]]] | None:
    """Counts by sample and the sample metadata, or None when the release lacks them."""
    try:
        import pandas as pd
    except ModuleNotFoundError:
        return None
    tables = sorted((release_dir / "tables").glob("*.parquet"))
    features_path = release_dir / "features.parquet"
    samples_path = release_dir / "samples.parquet"
    if not tables or not features_path.is_file() or not samples_path.is_file():
        return None
    features = pd.read_parquet(features_path)
    samples = pd.read_parquet(samples_path)
    counts_frame = pd.read_parquet([p for p in tables if p.name != "features.parquet"][0])
    if not {"sample_index", "feature_index", "count"} <= set(counts_frame.columns):
        return None
    feature_ids = features["feature_id"].tolist()
    sample_ids = samples.iloc[:, 0].tolist()
    counts: dict[str, dict[str, int]] = {}
    skipped = 0
    for row in counts_frame.itertuples(index=False):
        sample_index = int(row.sample_index)
        feature_index = int(row.feature_index)
        # The sparse table indexes the original matrix, which can be larger than the sample
        # table after controls were removed at publish time. An out-of-range index is a
        # record about a sample that is not in the release, so it is skipped, not fatal.
        if sample_index >= len(sample_ids) or feature_index >= len(feature_ids):
            skipped += 1
            continue
        sample = sample_ids[sample_index]
        feature = feature_ids[feature_index]
        counts.setdefault(str(sample), {})[str(feature)] = int(row.count)
    metadata = {
        str(record.get(samples.columns[0])): {c: record.get(c) for c in samples.columns}
        for record in samples.to_dict(orient="records")
    }
    return counts, metadata


def _read_tree(release_dir: Path) -> str | None:
    for candidate in (release_dir / "tree" / "tree.nwk", release_dir / "tree" / "tree.nwk.gz"):
        if not candidate.is_file():
            continue
        try:
            if candidate.suffix == ".gz":
                import gzip

                with gzip.open(candidate, "rt", encoding="utf-8") as handle:
                    return handle.read()
            return candidate.read_text(encoding="utf-8")
        except OSError:
            return None
    return None


def analyse_release(release_dir: str | Path, *, permutations: int = 199,
                    seed: int = 1) -> dict[str, Any]:
    """Write `analysis/` into an existing release and repair the manifest."""
    out = Path(release_dir)
    manifest_path = formats.resolve_json(out / "manifest.json")
    if not manifest_path.is_file():
        return {"status": "skipped", "reason": "no manifest"}
    manifest = formats.read_json(manifest_path)

    tables = _read_tables(out)
    if tables is None:
        return {"status": "skipped",
                "reason": "no count table, features or samples in the release"}
    counts, metadata = tables
    if len(counts) < 2:
        return {"status": "skipped", "reason": "fewer than 2 samples with counts"}

    from .analysis_stage import write_analysis

    summary = write_analysis(out, counts, metadata, tree_newick=_read_tree(out),
                             permutations=permutations, seed=seed)
    processing = dict(manifest.get("processing") or {})
    processing["analysis"] = {"status": summary.get("status"),
                              "analyses": len(summary.get("analyses", [])),
                              "factors": summary.get("factors", [])}
    manifest["analysis"] = summary
    refresh_contract(out, manifest, processing)
    return summary


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Compute analyses for an existing release")
    parser.add_argument("release_dir")
    parser.add_argument("--permutations", type=int, default=199)
    parser.add_argument("--seed", type=int, default=1)
    arguments = parser.parse_args()
    result = analyse_release(arguments.release_dir, permutations=arguments.permutations,
                             seed=arguments.seed)
    print(json.dumps({k: result.get(k) for k in ("status", "reason", "samples", "factors")},
                     indent=1))
