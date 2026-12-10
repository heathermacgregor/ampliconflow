"""Tests for reading a release's tables, including the sparse-index edge case.

The `IndexError` that stopped 34 releases came from a sparse count table whose sample indices
exceeded the sample table after controls were removed at publish time. That fixture is here.
"""

import json

import numpy as np
import pandas as pd

from ampliconflow.release_analysis import _read_tables


def _write_release(root, *, sample_indices, feature_indices, sample_rows, feature_rows):
    (root / "tables").mkdir(parents=True)
    frame = pd.DataFrame({
        "sample_index": sample_indices,
        "feature_index": feature_indices,
        "count": [1] * len(sample_indices),
    })
    frame.to_parquet(root / "tables" / "study.parquet")
    pd.DataFrame({"feature_id": [f"ASV_{i}" for i in range(feature_rows)]}).to_parquet(
        root / "features.parquet")
    pd.DataFrame({"sample_accession": [f"S{i}" for i in range(sample_rows)]}).to_parquet(
        root / "samples.parquet")
    (root / "manifest.json").write_text(json.dumps({"dataset_id": "t"}))


def test_reads_a_clean_release(tmp_path):
    _write_release(tmp_path, sample_indices=[0, 0, 1], feature_indices=[0, 1, 0],
                   sample_rows=2, feature_rows=2)
    tables = _read_tables(tmp_path)
    assert tables is not None
    counts, metadata = tables
    assert set(counts) == {"S0", "S1"}
    assert counts["S0"]["ASV_0"] == 1
    assert metadata["S0"]["sample_accession"] == "S0"


def test_skips_out_of_range_indices_instead_of_raising(tmp_path):
    # sample_index 5 does not exist in a two-row sample table: the case that raised before.
    _write_release(tmp_path, sample_indices=[0, 5], feature_indices=[0, 1],
                   sample_rows=2, feature_rows=2)
    tables = _read_tables(tmp_path)
    assert tables is not None, "an out-of-range index must not fail the whole release"
    counts, _ = tables
    assert set(counts) == {"S0"}


def test_missing_tables_return_none(tmp_path):
    (tmp_path / "tables").mkdir()
    assert _read_tables(tmp_path) is None
