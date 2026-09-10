"""Tests for the publish step (h5ad -> release contract layout)."""

import json

import anndata as ad
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp

from ampliconflow.publish import write_release


def _synthetic_h5ad(tmp_path):
    matrix = sp.csr_matrix(np.array([[5, 0, 3], [0, 7, 0]], dtype=np.int32))
    obs = pd.DataFrame(index=["SRR1_1", "SRR1_2"])
    var = pd.DataFrame(
        {
            "phylum": ["Pseudomonadota", "Bacillota", "Pseudomonadota"],
            "genus": ["Escherichia", "Bacillus", "Pseudomonas"],
        },
        index=["OTU_1", "OTU_2", "OTU_3"],
    )
    path = tmp_path / "input.h5ad"
    ad.AnnData(X=matrix, obs=obs, var=var).write_h5ad(path)
    return path


def test_write_release_layout_and_counts(tmp_path):
    h5ad = _synthetic_h5ad(tmp_path)
    out = tmp_path / "release"

    manifest = write_release(
        h5ad, out, dataset_id="PRJTEST", title="Test study", citation="Someone 2026"
    )

    assert manifest["counts"] == {
        "studies": 1,
        "samples": 1,
        "runs": 2,
        "features": 3,
        "reads": 15,
    }
    for expected in (
        "manifest.json",
        "summary.json",
        "checksums.txt",
        "samples.parquet",
        "runs.parquet",
        "features.parquet",
        "tables/PRJTEST.parquet",
    ):
        assert (out / expected).exists(), expected

    summary = json.loads((out / "summary.json").read_text())
    assert summary["top_phylum"][0] == {"name": "Pseudomonadota", "reads": 8}
    assert summary["top_genus"][0] == {"name": "Bacillus", "reads": 7}
    assert summary["reads_per_sample"] == {"min": 15, "median": 15, "max": 15}

    runs = pq.read_table(out / "runs.parquet").to_pydict()
    assert runs["sample_accession"] == ["SRR1", "SRR1"]  # mate suffix stripped
    assert runs["read_count"] == [8, 7]

    samples = pq.read_table(out / "samples.parquet").to_pydict()
    assert samples["sample_accession"] == ["SRR1"]  # one row per sample, not per run
    assert samples["geo_source"] == ["none"]

    checksums = (out / "checksums.txt").read_text().strip().splitlines()
    assert len(checksums) == len(manifest["files"])
    assert all(len(line.split("  ")[0]) == 64 for line in checksums)


def test_manifest_carries_provenance_and_license(tmp_path):
    h5ad = _synthetic_h5ad(tmp_path)
    out = tmp_path / "release"
    manifest = write_release(
        h5ad,
        out,
        dataset_id="PRJTEST",
        license_id="CC0-1.0",
        citation="Someone 2026",
        pipeline_version="9.9.9",
    )
    assert manifest["license"]["id"] == "CC0-1.0"
    assert manifest["pipeline_version"] == "9.9.9"
    assert manifest["schema_version"] == "0.1"
    assert manifest["citation"] == "Someone 2026"
