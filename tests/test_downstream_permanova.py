"""PERMANOVA effect sizes: stratification by batch, and diagnostics marked as such."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd

from ampliconflow.downstream.registry import permanova_effects


def _context(batch: bool = True):
    rng = np.random.default_rng(9)
    n = 48
    samples = pd.DataFrame({
        "sample_accession": [f"S{i:02d}" for i in range(n)],
        "environment_term": ["soil"] * (n // 2) + ["roots"] * (n // 2),
    })
    if batch:
        # Interleaved, so the factor is estimable within each batch.
        samples["qc_identity_method"] = ["alignment", "primer"] * (n // 2)
    counts = rng.poisson(30, size=(n, 12)).astype(float)
    features = [f"f{i}" for i in range(12)]
    taxonomy = {f: {"phylum": "Ascomycota"} for f in features}
    return SimpleNamespace(samples=samples, counts=counts, features=features,
                           taxonomy=taxonomy, n_samples=n, n_features=12, release=None)


def test_each_factor_is_tested_with_and_within_the_batch() -> None:
    result = permanova_effects(_context(), permutations=49)
    assert result["available"] is True
    assert result["stratified_by"] == "qc_identity_method"
    biology = next(row for row in result["rows"] if row["factor"] == "environment_term")
    for cell in biology["metrics"].values():
        assert "p_within_batch" in cell
    batch = next(row for row in result["rows"] if row["factor"] == "qc_identity_method")
    assert batch["diagnostic"] is True
    assert all("p_within_batch" not in cell for cell in batch["metrics"].values())


def test_without_a_batch_column_the_plain_test_stands() -> None:
    result = permanova_effects(_context(batch=False), permutations=49)
    assert "stratified_by" not in result
    for row in result["rows"]:
        assert all("p_within_batch" not in cell for cell in row["metrics"].values())


def test_only_the_batch_column_is_marked_diagnostic() -> None:
    result = permanova_effects(_context(), permutations=49)
    flagged = {row["factor"] for row in result["rows"] if row["diagnostic"]}
    assert flagged == {"qc_identity_method"}
