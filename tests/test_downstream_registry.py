"""The registry applies, skips and reports, and the conditions are checked not assumed."""

import json

import numpy as np
import pandas as pd
import pytest

from ampliconflow.downstream.registry import ANALYSES, Context, catalogue, check, run_all, run_one


def make_context(*, samples=40, features=25, groups=True, tree=None, spread=0.0):
    rng = np.random.default_rng(3)
    counts = rng.negative_binomial(2, 0.3, size=(samples, features))
    frame = pd.DataFrame({
        "sample_accession": [f"s{index:03d}" for index in range(samples)],
        "latitude_deg": [48.0 + spread * index / samples for index in range(samples)],
        "longitude_deg": [2.0] * samples,
    })
    if groups:
        frame["treatment"] = ["a" if index % 2 else "b" for index in range(samples)]
    taxonomy = {f"f{index:03d}": {"phylum": "P", "genus": f"g{index % 5}"}
                for index in range(features)}
    return Context(release=None, samples=frame, counts=counts,
                   features=[f"f{index:03d}" for index in range(features)],
                   taxonomy=taxonomy, tree_path=tree)


def test_every_analysis_declares_what_it_needs():
    for analysis in ANALYSES:
        assert analysis.name
        assert analysis.question
        assert "min_samples" in analysis.requires


def test_phylogeny_is_skipped_without_a_tree():
    context = make_context()
    ok, reason = check(next(a for a in ANALYSES if a.name == "phylogeny"), context)
    assert not ok and "tree" in reason


def test_differential_needs_a_grouping_column():
    ok, reason = check(next(a for a in ANALYSES if a.name == "differential_abundance"),
                       make_context(groups=False))
    assert not ok and "grouping" in reason


def test_network_needs_enough_samples():
    ok, reason = check(next(a for a in ANALYSES if a.name == "network"),
                       make_context(samples=10))
    assert not ok and "samples" in reason


def test_run_all_reports_every_analysis():
    results = run_all(make_context(samples=60, features=30))
    assert len(results) == len(ANALYSES)
    assert all(item["status"] in ("ran", "skipped", "failed") for item in results)
    names = {item["analysis"] for item in results}
    assert "alpha" in names


def test_alpha_runs_and_reports_medians():
    result = run_one("alpha", make_context())
    assert result["status"] == "ran"
    assert result["result"]["observed_median"] > 0
    assert "singletons" in result["result"]["chao1_caveat"]


def test_unknown_analysis_is_rejected():
    with pytest.raises(KeyError):
        run_one("nope", make_context())


def test_catalogue_lists_applicability():
    rows = catalogue(make_context())
    assert all("applicable" in row for row in rows)
    assert any(row["applicable"] for row in rows)


def test_every_run_writes_a_report(tmp_path):
    from ampliconflow.downstream.report import write_analysis_report

    context = make_context(samples=60, features=30)
    results = run_all(context)
    markdown_path, json_path = write_analysis_report(results, context, tmp_path)
    assert markdown_path.exists() and json_path.exists()
    text = markdown_path.read_text()
    assert "# Analysis report" in text
    assert "Skipped, and why" in text          # the skipped analyses are recorded
    payload = json.loads(json_path.read_text())
    assert payload["summary"]["analyses"] == len(results)
    assert payload["release"]["samples"] == 60
    assert payload["summary"]["ran"] + payload["summary"]["skipped"] <= len(results)
