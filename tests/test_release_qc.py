"""Post-release QC reads the release, not the run directory, and says when it cannot tell."""

from __future__ import annotations

import pandas as pd

from ampliconflow.downstream.postqc import release_qc
from ampliconflow.downstream.runner import context_for_release


def _release(tmp_path, *, sample_index: bool = True, trim_rows: list[str] | None = None,
             organelles: bool = True):
    root = tmp_path / "REL"
    (root / "tables").mkdir(parents=True)
    samples = pd.DataFrame({
        "sample_accession": ["S1", "S2", "S3", "S4"],
        "environment_term": ["soil", "soil", "roots", "roots"],
    })
    samples.to_parquet(root / "samples.parquet")
    rows = []
    for sample in range(4):
        for feature in range(3):
            rows.append({"sample_index": sample, "feature_index": feature,
                         "count": 500 + sample * 10 + feature})
    pd.DataFrame(rows).to_parquet(root / "tables" / "counts.parquet")
    if sample_index:
        mapping = "sample_index\tsample_accession\n" + "".join(
            f"{i}\tS{i + 1}\n" for i in range(4))
        (root / "tables" / "sample_index.tsv").write_text(mapping)
    features = pd.DataFrame({
        "feature_id": ["f0", "f1", "f2"],
        "phylum": ["Ascomycota", "Ascomycota", "Ascomycota"],
        "assignment": ["a", "b", "c"],
    })
    if organelles:
        features["organelle"] = ["", "", "chloroplast"]
        features["flagged_contaminant"] = [False, False, False]
    features.to_parquet(root / "features.parquet")
    runs = pd.DataFrame({
        "run_accession": ["R1", "R2", "R3", "R4"],
        "target_gene": ["ITS"] * 4,
    })
    if trim_rows is not None:
        runs["trim_status"] = trim_rows
        runs["read_source"] = ["reads"] * 4
    runs.to_parquet(root / "runs.parquet")
    (root / "checksums.txt").write_text("x\n")
    return root


def _checks(qc) -> dict:
    return {check.name: check for check in qc.checks}


def test_a_complete_release_passes_and_names_its_organelle(tmp_path) -> None:
    root = _release(tmp_path, trim_rows=["trimmed"] * 4)
    qc = release_qc(context_for_release(root))
    assert qc.verdict == "warn", qc.as_dict()  # a marked organelle is a warn, not a pass
    assert _checks(qc)["organelles"].status == "warn"
    assert "chloroplast" in _checks(qc)["organelles"].detail
    assert _checks(qc)["sample_index"].status == "pass"
    assert _checks(qc)["matrix_present"].status == "pass"


def test_a_missing_sample_index_is_a_failure_not_a_warning(tmp_path) -> None:
    root = _release(tmp_path, sample_index=False, trim_rows=["trimmed"] * 4)
    qc = release_qc(context_for_release(root))
    assert qc.verdict == "fail"
    assert _checks(qc)["sample_index"].status == "fail"


def test_untrimmed_runs_warn_and_are_counted(tmp_path) -> None:
    root = _release(tmp_path, trim_rows=["trimmed", "trimmed", "skipped_existing", "trimmed"])
    qc = release_qc(context_for_release(root))
    check = _checks(qc)["primer_trimming"]
    assert check.status == "warn"
    assert "skipped_existing 1" in check.detail


def test_an_old_release_says_what_it_cannot_answer(tmp_path) -> None:
    root = _release(tmp_path, trim_rows=None, organelles=False)
    qc = release_qc(context_for_release(root))
    checks = _checks(qc)
    assert checks["primer_trimming"].status == "not_recorded"
    assert checks["organelles"].status == "not_recorded"
    assert qc.verdict in ("warn", "fail")


def test_an_unbalanced_region_split_is_flagged(tmp_path) -> None:
    root = _release(tmp_path, trim_rows=["trimmed"] * 4)
    import pandas as pd

    runs = pd.read_parquet(root / "runs.parquet")
    runs["method_group"] = ["16S V4", "16S V4", "16S V3-V4", "16S V3-V4"]
    runs["region"] = ["V4", "V4", "V3-V4", "V3-V4"]
    runs.to_parquet(root / "runs.parquet")
    qc = release_qc(context_for_release(root))
    check = _checks(qc)["region_split"]
    assert check.status == "warn"
    assert "needs a rebuild" in check.detail


def test_fast_mode_skips_the_batch_scan_and_says_so(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("AMPFLOW_QC_FAST", "1")
    root = _release(tmp_path, trim_rows=["trimmed"] * 4)
    qc = release_qc(context_for_release(root))
    check = _checks(qc)["batch_scan"]
    assert check.status == "not_recorded"
    assert "fast mode" in check.detail


def test_a_failed_trim_is_a_failure(tmp_path) -> None:
    root = _release(tmp_path, trim_rows=["trimmed", "failed", "trimmed", "trimmed"])
    qc = release_qc(context_for_release(root))
    assert qc.verdict == "fail"
    assert "failed 1" in _checks(qc)["primer_trimming"].detail


def test_none_in_a_column_is_not_a_number() -> None:
    """A release with no trim record carried None in qc_trim_reads and crashed the QC."""
    from ampliconflow.downstream.postqc import _floats

    assert _floats([None, 5, "7.5", float("nan"), "", True]) == [5.0, 7.5]


def test_tags_carry_their_stratum_and_rule() -> None:
    """A verdict without its anchor is an opinion; every tag must carry both."""
    import numpy as np
    import pandas as pd

    from ampliconflow.downstream.registry import Context
    from ampliconflow.downstream.tagging import quality_tags

    counts = np.array([[10, 1, 0], [8, 2, 1], [9, 1, 5]], dtype=float)
    samples = pd.DataFrame({"sample_accession": ["S1", "S2", "S3"],
                            "qc_region": ["V4", "V4", "V4"],
                            "env_medium": ["soil"] * 3})
    context = Context(release=None, samples=samples, counts=counts,
                      features=["f1", "f2", "f3"],
                      taxonomy={"f1": {"phylum": "Pseudomonadota", "genus": "A"},
                                "f2": {"phylum": "Acidobacteriota", "genus": "B"},
                                "f3": {"phylum": "Bacillota", "genus": ""}})

    tags = quality_tags(context)["tags"]

    by_metric = {tag["metric"]: tag for tag in tags}
    assert by_metric["post_qc_depth"]["stratum"] == "V4 | soil"
    assert by_metric["post_qc_depth"]["verdict"] == "fail"  # 19 reads against a 10k floor
    assert by_metric["genus_assignment"]["verdict"] == "warn"
    assert all(tag["rule"] and tag["reason"] for tag in tags)


def test_poly_g_is_a_chemistry_warning_not_a_failure() -> None:
    import pandas as pd

    from ampliconflow.downstream.tagging import _poly_g_tag

    assert _poly_g_tag(pd.DataFrame({"qc_poly_g_rate": [0.25, 0.35]}), "x")["verdict"] == "warn"
    assert _poly_g_tag(pd.DataFrame({"qc_poly_g_rate": [0.01]}), "x")["verdict"] == "pass"
    missing = _poly_g_tag(pd.DataFrame({"other": [1]}), "x")
    assert missing["verdict"] == "not_recorded"


def test_the_plain_report_explains_and_embeds(tmp_path) -> None:
    """The report must carry the reading, not only the number, and the figure beside it."""
    from ampliconflow.downstream.plainreport import write_plain_report

    results = [
        {"analysis": "alpha", "status": "ran",
         "result": {"observed_median": 200.0, "shannon_median": 4.5}},
        {"analysis": "dynamics", "status": "skipped", "result": {"skipped": "no repeated subjects"}},
    ]
    svg = tmp_path / "figures" / "alpha_observed.svg"
    svg.parent.mkdir()
    svg.write_text("<svg xmlns='http://www.w3.org/2000/svg'></svg>")

    md, html = write_plain_report(results, tmp_path, {"alpha_observed": svg})
    text = md.read_text()
    page = html.read_text()

    assert "200 features" in text
    assert "Richness counts features" in text
    assert "no repeated subjects" in text
    assert "<svg" in page


def test_alpha_and_beta_get_one_element_per_column(tmp_path) -> None:
    """Each metadata column must get its own element, with a statement per metric."""
    from ampliconflow.downstream.plainreport import write_plain_report

    results = [
        {"analysis": "alpha", "status": "ran", "result": {
            "observed_median": 200.0, "shannon_median": 4.5, "evenness_median": 0.8,
            "by_factor": {"site": {"levels": 3, "n": {"a": 6, "b": 6, "c": 6},
                                   "medians": {}, "tests": {
                                       "shannon": {"p": 0.01, "q": 0.02, "effect": 0.3},
                                       "observed": {"p": 0.2, "q": 0.2, "effect": 0.05}}}}}},
        {"analysis": "permanova", "status": "ran", "result": {"rows": [
            {"factor": "site", "type": "factor", "levels": 3,
             "metrics": {"aitchison": {"r2": 0.2, "p": 0.001},
                         "bray-curtis": {"r2": 0.18, "p": 0.002},
                         "jaccard": {"r2": 0.1, "p": 0.01}}}]}},
    ]

    md, _ = write_plain_report(results, tmp_path, {})
    text = md.read_text()

    assert "Diversity by site" in text
    assert "Shannon measures richness weighted by evenness" in text
    assert "the groups differ on it" in text and "q = 0.020" in text
    assert "Beta diversity by site" in text
    assert "Aitchison measures difference in log-ratios" in text
    assert "R2 0.200, large" in text
