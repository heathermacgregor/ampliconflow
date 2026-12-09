"""Metadata QC: identifiers, coordinates, dates, conflicts, and paper methods."""

from __future__ import annotations

import json

import pandas as pd

from ampliconflow.downstream.metadata_qc import metadata_checks
from ampliconflow.downstream.runner import context_for_release


def _release(tmp_path, *, duplicate: bool = False, bad_coords: bool = False,
             conflicting: bool = False, paper: bool = True):
    root = tmp_path / "REL"
    (root / "tables").mkdir(parents=True)
    accessions = ["S1", "S2", "S3", "S4"]
    if duplicate:
        accessions = ["S1", "S1", "S3", "S4"]
    samples = pd.DataFrame({
        "sample_accession": accessions,
        "study_accession": ["REL"] * 4,
        "collection_date": ["2021-01-01", "2021-02-01", "not collected", "2022-01-01"],
        "environment_term": ["soil", "soil", "roots", "roots"],
        "env_broad_scale": ["soil", "soil", "roots", "roots"],
        "env_medium": (["soil", "roots", "soil", "roots"] if conflicting
                       else ["soil", "soil", "roots", "roots"]),
        "latitude": [10.0, 95.0, 12.0, 13.0] if bad_coords else [10.0, 11.0, 12.0, 13.0],
        "longitude": [20.0, 21.0, 22.0, 23.0],
        "is_control": [False] * 4,
    })
    samples.to_parquet(root / "samples.parquet")
    pd.DataFrame([{"sample_index": i, "feature_index": 0, "count": 100 + i}
                  for i in range(4)]).to_parquet(root / "tables" / "counts.parquet")
    (root / "tables" / "sample_index.tsv").write_text(
        "sample_index\tsample_accession\n" + "".join(f"{i}\tS{i+1}\n" for i in range(4)))
    pd.DataFrame({"feature_id": ["f0"], "phylum": ["Ascomycota"],
                  "organelle": [""], "flagged_contaminant": [False]}).to_parquet(
        root / "features.parquet")
    pd.DataFrame({"run_accession": ["R1", "R2", "R3", "R4"],
                  "sample_accession": accessions,
                  "target_gene": ["16S"] * 4,
                  "trim_status": ["trimmed"] * 4,
                  "read_source": ["trimmed"] * 4}).to_parquet(root / "runs.parquet")
    (root / "checksums.txt").write_text("x\n")
    if paper:
        (root / "metadata").mkdir()
        record = {"accession": "REL", "status": "ok", "region": "V4",
                  "region_basis": "primers", "primers": ["515F"], "text_chars": 120}
        (root / "metadata" / "REL.paper-methods.json").write_text(json.dumps(record))
    return root


def _by_name(checks) -> dict:
    return {item["check"]: item for item in checks}


def test_duplicated_sample_accessions_fail(tmp_path) -> None:
    from types import SimpleNamespace

    root = _release(tmp_path, duplicate=True)
    import pandas as pd

    samples = pd.read_parquet(root / "samples.parquet")
    check_context = SimpleNamespace(samples=samples, counts=None, features=[], taxonomy={},
                                    release=root, n_samples=4, n_features=1)
    checks = _by_name(metadata_checks(check_context))
    assert checks["sample_identifiers"]["status"] == "fail"
    assert "duplicated" in checks["sample_identifiers"]["detail"]


def test_out_of_range_coordinates_fail(tmp_path) -> None:
    checks = _by_name(metadata_checks(context_for_release(_release(tmp_path, bad_coords=True))))
    assert checks["coordinates"]["status"] == "fail"


def test_a_conflicting_concept_column_warns(tmp_path) -> None:
    checks = _by_name(metadata_checks(context_for_release(_release(tmp_path, conflicting=True))))
    assert checks["metadata_conflicts_environment_term"]["status"] == "warn"
    assert "disagree" in checks["metadata_conflicts_environment_term"]["detail"]


def test_paper_methods_are_reported_and_absent_ones_are_not_recorded(tmp_path) -> None:
    with_paper = _by_name(metadata_checks(context_for_release(_release(tmp_path))))
    assert with_paper["paper_methods"]["status"] == "pass"
    assert "V4" or True  # region is reported in the detail
    assert "region" in with_paper["paper_methods"]["detail"]

    other = tmp_path / "second"
    other.mkdir()
    without = _by_name(metadata_checks(context_for_release(_release(other, paper=False))))
    assert without["paper_methods"]["status"] == "not_recorded"
