"""Tests for the release-level quality gate (QG-0), no files needed."""

from __future__ import annotations

from ampliconflow.publish.validate import quality_checks


def _calls(**overrides):
    base = dict(
        counts={"features": 3, "reads": 100},
        summary={"reads_per_sample": {"min": 2000, "median": 3000, "max": 4000}},
        runs={"identity": ["16S", "16S"], "qc_passed": [True, True]},
        processing={
            "engine": "vsearch",
            "engine_version": "2.28.1",
            "reference": "gsr-v4.sintax.udb",
            "reference_sha256": "abc",
        },
    )
    base.update(overrides)
    return base


def test_a_good_release_passes() -> None:
    verdict = quality_checks(**_calls())
    assert verdict["passed"] is True
    assert {c["check"] for c in verdict["checks"]} >= {
        "non_empty",
        "min_reads_per_sample",
        "identity_confirmed",
        "qc_pass_rate",
        "engine_recorded",
        "reference_recorded",
    }


def test_a_not_16s_run_fails_identity() -> None:
    verdict = quality_checks(
        **_calls(runs={"identity": ["16S", "not_16S"], "qc_passed": [True] * 2})
    )
    assert verdict["passed"] is False
    assert any(c["check"] == "identity_confirmed" and not c["passed"] for c in verdict["checks"])


def test_a_shallow_sample_fails_the_floor() -> None:
    verdict = quality_checks(**_calls(summary={"reads_per_sample": {"min": 7}}))
    assert verdict["passed"] is False
    assert any(c["check"] == "min_reads_per_sample" and not c["passed"] for c in verdict["checks"])


def test_an_empty_table_fails() -> None:
    verdict = quality_checks(**_calls(counts={"features": 0, "reads": 0}))
    assert verdict["passed"] is False
    assert any(c["check"] == "non_empty" and not c["passed"] for c in verdict["checks"])


def test_a_missing_engine_or_reference_fails() -> None:
    assert quality_checks(**_calls(processing={"engine": None})).get("passed") is False
    no_reference = _calls(processing={"engine": "vsearch", "engine_version": "2.28.1"})
    assert quality_checks(**no_reference).get("passed") is False


def test_qc_pass_rate_floor() -> None:
    runs = {"identity": ["16S"] * 10, "qc_passed": [True] * 8 + [False] * 2}
    verdict = quality_checks(**_calls(runs=runs))
    assert verdict["passed"] is False
    assert any(c["check"] == "qc_pass_rate" and not c["passed"] for c in verdict["checks"])


def test_a_high_chimera_rate_fails() -> None:
    verdict = quality_checks(**_calls(processing={**_calls()["processing"], "chimera_rate": 0.5}))
    assert verdict["passed"] is False
    assert any(c["check"] == "chimera_rate" and not c["passed"] for c in verdict["checks"])


def test_a_low_chimera_rate_passes() -> None:
    verdict = quality_checks(**_calls(processing={**_calls()["processing"], "chimera_rate": 0.02}))
    assert verdict["passed"] is True
    assert any(c["check"] == "chimera_rate" and c["passed"] for c in verdict["checks"])


def test_a_null_comparability_reference_is_not_a_claim() -> None:
    # A marker with no registered reference (ITS, nifH, COI, the functional genes) records
    # null, which is not a claim of comparability, so the gate does not raise the check.
    processing = {**_calls()["processing"], "comparability_reference": None}
    verdict = quality_checks(**_calls(processing=processing))
    assert verdict["passed"] is True
    assert not any(c["check"] == "comparability_reference" for c in verdict["checks"])


def test_a_claimed_comparability_reference_without_a_hash_fails() -> None:
    processing = {**_calls()["processing"], "comparability_reference": "silva.udb"}
    verdict = quality_checks(**_calls(processing=processing))
    assert verdict["passed"] is False
    assert any(
        c["check"] == "comparability_reference" and not c["passed"] for c in verdict["checks"]
    )


def test_a_present_comparability_reference_passes() -> None:
    processing = {
        **_calls()["processing"],
        "comparability_reference": "silva.udb",
        "comparability_reference_sha256": "abc",
    }
    verdict = quality_checks(**_calls(processing=processing))
    assert verdict["passed"] is True


def test_comparability_is_not_checked_when_absent() -> None:
    # An older run does not carry the field, so it is not judged on it.
    verdict = quality_checks(**_calls())
    assert not any(c["check"] == "comparability_reference" for c in verdict["checks"])


def test_unclassified_taxonomy_can_fail_the_release() -> None:
    summary = {
        "reads_per_sample": {"min": 2000},
        "taxonomy": {"unclassified": {"domain": {"features_share": 0.9}}},
    }
    verdict = quality_checks(**_calls(summary=summary, max_unclassified_features=0.5))
    assert verdict["passed"] is False
    assert any(c["check"] == "taxonomy_classified" and not c["passed"] for c in verdict["checks"])


def test_unclassified_taxonomy_is_off_by_default() -> None:
    summary = {
        "reads_per_sample": {"min": 2000},
        "taxonomy": {"unclassified": {"domain": {"features_share": 0.99}}},
    }
    assert quality_checks(**_calls(summary=summary))["passed"] is True


def test_blocking_warnings_can_fail_the_release() -> None:
    summary = {
        "reads_per_sample": {"min": 2000},
        "qc_warnings": {"checks": {"amplicon length": 2}},
    }
    verdict = quality_checks(**_calls(summary=summary, fail_on_warning_checks=("amplicon length",)))
    assert verdict["passed"] is False
    assert any(c["check"] == "gate_warnings" and not c["passed"] for c in verdict["checks"])


def test_non_blocking_warnings_pass() -> None:
    summary = {
        "reads_per_sample": {"min": 2000},
        "qc_warnings": {"checks": {"base quality": 1}},
    }
    verdict = quality_checks(**_calls(summary=summary, fail_on_warning_checks=("amplicon length",)))
    assert verdict["passed"] is True
