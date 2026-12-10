"""The trim stage leaves a record on every path, including the ones where it did nothing."""

from __future__ import annotations

from ampliconflow.qc.stats import QC_STAT_COLUMNS, qc_stats_from
from ampliconflow.qc.trim import TrimStats, TrimValidation, trim_decision


def _stats(reads: int = 1000, trimmed: int = 0) -> TrimStats:
    return TrimStats(source="a", destination="b", reads=reads, trimmed=trimmed,
                     unchanged=reads - trimmed, empty=0, removed_5_total=20 * trimmed,
                     removed_3_total=0, leader_trimming=False)


def _validation(passed: bool, residual: float = 0.01) -> TrimValidation:
    return TrimValidation(state_before="present", state_after="absent" if passed else "present",
                          median_before=300.0, median_after=280.0, length_shift=20.0,
                          residual_rate=residual, passed=passed, evidence=("e",))


def test_disabled_trimming_says_so_rather_than_saying_nothing() -> None:
    out = trim_decision(enabled=False, ran=False, reused=False, stats=None, validation=None)
    assert out["status"] == "skipped_disabled"
    assert "--no-trim" in out["reason"]


def test_reused_output_is_distinguishable_from_a_skip() -> None:
    out = trim_decision(enabled=True, ran=False, reused=True, stats=None, validation=None)
    assert out["status"] == "skipped_existing"
    assert "reused" in out["reason"]


def test_a_trim_that_removed_nothing_still_explains_itself() -> None:
    out = trim_decision(enabled=True, ran=True, reused=False, stats=_stats(),
                        validation=_validation(True))
    assert out["status"] == "trimmed"
    assert out["reads_changed"] == 0
    assert "nothing was removed" in out["reason"]


def test_a_residual_primer_is_reported_as_such() -> None:
    out = trim_decision(enabled=True, ran=True, reused=False, stats=_stats(trimmed=10),
                        validation=_validation(False, residual=0.4))
    assert out["status"] == "trimmed_residual"
    assert out["residual_primer_rate"] == 0.4


def test_a_failure_is_recorded_not_raised() -> None:
    out = trim_decision(enabled=True, ran=True, reused=False, stats=_stats(),
                        validation=None, error="OSError: disk")
    assert out["status"] == "failed"
    assert "OSError" in out["reason"]


def test_the_columns_exist_and_carry_the_decision() -> None:
    for name in ("qc_read_source", "qc_trim_status", "qc_trim_reason",
                 "qc_trim_reads_changed", "qc_trim_residual_rate"):
        assert name in QC_STAT_COLUMNS
    report = {"trim_decision": {"status": "trimmed_existing", "reason": "r",
                               "reads_changed": 5, "residual_primer_rate": 0.02},
              "engine_input": "/scratch/ERR1.trimmed.fastq.gz"}
    stats = qc_stats_from(report)
    assert stats["qc_trim_status"] == "trimmed_existing"
    assert stats["qc_trim_reads_changed"] == 5
    assert stats["qc_read_source"] == "trimmed"


def test_a_read_without_a_primer_prefix_skips_the_classifier(monkeypatch) -> None:
    """The classifier is the expensive part of trimming; most reads cannot need it."""
    from ampliconflow.qc import structure, trim

    def explode(_sequence):
        raise AssertionError("classify_read should not run for a non-primer read")

    monkeypatch.setattr(structure, "classify_read", explode)
    result = trim.trim_read("TTTT" + "A" * 60)
    assert result.action == trim.TRIM_UNCHANGED


def test_a_read_with_a_primer_prefix_still_reaches_the_classifier(monkeypatch) -> None:
    from ampliconflow.qc import structure, trim

    called = {"n": 0}
    real = structure.classify_read

    def counted(sequence):
        called["n"] += 1
        return real(sequence)

    monkeypatch.setattr(structure, "classify_read", counted)
    trim.trim_read("CCTACGGGAGGCAGCAG" + "A" * 40)
    assert called["n"] == 1
