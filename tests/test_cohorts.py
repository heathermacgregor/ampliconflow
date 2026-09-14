"""Tests for method cohorts (qc.cohorts)."""

from __future__ import annotations

from ampliconflow.models import QcVerdict, TargetGene
from ampliconflow.qc import cohorts


def verdict(run: str, subfragment: str | None, primers: tuple[str, ...]) -> QcVerdict:
    return QcVerdict(
        run_accession=run,
        target_gene=TargetGene.RRNA_16S,
        primers=list(primers),
        subfragment=subfragment,
        passed=True,
    )


def test_single_method_is_not_mixed() -> None:
    verdicts = [verdict(f"R{i}", "V4", ("806R", "U515F")) for i in range(4)]
    report = cohorts.cohort_report(verdicts)

    assert report.mixed is False
    assert report.total_runs == 4
    assert len(report.groups) == 1
    assert report.uncomparable_runs() == ()
    assert "do not aggregate" not in cohorts.evidence_lines(report)[0]


def test_two_methods_are_reported_separately() -> None:
    verdicts = [verdict(f"V4_{i}", "V4", ("806R", "U515F")) for i in range(6)]
    verdicts += [verdict("V34_1", "V3-V4", ("341F", "806R"))]
    report = cohorts.cohort_report(verdicts)

    assert report.mixed is True
    assert len(report.groups) == 2
    assert len(report.groups[report.dominant]) == 6
    lines = cohorts.evidence_lines(report)
    assert "2 method group(s)" in lines[0]
    assert "do not aggregate" in lines[0]


def test_tiny_groups_are_named_not_dropped() -> None:
    verdicts = [verdict(f"V4_{i}", "V4", ("806R", "U515F")) for i in range(20)]
    verdicts += [verdict("ODD_1", "V3-V4", ("341F", "806R"))]
    report = cohorts.cohort_report(verdicts)

    uncomparable = report.uncomparable_runs()
    assert uncomparable == ("ODD_1",)
    assert any("cannot be compared directly" in line for line in cohorts.evidence_lines(report))


def test_verdicts_without_a_call_group_together() -> None:
    verdicts = [
        QcVerdict(run_accession="X1", passed=False),
        QcVerdict(run_accession="X2", passed=False),
    ]
    report = cohorts.cohort_report(verdicts)

    assert report.total_runs == 2
    assert report.mixed is False
    assert "unknown" in report.dominant.label  # type: ignore[union-attr]


def test_platform_and_chemistry_split_the_key() -> None:
    a = verdict("A1", "V4", ("806R", "U515F"))
    a.platform = "Illumina MiSeq"
    a.chemistry = "4-channel SBS"
    b = verdict("B1", "V4", ("806R", "U515F"))
    b.platform = "Illumina NextSeq 500"
    b.chemistry = "2-channel SBS"

    report = cohorts.cohort_report([a, b])

    assert report.mixed is True
    assert len(report.groups) == 2  # same region, different instrument chemistry


def test_region_coverage_reports_unknown_region_runs() -> None:
    known = verdict("K1", "V4", ("806R", "U515F"))
    unknown = verdict("U1", None, ())

    report = cohorts.cohort_report([known, unknown])

    assert report.region_coverage == 0.5
    assert any("region known for 50%" in line for line in cohorts.evidence_lines(report))
