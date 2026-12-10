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
    verdicts += [verdict(f"V34_{i}", "V3-V4", ("341F", "806R")) for i in range(6)]
    report = cohorts.cohort_report(verdicts)

    assert report.mixed is True
    assert len(report.groups) == 2
    assert len(report.groups[report.dominant]) == 6
    lines = cohorts.evidence_lines(report)
    assert "2 method group(s)" in lines[0]
    assert "do not aggregate" in lines[0]


def test_a_tiny_region_group_is_merged_and_says_so() -> None:
    """One odd run used to become its own table; it now stays in the table, and the report
    states that the split was refused."""
    verdicts = [verdict(f"V4_{i}", "V4", ("806R", "U515F")) for i in range(20)]
    verdicts += [verdict("ODD_1", "V3-V4", ("341F", "806R"))]
    report = cohorts.cohort_report(verdicts)

    assert report.mixed is False
    assert report.split_suppressed is True
    assert len(next(iter(report.tables.values()))) == 21
    assert report.uncomparable_runs() == ()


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


def test_a_fingerprint_chemistry_does_not_split_a_cohort() -> None:
    """Chemistry read off the bases is a guess about the instrument, not a fact about the
    library. Measured on the Lawrencium run, it split one study into four 'methods'."""
    # The archive declared nothing, so every run carries a fingerprint class instead.
    verdicts = [
        QcVerdict(
            run_accession=f"R{i}",
            target_gene=TargetGene.RRNA_16S,
            subfragment="V4",
            chemistry=chemistry,
            chemistry_source="detected_from_reads",
            passed=True,
        )
        for i, chemistry in enumerate(
            [
                "short-read SBS, fixed-length kit",
                "short-read SBS, fixed-length kit",
                "two-channel SBS (NextSeq/NovaSeq/MiniSeq class)",
            ]
        )
    ]

    report = cohorts.cohort_report(verdicts)

    assert report.mixed is False and len(report.groups) == 1
    assert len(report.groups[report.dominant]) == 3
    assert dict(report.fingerprint_chemistry) == {
        "short-read SBS, fixed-length kit": 2,
        "two-channel SBS (NextSeq/NovaSeq/MiniSeq class)": 1,
    }
    lines = cohorts.evidence_lines(report)
    assert any("annotated, never used to split" in line for line in lines)


def test_a_declared_chemistry_still_splits_a_cohort() -> None:
    """Two libraries prepared differently are two methods, and the archive says so."""
    first = QcVerdict(
        run_accession="A1",
        target_gene=TargetGene.RRNA_16S,
        subfragment="V4",
        chemistry="MiSeq v3 2x300",
        chemistry_source="archive_metadata",
        passed=True,
    )
    second = QcVerdict(
        run_accession="B1",
        target_gene=TargetGene.RRNA_16S,
        subfragment="V4",
        chemistry="MiSeq v2 2x250",
        chemistry_source="archive_metadata",
        passed=True,
    )

    report = cohorts.cohort_report([first, second])

    assert report.mixed is True and len(report.groups) == 2
    assert report.fingerprint_chemistry == ()


def test_region_label_excludes_the_platform() -> None:
    """One region on two instruments is one region; the platform is not part of the name.

    The corpus read PRJEB100807 as two regions because the release file name carried the
    instrument class (`v4` and `v4-short-read-...`). The region is the identity; the platform
    is a qualifier.
    """
    key = cohorts.MethodKey(
        target_gene="16S", subfragment="V4", platform="Illumina MiSeq", chemistry="4-channel SBS"
    )

    assert key.region_label == "16S V4"
    assert key.platform_label == "Illumina MiSeq / 4-channel SBS"
    assert cohorts.MethodKey(target_gene="16S", subfragment=None).region_label == (
        "16S region unknown"
    )


def test_group_ids_only_qualify_a_shared_region() -> None:
    """A region unique to one group is named by the region; two groups sharing it are
    distinguished by the platform, which is the only time the platform enters a name."""
    a = cohorts.MethodKey("16S", "V4", "Illumina MiSeq", "4-channel SBS")
    b = cohorts.MethodKey("16S", "V4", "Illumina NextSeq 500", "2-channel SBS")
    c = cohorts.MethodKey("16S", "V3-V4", None, None)

    ids = cohorts.group_ids([a, b, c])

    assert ids[c] == "16S V3-V4"
    assert ids[a].startswith("16S V4 [") and ids[b].startswith("16S V4 [")
    assert ids[a] != ids[b]
    assert cohorts.group_ids([c])[c] == "16S V3-V4"


def test_dominant_region_and_region_shares_collapse_run_noise() -> None:
    """A study whose runs disagree on an inferred region is still one study, and the mixture
    is reported rather than implied."""
    verdicts = [
        verdict("R1", "V4", ("806R", "U515F")),
        verdict("R2", "V4", ("806R", "U515F")),
        verdict("R3", "V3-V4", ("341F", "806R")),
    ]

    report = cohorts.cohort_report(verdicts)

    assert report.dominant_region == "V4"
    assert report.region_shares() == {"V4": 2 / 3, "V3-V4": 1 / 3}


def test_region_shares_names_an_unknown_region_rather_than_dropping_it() -> None:
    verdicts = [verdict("R1", None, ()), verdict("R2", "V4", ("806R", "U515F"))]

    shares = cohorts.cohort_report(verdicts).region_shares()

    assert shares == {"region unknown": 0.5, "V4": 0.5}


def test_an_unbalanced_inferred_region_does_not_split_the_tables() -> None:
    """An inferred region with a handful of runs on one side is run noise, not a method."""
    verdicts = [
        verdict("R1", "V4", ("806R", "U515F")),
        verdict("R2", "V4", ("806R", "U515F")),
        verdict("R3", "V4", ("806R", "U515F")),
        verdict("R4", "V4", ("806R", "U515F")),
        verdict("R5", "V4", ("806R", "U515F")),
        verdict("R6", "V4", ("806R", "U515F")),
        verdict("R7", "V3-V4", ("341F", "806R")),
    ]

    groups = cohorts.table_groups(verdicts)

    assert len(groups) == 1
    report = cohorts.cohort_report(verdicts)
    assert report.split_suppressed is True
    assert "unbalanced" in (report.split_reason or "")


def test_a_balanced_inferred_region_still_splits() -> None:
    verdicts = ([verdict(f"A{i}", "V4", ("806R", "U515F")) for i in range(10)]
                + [verdict(f"B{i}", "V3-V4", ("341F", "806R")) for i in range(10)])

    groups = cohorts.table_groups(verdicts)

    assert len(groups) == 2


def test_one_declared_region_no_longer_splits_off_a_small_group() -> None:
    """One declaration outvoted twenty inferred runs; the counts now win unless two regions
    are declared."""
    small = verdict("B1", "V3-V4", ("341F", "806R"))
    small = small.model_copy(update={"subfragment_source": "declared"})
    verdicts = ([verdict(f"A{i}", "V4", ("806R", "U515F")) for i in range(20)] + [small])

    groups = cohorts.table_groups(verdicts)

    assert len(groups) == 1


def test_one_declared_region_does_not_split_off_a_few_inferred_runs() -> None:
    """The pattern behind 843 split releases: one declaration outvoted the counts."""
    verdicts = []
    for i in range(8):
        v = verdict(f"A{i}", "V4", ("806R", "U515F"))
        verdicts.append(v.model_copy(update={"subfragment_source": "declared"}))
    verdicts += [verdict(f"B{i}", "V5", ("907R", "U515F")) for i in range(3)]

    report = cohorts.cohort_report(verdicts)

    assert report.mixed is False
    assert len(report.tables) == 1
    assert len(report.groups) == 2  # the runs still report their own regions
    assert report.split_suppressed is True


def test_two_declared_regions_still_split_even_when_one_is_small() -> None:
    verdicts = []
    for i in range(8):
        v = verdict(f"A{i}", "V4", ("806R", "U515F"))
        verdicts.append(v.model_copy(update={"subfragment_source": "declared"}))
    for i in range(2):
        v = verdict(f"B{i}", "V3-V4", ("341F", "806R"))
        verdicts.append(v.model_copy(update={"subfragment_source": "declared"}))

    report = cohorts.cohort_report(verdicts)

    assert report.mixed is True
    assert len(report.groups) == 2
