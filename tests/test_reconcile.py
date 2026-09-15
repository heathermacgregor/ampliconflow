"""Reconciling a paper's tables with a release's samples.

The row count is only a hint; the work is the join. The fixtures are real: the supplement of
the PRJNA1285686 paper names its 12 treatments (S, SB, SC ... SBCPH), and the archive carries
those same words as sample titles, so the join is by attribute rather than by accession.
"""

from ampliconflow.enrich.reconcile import (
    ACCESSION,
    ATTRIBUTE,
    NONE,
    ROW_COUNT,
    SampleIndex,
    best,
    reconcile,
    reconcile_table,
)

TREATMENTS = ["S", "SB", "SC", "SBC", "SP", "SBP", "SCP", "SBCP", "SPH", "SBPH", "SCPH", "SBCPH"]
COLUMNS = ["treatment_id", "soil_type", "engine_oil_volume_mL"]
TABLE = [[name, "loamy", "50"] for name in TREATMENTS]


def _index_with_titles():
    samples = [
        {"sample_accession": f"SAMN{i}", "sample_title": name, "soil_type": "loamy"}
        for i, name in enumerate(TREATMENTS, start=1)
    ]
    runs = [{"run_accession": f"SRR{i}", "sample_accession": f"SAMN{i}"} for i in range(1, 13)]
    return SampleIndex.from_tables(samples, runs)


def test_the_treatment_column_joins_on_the_archive_attribute():
    """The real case: the paper says `S`, the archive says `sample_title: S`."""
    result = reconcile("Table S1", COLUMNS, TABLE, _index_with_titles())
    assert result.how == ATTRIBUTE and result.flagged is True
    assert len(result.matched) == 12
    assert result.confidence == 0.7
    assert result.hints == ["row count equals the sample count"]


def test_a_word_every_sample_carries_joins_nothing():
    """`loamy` is in all 12 samples, so matching it is not evidence."""
    join = next(
        (
            j
            for j in reconcile("T", COLUMNS, TABLE, _index_with_titles()).joins
            if j.name == "soil_type"
        ),
        None,
    )
    assert join is None


def test_accession_column_is_the_strongest_join():
    index = _index_with_titles()
    columns = ["sample_accession", "soil_type"]
    rows = [[f"SAMN{i}", "loamy"] for i in range(1, 13)]
    result = reconcile("Table S2", columns, rows, index)
    assert result.how == ACCESSION and result.confidence == 1.0
    assert len(result.matched) == 12


def test_run_accessions_join_to_their_sample():
    index = _index_with_titles()
    result = reconcile("Table S3", ["run"], [["SRR4"], ["SRR5"], ["SRR6"]], index)
    assert result.how == ACCESSION
    assert set(result.matched) == {"SAMN4", "SAMN5", "SAMN6"}


def test_a_row_count_match_without_a_join_is_only_a_hint():
    index = SampleIndex.from_tables(
        [{"sample_accession": f"SAMN{i}", "sample_title": f"alpha-{i}"} for i in range(1, 13)]
    )
    rows = [[f"TREAT-{letter}", "x"] for letter in "abcdefghijkl"]
    result = reconcile("Table S4", ["treatment", "note"], rows, index)
    assert result.how == ROW_COUNT and result.flagged is True
    assert result.hints == ["row count equals the sample count"]
    assert result.matched == []


def test_a_different_count_without_a_join_is_not_flagged():
    index = SampleIndex.from_tables(
        [{"sample_accession": f"SAMN{i}", "sample_title": f"alpha-{i}"} for i in range(1, 13)]
    )
    rows = [[f"TREAT-{letter}"] for letter in "abcdefghij"]
    result = reconcile("Table S5", ["treatment"], rows, index)
    assert result.how == NONE and result.flagged is False


def test_a_tiny_table_is_never_flagged():
    result = reconcile("Table S6", ["a"], [["1"], ["2"]], _index_with_titles())
    assert result.flagged is False and "too small" in result.note


def test_partial_coverage_is_reported_as_partial():
    index = _index_with_titles()
    result = reconcile("Table S7", ["treatment"], [["S"], ["SB"], ["NOT-A-TREATMENT"]], index)
    assert result.flagged is True and len(result.matched) == 2
    assert "2 of 12 samples joined" in result.note


def test_best_prefers_the_strongest_join_then_the_count_hint():
    index = _index_with_titles()
    accession_table = _Table(
        "accessions", ["sample_accession"], [[f"SAMN{i}"] for i in range(1, 13)]
    )
    attribute_table = _Table("treatments", COLUMNS, TABLE)
    ranked = best([attribute_table, accession_table], index)
    assert ranked is not None and ranked.how == ACCESSION and ranked.label == "accessions"
    assert best([attribute_table], index).how == ATTRIBUTE
    assert best([_Table("empty", ["a"], [])], index) is None


def test_reconcile_table_reads_a_supplement_table_object():
    table = _Table("Table S1", COLUMNS, TABLE)
    result = reconcile_table(table, _index_with_titles())
    assert result.label == "Table S1" and result.flagged is True


class _Table:
    def __init__(self, label, columns, rows):
        self.label, self.columns, self.rows = label, columns, rows
