"""Reconciling a paper's tables with a release's samples.

The fixture is real: the supplement of the PRJNA1285686 paper, whose treatment table has
exactly as many rows as the study has samples. That is the case the flag exists for.
"""

from ampliconflow.enrich.reconcile import (
    IDS_MATCHED,
    PARTIAL,
    ROW_MISMATCH,
    ROWS_MATCH,
    TOO_SMALL,
    best,
    reconcile,
    table_accessions,
)

SAMPLES = [f"SAMN{i}" for i in range(1, 13)]

# The treatment table as printed in the paper: 12 treatments, S through SBCPH.
TREATMENTS = ["S", "SB", "SC", "SBC", "SP", "SBP", "SCP", "SBCP", "SPH", "SBPH", "SCPH", "SBCPH"]
COLUMNS = ["treatment_id", "soil_type", "soil_mass_kg", "engine_oil_volume_mL",
           "heavy_metal_level", "Ni_spiked_mg_per_kg", "Cu_spiked_mg_per_kg"]
TABLE = [[name, "loamy", "1", "50", "low", "50", "50"] for name in TREATMENTS]


def test_row_count_equals_the_sample_count_is_flagged():
    """The headline ask: x samples, a table with x rows, say so."""
    result = reconcile("Table S1", COLUMNS, TABLE, SAMPLES)
    assert result.rows == 12 and result.samples == 12
    assert result.flag == ROWS_MATCH and result.flagged is True
    assert "row count equals" in result.note


def test_identifiers_in_the_table_win_over_a_bare_count():
    columns = ["sample_accession", "soil_type"]
    rows = [[sample, "loamy"] for sample in SAMPLES]
    result = reconcile("Table S1", columns, rows, SAMPLES)
    assert result.flag == IDS_MATCHED and result.flagged is True
    assert len(result.matched) == 12 and result.missing == []


def test_a_partial_overlap_says_partial():
    rows = [["SAMN1"], ["SAMN2"], ["SAMN999"]]
    result = reconcile("Table S2", ["sample"], rows, SAMPLES)
    assert result.flag == PARTIAL and result.flagged is True
    assert result.matched == ["SAMN1", "SAMN2"]


def test_a_different_row_count_is_reported_as_a_mismatch():
    rows = TABLE[:10]
    result = reconcile("Table S3", COLUMNS, rows, SAMPLES)
    assert result.rows == 10 and result.flag == ROW_MISMATCH and result.flagged is False
    assert "10 rows against 12 samples" in result.note


def test_a_tiny_table_is_not_a_sample_table_even_when_the_count_fits():
    result = reconcile("Table S4", ["a", "b"], [["1", "2"], ["3", "4"]], ["x", "y"])
    assert result.flag == TOO_SMALL and result.flagged is False


def test_run_suffixed_labels_match_their_sample():
    result = reconcile("Table S5", ["sample"], [["ERS1_1"], ["ERS1_2"], ["ERS2"]], ["ERS1", "ERS2"])
    assert result.flag == IDS_MATCHED
    assert sorted(result.matched) == ["ERS1", "ERS2"]


def test_accession_shapes_are_pulled_out_of_any_cell():
    rows = [["blank control", "SAMN0000001; SAMN0000002"], ["notes", "PRJNA999999"]]
    found = table_accessions(rows)
    assert found == ["SAMN0000001", "SAMN0000002", "PRJNA999999"]


def test_best_prefers_identifier_evidence_then_the_count_match():
    identified = ("ids", ["sample"], [[sample] for sample in SAMPLES])
    counted = ("count", COLUMNS, TABLE)
    ranked = best([_Table(*counted), _Table(*identified)], SAMPLES)
    assert ranked is not None and ranked.flag == IDS_MATCHED and ranked.label == "ids"
    assert best([_Table(*counted)], SAMPLES).flag == ROWS_MATCH
    assert best([_Table("no", ["a"], [["1"] * 1] * 12)], SAMPLES) is not None


class _Table:
    def __init__(self, label, columns, rows):
        self.label, self.columns, self.rows = label, columns, rows
