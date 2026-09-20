"""A linked paper row is the paper speaking about that sample, not the archive."""

from __future__ import annotations

from ampliconflow.enrich.merge import merge_fields, summarise


def test_a_linked_cell_is_the_paper_and_names_its_table():
    merged = merge_fields(
        {"sample_accession": "S1"},
        "",
        paper_fields={"ph": ("5.1", "Data_Sheet_1.DOCX:table 1")},
    )
    assert merged["ph"]["source"] == "paper"
    assert merged["ph"]["scope"] == "sample"
    assert merged["ph"]["evidence"] == "Data_Sheet_1.DOCX:table 1"
    assert summarise(merged)["from_paper"] == 1


def test_the_archive_value_stands_when_the_table_disagrees():
    merged = merge_fields(
        {"ph": "6.0"}, "", paper_fields={"ph": ("5.1", "table 1")}
    )
    assert merged["ph"]["value"] == "6.0"
    assert merged["ph"]["source"] == "archive"
    assert merged["ph"]["conflict"]["paper"] == "5.1"
    assert summarise(merged)["conflicts"] == 1


def test_agreement_is_recorded_not_duplicated():
    merged = merge_fields({"ph": "5.1"}, "", paper_fields={"ph": ("5.1", "table 1")})
    assert merged["ph"]["also_in"] == "paper"
    assert summarise(merged)["from_paper"] == 0


def test_a_bare_value_needs_no_evidence_key():
    merged = merge_fields({}, "", paper_fields={"ph": "5.1"})
    assert merged["ph"]["source"] == "paper"
    assert merged["ph"]["evidence"] is None
