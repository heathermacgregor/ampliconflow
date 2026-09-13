"""Tests for linking a paper's sample table to the study's samples."""

from ampliconflow.enrich.linking import (
    excel_serial_to_date,
    link_samples,
    normalise_label,
)
from ampliconflow.enrich.supplements import SupplementTable

SAMPLES = {
    "SAMN29227870": {
        "sample_title": "Neg-DOC-2-Fun",
        "sample_alias": "MCT44_Fun",
        "lat": "35.88",
        "lon": "-106.3116",
        "collection_date": "2019-08",
    },
    "SAMN29227862": {
        "sample_title": "S17-Norm-1-Fun",
        "sample_alias": "MCT36_Fun",
        "lat": "35.88",
        "lon": "-106.3109",
        "collection_date": "2019-08",
    },
}


def test_labels_normalise_across_spellings():
    assert normalise_label("Neg-DOC-2-Fun") == normalise_label("Neg.DOC.2")
    assert normalise_label("S17-Norm-1-Fun") == normalise_label("S17.Norm.1")
    assert normalise_label("16S rRNA") == "16srrna"


def test_an_excel_serial_becomes_a_date():
    assert excel_serial_to_date("43300") == "2018-07-19"
    assert excel_serial_to_date("2019-08") is None
    assert excel_serial_to_date("5") is None  # out of the plausible range


def test_a_row_links_by_accession_first():
    table = SupplementTable(label="t.xlsx", columns=["id", "depth"], rows=[["SAMN29227870", "1 m"]])
    result = link_samples([table], SAMPLES)
    assert [(link.sample_accession, link.strategy) for link in result.links] == [
        ("SAMN29227870", "accession")
    ]


def test_a_row_links_by_normalised_label():
    # the paper prints dots, the archive uses dashes and a gene suffix
    table = SupplementTable(
        label="t.xlsx", columns=["SampleID", "Treatment"], rows=[["Neg.DOC.2", "Weekly"]]
    )
    result = link_samples([table], SAMPLES)
    assert result.links[0].sample_accession == "SAMN29227870"
    assert result.links[0].strategy == "label"


def test_a_row_links_by_coordinates_when_there_is_no_label():
    table = SupplementTable(
        label="soils.xlsx",
        columns=["Location", "Latitude", "Longitude"],
        rows=[["Nageezi", "35.88", "-106.3109"]],
    )
    result = link_samples([table], SAMPLES)
    assert result.links[0].sample_accession == "SAMN29227862"
    assert result.links[0].strategy == "coordinates"


def test_what_does_not_link_is_reported():
    table = SupplementTable(label="t.xlsx", columns=["id"], rows=[["unknown-row"]])
    result = link_samples([table], SAMPLES)

    assert result.links == []
    assert result.unmatched_samples == ["SAMN29227862", "SAMN29227870"]
    assert result.unmatched_rows == ["t.xlsx:1"]


def test_a_sample_links_once_and_a_row_twice_is_not_a_second_link():
    table = SupplementTable(
        label="t.xlsx",
        columns=["SampleID"],
        rows=[["Neg.DOC.2"], ["Neg.DOC.2"], ["S17.Norm.1"]],
    )
    result = link_samples([table], SAMPLES)
    assert len(result.links) == 2
    assert result.strategies == {"label": 2}
