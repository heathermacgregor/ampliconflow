"""Paper and SI may fill any field; the merge keeps where each value came from."""

from __future__ import annotations

from ampliconflow.enrich.merge import merge_fields, summarise


def test_a_field_the_archive_lacks_is_added_from_the_paper():
    merged = merge_fields({}, "Samples were taken at 15 cm depth from the surface.")
    assert merged["depth"]["value"] == 15.0
    assert merged["depth"]["source"] == "paper"
    assert "15 cm depth" in merged["depth"]["evidence"]


def test_depth_in_metres_becomes_centimetres():
    merged = merge_fields({}, "Cores were collected at 0.5 m below surface.")
    assert merged["depth"]["value"] == 50.0


def test_the_archive_value_stands_and_a_disagreement_is_recorded():
    merged = merge_fields({"ph": 6.4}, "The soil pH was 7.1 in the treated plots.")
    assert merged["ph"]["value"] == 6.4
    assert merged["ph"]["source"] == "archive"
    assert merged["ph"]["conflict"]["paper"] == 7.1
    assert "pH" in merged["ph"]["conflict"]["evidence"]


def test_agreement_is_noted_without_a_conflict():
    merged = merge_fields({"ph": 7.1}, "The soil pH was 7.1.")
    assert merged["ph"]["also_in"] == "paper"
    assert "conflict" not in merged["ph"]


def test_sample_type_is_recognised_from_prose():
    merged = merge_fields({}, "Bulk soil and rhizosphere soil were sampled.")
    assert merged["sample_type"]["value"] in ("bulk soil", "rhizosphere soil")


def test_coordinates_keep_their_sign():
    merged = merge_fields({}, "The site is 34.40 N 132.71 E.")
    assert merged["latitude"]["value"] == 34.4
    assert merged["longitude"]["value"] == 132.71


def test_an_empty_text_adds_nothing():
    assert merge_fields({"depth": 5}, "") == {
        "depth": {"value": 5, "source": "archive", "scope": "sample"}
    }


def test_summarise_counts_additions_and_conflicts():
    merged = merge_fields({"ph": 6.0}, "pH was 7.0. Samples came from 20 cm depth.")
    counts = summarise(merged)
    assert counts["from_paper"] == 1
    assert counts["conflicts"] == 1


def test_a_bare_n_is_not_a_latitude():
    merged = merge_fields({}, "Samples were washed in 0.5 N NaOH for 10 min.")
    assert "latitude" not in merged


def test_an_oven_temperature_is_not_the_sample_temperature():
    merged = merge_fields({}, "The soil was dried at 80 °C overnight, then the DNA was extracted.")
    assert "temperature" not in merged


def test_a_soil_temperature_in_context_is_kept():
    merged = merge_fields({}, "Soil temperature was 12.5 °C at the time of sampling.")
    assert merged["temperature"]["value"] == 12.5


def test_paper_values_are_marked_study_scoped_and_archive_values_sample_scoped():
    merged = merge_fields({"depth": 5}, "Samples came from 20 cm depth.")
    assert merged["depth"]["scope"] == "sample"
    assert merged["depth"]["conflict"]["scope"] == "study"


def test_an_out_of_range_ph_is_dropped():
    merged = merge_fields({}, "pH 114 was recorded by the instrument in error.")
    assert "ph" not in merged


def test_a_lone_hemisphere_letter_is_not_a_coordinate():
    merged = merge_fields({}, "Samples were eluted with 0.5 N NaOH and 0.2 E buffer.")
    assert "latitude" not in merged and "longitude" not in merged


def test_a_coordinate_pair_is_read_together():
    merged = merge_fields({}, "The site is 34.40 N, 132.71 E in Hiroshima.")
    assert merged["latitude"]["value"] == 34.4
    assert merged["longitude"]["value"] == 132.71
