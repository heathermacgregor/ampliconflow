"""Tests for per-run metadata with provenance (metadata)."""

from __future__ import annotations

import json

from ampliconflow import metadata


def test_add_keeps_provenance() -> None:
    run = metadata.RunMetadata("R1")
    run.add(
        "platform",
        "Illumina MiSeq",
        source=metadata.ARCHIVE,
        retrieved_at="2026-09-10",
        payload_hash="abc",
    )

    item = run.fields["platform"]
    assert item.value == "Illumina MiSeq"
    assert item.provenance.source == metadata.ARCHIVE
    assert item.provenance.retrieved_at == "2026-09-10"
    assert item.provenance.payload_hash == "abc"
    assert run.conflicts == ()


def test_provenance_carries_the_source_url() -> None:
    run = metadata.RunMetadata("R1")
    run.add(
        "platform",
        "MiSeq",
        source=metadata.ARCHIVE,
        source_url="https://www.ebi.ac.uk/ena/browser/api/xml/ERR1",
    )

    item = run.fields["platform"]
    assert item.provenance.source_url == "https://www.ebi.ac.uk/ena/browser/api/xml/ERR1"
    assert item.to_json()["source_url"] == "https://www.ebi.ac.uk/ena/browser/api/xml/ERR1"


def test_none_is_ignored() -> None:
    run = metadata.RunMetadata("R1")
    run.add("platform", None, source=metadata.DETECTED)
    assert run.fields == {}


def test_conflict_is_kept_and_ranked_by_source_order() -> None:
    run = metadata.RunMetadata("R1")
    run.add("platform", "Illumina MiSeq", source=metadata.DETECTED)  # header inference
    run.add("platform", "NextSeq 2000", source=metadata.ARCHIVE)

    # ARCHIVE is preferred for platform, so it becomes primary and DETECTED is kept.
    assert run.value("platform") == "NextSeq 2000"
    assert run.conflicts == ("platform",)
    alternates = run.fields["platform"].alternates
    assert alternates[0][0] == "Illumina MiSeq"
    assert alternates[0][1].source == metadata.DETECTED


def test_equal_value_is_not_a_conflict() -> None:
    run = metadata.RunMetadata("R1")
    run.add("platform", "MiSeq", source=metadata.DETECTED)
    run.add("platform", "MiSeq", source=metadata.ARCHIVE)
    assert run.conflicts == ()


def test_drop_list() -> None:
    assert metadata.should_drop("submission_date")
    assert metadata.should_drop("internal_lab_id")
    assert metadata.should_drop("description")
    assert not metadata.should_drop("library_strategy")
    assert not metadata.should_drop("instrument_model")


def test_payload_hash_is_stable() -> None:
    assert metadata.payload_hash({"b": 1, "a": 2}) == metadata.payload_hash({"a": 2, "b": 1})


def test_from_payload_builds_columns() -> None:
    payload = {
        "identity": {"call": "16S"},
        "verdict": {"subfragment": "V3-V4", "primers": ["806R", "341F"]},
        "instrument": {"platform": None},
        "fingerprint": {"chemistry": "two_channel_sbs"},
        "reads": {"length_mean": 301.4},
        "files": ["a_1.fastq.gz", "a_2.fastq.gz"],
    }
    run = metadata.from_payload(
        "R1", payload, archive={"platform": "Illumina MiSeq", "submission_date": "x"}
    )
    columns = run.columns()

    assert columns["target_gene"] == "16S"
    assert columns["subfragment"] == "V3-V4"
    assert columns["primers"] == ("341F", "806R")
    assert columns["library_layout"] == "paired"
    assert columns["mean_read_length"] == 301.4
    assert columns["platform"] == "Illumina MiSeq"  # archive is preferred for platform
    assert columns["chemistry"] == "two_channel_sbs"
    assert "submission_date" not in columns  # dropped


def test_to_json_is_serialisable() -> None:
    run = metadata.RunMetadata("R1")
    run.add("platform", "MiSeq", source=metadata.ARCHIVE)
    json.dumps(run.to_json())  # must not raise


def test_map_archive_fields_renames_and_drops() -> None:
    mapped = metadata.map_archive_fields(
        {
            "instrument_platform": "ILLUMINA",
            "library_strategy": "AMPLICON",
            "collection_date": "2019-06-01",
            "depth": "5",
            "environment_biome": "soil",
            "read_count": 1234,
            "submission_date": "x",
            "center_name": "y",
            "empty_field": None,
        }
    )

    assert mapped["platform"] == "ILLUMINA"
    assert mapped["library_strategy"] == "AMPLICON"
    assert mapped["depth_m"] == "5"
    assert mapped["environment"] == "soil"
    assert mapped["read_count"] == 1234
    assert "submission_date" not in mapped
    assert "center_name" not in mapped
    assert "empty_field" not in mapped


def test_from_payload_maps_raw_archive_names() -> None:
    run = metadata.from_payload(
        "R1",
        {"identity": {"call": "16S"}},
        archive={
            "instrument_platform": "Illumina",
            "library_strategy": "AMPLICON",
            "submission_date": "x",
        },
    )
    columns = run.columns()

    assert columns["target_gene"] == "16S"
    assert columns["platform"] == "Illumina"
    assert columns["library_strategy"] == "AMPLICON"
    assert "submission_date" not in columns


def test_map_archive_fields_covers_survey_partials() -> None:
    """The ENA column survey named these partial-fill fields as worth carrying."""
    mapped = metadata.map_archive_fields(
        {
            "sample_title": "Soil sample 12",
            "project_name": "Global soil survey",
            "isolation_source": "rhizosphere",
            "altitude": "1200",
            "broad_scale_environmental_context": "terrestrial",
            "local_environmental_context": "grassland",
            "environmental_medium": "soil",
        }
    )
    assert mapped["sample_title"] == "Soil sample 12"
    assert mapped["project_name"] == "Global soil survey"
    assert mapped["isolation_source"] == "rhizosphere"
    assert mapped["altitude_m"] == "1200"
    # first non-null environment synonym wins
    assert mapped["environment"] == "terrestrial"


def test_measurement_fields_are_carried_when_present() -> None:
    """A 0% survey row means 'absent from the sampled studies', not 'never in ENA'."""
    mapped = metadata.map_archive_fields(
        {"ph": "6.4", "temperature": "12", "salinity": "0.1", "elevation": "240"}
    )
    assert mapped["ph"] == "6.4"
    assert mapped["temperature"] == "12"
    assert mapped["salinity"] == "0.1"
    assert mapped["elevation_m"] == "240"


def test_the_declared_instrument_decides_the_chemistry():
    """A 1000-read statistic must not decide a study's method key run by run."""
    from ampliconflow.metadata import ARCHIVE, DETECTED, FIELD_SOURCES

    assert FIELD_SOURCES["chemistry"] == (ARCHIVE, DETECTED)
    assert FIELD_SOURCES["platform"] == (ARCHIVE, DETECTED)
    assert FIELD_SOURCES["subfragment"][0] == DETECTED  # the region is measured, never declared
