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


def test_the_paper_id_in_the_ena_title_is_what_links():
    """The measured case: a paper prints its samples across the top, R_001 and R_002.

    The archive carries the same id in the sample title, R_001_16S and R_001__ITS. The table
    has to be flipped first (the linker reads rows), and then the row's own marker column
    picks the 16S run over the ITS one. This is the whole recipe for rsos.181693.
    """
    from ampliconflow.enrich.linking import link_artifact

    artifact = {
        "supplement": {
            "tables": [
                {
                    "label": "supp7",
                    "columns": ["OTU", "R_001", "R_002"],
                    "rows": [["P_0510", "12", "0"]],
                }
            ]
        }
    }
    samples = {
        "SAMD00117951": {"sample_title": "R_001_16S", "lat": None, "lon": None},
        "SAMD00117999": {"sample_title": "R_001__ITS", "lat": None, "lon": None},
    }

    payload, summary = link_artifact(artifact, samples)

    assert summary["linked"] == 1
    assert summary["strategies"] == {"label": 1}
    assert "SAMD00117951" in payload
    assert payload["SAMD00117951"]["P_0510"] == "12"
    assert summary["unmatched_samples"] == ["SAMD00117999"]


def test_one_identity_written_several_ways_still_links():
    """Naming differs between a paper and an archive; the label must not have to be identical."""
    from ampliconflow.enrich.linking import label_keys, link_samples
    from ampliconflow.enrich.supplements import SupplementTable

    assert label_keys("R_001_16S")[0] == "r001"
    assert "r1" in label_keys("R_001")                     # leading zeros dropped
    assert "s.1.a.3" in label_keys("S1A3")                 # letter/digit runs kept apart

    table = SupplementTable(label="t", columns=["sample", "value"],
                            rows=[["R1", "7"], ["S_1_A_3", "9"]])
    samples = {
        "SAMN1": {"sample_title": "R_001_16S"},
        "SAMN2": {"sample_title": "S1A3"},
    }
    result = link_samples([table], samples)

    assert {link.sample_accession for link in result.links} == {"SAMN1", "SAMN2"}
    # S_1_A_3 compacts to the archive's own spelling (label); R1 needs the loose key (variant)
    assert result.strategies == {"label": 1, "label:variant": 1}
    assert result.unmatched_samples == []


def test_a_variant_key_never_crosses_to_a_different_sample():
    from ampliconflow.enrich.linking import link_samples
    from ampliconflow.enrich.supplements import SupplementTable

    table = SupplementTable(label="t", columns=["sample", "value"], rows=[["R_10", "1"]])
    samples = {"SAMN1": {"sample_title": "R_001"}, "SAMN2": {"sample_title": "R_010"}}

    result = link_samples([table], samples)

    assert [link.sample_accession for link in result.links] == ["SAMN2"]


def test_the_experiment_and_run_names_are_labels_too():
    """A sample has a title; so has its experiment and its run, and the id can be in any."""
    from ampliconflow.enrich.linking import link_samples
    from ampliconflow.enrich.supplements import SupplementTable

    table = SupplementTable(label="t", columns=["sample", "value"], rows=[["R_001", "3"]])
    samples = {
        "SAMD1": {"sample_title": "root sample one", "experiment_title": "R_001_16S"},
        "SAMD2": {"description": "soil R_002 16S"},
    }

    result = link_samples([table], samples)

    assert [link.sample_accession for link in result.links] == ["SAMD1"]


def test_a_long_description_is_not_treated_as_a_label():
    """A sentence is not a sample name, however often it mentions one."""
    from ampliconflow.enrich.linking import link_samples
    from ampliconflow.enrich.supplements import SupplementTable

    table = SupplementTable(label="t", columns=["sample", "value"], rows=[["R_001", "3"]])
    samples = {
        "SAMD1": {
            "sample_description": "root sample taken from soybean R_001 at the Kyoto field site"
        }
    }

    result = link_samples([table], samples)

    assert result.links == []


def test_a_row_without_numbers_never_costs_a_scan_per_sample():
    """The coordinate fallback is the weakest key; a feature row has no coordinates at all."""
    from ampliconflow.enrich.linking import link_samples
    from ampliconflow.enrich.supplements import SupplementTable

    table = SupplementTable(
        label="feature-table",
        columns=["OTU", "R_001", "R_002"],
        rows=[["P_0510", "12", "0"], ["P_0511", "0", "3"]],
    )
    samples = {f"SAMN{i}": {"sample_title": f"other_{i}", "lat": 1.0, "lon": 2.0} for i in range(200)}

    result = link_samples([table], samples)

    assert result.links == []
    assert len(result.unmatched_rows) == 2


def test_column_headings_come_out_in_one_standard_shape():
    """The same concept must read as one key whichever paper it came from."""
    from ampliconflow.enrich.linking import canonical_column, canonical_columns

    assert canonical_column("Sample ID") == "sample_label"
    assert canonical_column("sample.name") == "sample_label"
    assert canonical_column("SAMPLE_ID") == "sample_label"
    assert canonical_column("Cough Patients samples") == "cough_patients_samples"
    assert canonical_column("50") == "column_50"          # a bare number is named, not left as 50
    assert canonical_column("") == "unnamed"
    assert canonical_column("Treatment") == "treatment"
    assert canonical_column("Dry mass") == "biomass"
    assert canonical_columns(["Sample", "sample"]) == ["sample_label", "sample_label_1"]


def test_the_payload_is_keyed_by_the_canonical_names_and_keeps_the_mapping():
    from ampliconflow.enrich.linking import link_artifact
    from ampliconflow.enrich.supplements import SupplementTable

    artifact = {
        "supplement": {
            "tables": [
                {
                    "label": "t",
                    "columns": ["Sample ID", "Treatment", "50"],
                    "rows": [["R_001", "green", "34"]],
                }
            ]
        }
    }
    samples = {"SAMD1": {"sample_title": "R_001_16S"}}

    payload, summary = link_artifact(artifact, samples)

    assert payload["SAMD1"] == {"sample_label": "R_001", "treatment": "green", "column_50": "34"}
    assert summary["columns"]["t"] == {
        "Sample ID": "sample_label",
        "Treatment": "treatment",
        "50": "column_50",
    }


def test_an_identifier_heading_is_left_as_the_paper_printed_it():
    """P_0510 and R_001 are names, not headings to normalise."""
    from ampliconflow.enrich.linking import canonical_column

    assert canonical_column("P_0510") == "P_0510"
    assert canonical_column("R_001") == "R_001"
    assert canonical_column("1101:11673:24346") == "1101:11673:24346"
