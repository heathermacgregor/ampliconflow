"""Tests for what a paper's text says about the protocol and the sampling sites."""

from ampliconflow.enrich.protocols import (
    article_facts,
    extract_coordinates,
    extract_protocol,
    methods_from_jats,
)

ARTICLE = (
    '<article xmlns:xlink="http://www.w3.org/1999/xlink"><body>'
    '<sec sec-type="methods"><title>Methods</title>'
    "<p>PowerSoil kit, 515f-R806, 30 cycles.</p></sec>"
    "<sec><title>Data availability</title><p>Reads: PRJNA851447. Code: github.com/x</p></sec>"
    "<sec><title>Results</title><p>Chloroflexi dominated.</p></sec>"
    "<table-wrap><label>Table S1</label><caption><p>Sample metadata</p></caption>"
    "<thead><tr><th>sample</th><th>depth</th></tr></thead>"
    "<tbody><tr><td>A</td><td>1 m</td></tr><tr><td>B</td><td>6 m</td></tr></tbody></table-wrap>"
    "<fig><caption><p>Site map at 35.5 N, 106.5 W</p></caption></fig>"
    "<supplementary-material><p>qvae031_Supplemental_Files</p></supplementary-material>"
    '<ext-link xlink:href="https://zenodo.org/record/1">zenodo</ext-link>'
    "</body></article>"
)

ABSTRACT = (
    "DNA was extracted with the DNeasy PowerSoil kit. Amplicons were produced with KAPA HiFi "
    "polymerase and primers 515F and 806R targeting the V4 region, 30 cycles. Samples were "
    "collected at 37.182 N, 91.174 W in the Ozark hills."
)
ALIASED = "Amplified with 515MCR and 926R."


def test_extracts_the_named_protocol_fields():
    fields = extract_protocol(ABSTRACT, source_url="https://europepmc.org/x")

    assert "PowerSoil" in fields["extraction_kit"].value
    assert fields["polymerase"].value.lower().startswith("kapa hifi")
    assert fields["subfragment"].value == "V4"
    assert fields["pcr_cycles"].value == 30
    # matched by the snapshot's names: 806R, and U515F, which papers print as 515F
    assert set(fields["primers"].value) == {"806R", "U515F"}


def test_every_field_carries_its_provenance():
    fields = extract_protocol(ABSTRACT, source_url="https://europepmc.org/x")

    for field in fields.values():
        assert field.provenance.source == "publication"
        assert len(field.provenance.payload_hash) == 64
        assert field.provenance.source_url == "https://europepmc.org/x"


def test_a_snapshot_name_in_the_text_is_matched():
    fields = extract_protocol(ALIASED)
    assert set(fields["primers"].value) == {"515MCR", "926R"}


def test_nothing_is_invented():
    assert extract_protocol("") == {}
    # a paper that says none of this yields none of it
    assert extract_protocol("We sequenced some soil and wrote about the weather.") == {}


def test_coordinates_in_both_printed_forms():
    dms = extract_coordinates(ABSTRACT)
    assert (dms[0].latitude, dms[0].longitude) == (37.182, -91.174)

    decimal = extract_coordinates("Site A latitude: 59.33258 longitude: 18.0649 (Baltic)")
    assert (decimal[0].latitude, decimal[0].longitude) == (59.33258, 18.0649)

    assert extract_coordinates("no coordinates here") == []
    assert extract_coordinates("point 99.0 N, 200.0 E") == []  # out of range is dropped


def test_methods_are_read_from_the_jats_sections():
    xml = (
        "<article><front><abstract><p>abstract</p></abstract></front><body>"
        '<sec sec-type="materials|methods"><p>DNeasy PowerSoil, 515MCR/926R, 30 cycles.</p></sec>'
        "<sec><title>Results</title><p>Chloroflexi.</p></sec>"
        "</body></article>"
    )
    text = methods_from_jats(xml)
    assert "PowerSoil" in text and "515MCR" in text
    assert "Chloroflexi" not in text


def test_a_heading_is_enough_when_the_publisher_typed_nothing():
    xml = (
        "<article><body><sec><title>Sampling and DNA extraction</title>"
        "<p>PowerSoil kit.</p></sec></body></article>"
    )
    assert "PowerSoil" in methods_from_jats(xml)


def test_no_methods_and_broken_xml_yield_nothing():
    only_results = "<article><body><sec><title>Results</title><p>x</p></sec></body></article>"
    assert methods_from_jats(only_results) == ""
    assert methods_from_jats("<article><body>truncated") == ""


def test_degrees_minutes_seconds_are_read():
    # the form papers actually print GPS in (PRJNA851447's methods, verbatim)
    text = (
        "GPS coordinates: 35\u00b0 58\u2019 28\u201d N "
        "106\u00b0 32\u2019 33\u201d W, 2589 m elevation"
    )
    found = extract_coordinates(text)
    assert found
    assert abs(found[0].latitude - 35.9744) < 0.001
    assert abs(found[0].longitude - (-106.5425)) < 0.001


def test_a_direction_first_primer_name_is_matched():
    # "515f-R806": the paper prints the direction first, and 515f without its U marker
    fields = extract_protocol("amplified using 515f-R806 primers (Bates et al. 2011)")
    assert fields["primers"].value == ["806R", "U515F"]


def test_a_universality_prefix_is_dropped_for_matching():
    # the snapshot names it U515F; papers print 515F, so the leading marker is dropped
    fields = extract_protocol("amplified using 515f only")
    assert fields["primers"].value == ["U515F"]


def test_a_name_the_snapshot_does_not_carry_is_not_invented():
    fields = extract_protocol("amplified using 999X only")
    assert "primers" not in fields


def test_article_facts_reads_what_the_xml_holds():
    facts = article_facts(ARTICLE)

    assert "PowerSoil" in facts.methods
    assert facts.tables[0].label == "Table S1"
    assert facts.tables[0].caption == "Sample metadata"
    assert facts.tables[0].columns == ["sample", "depth"]
    assert facts.tables[0].rows == [["A", "1 m"], ["B", "6 m"]]
    assert facts.captions == ["Site map at 35.5 N, 106.5 W"]
    assert facts.links == ["https://zenodo.org/record/1"]
    assert facts.supplements == ["qvae031_Supplemental_Files"]
    assert facts.data_availability and "PRJNA851447" in facts.data_availability
    # the gap is stated, not hidden
    assert facts.unread and "not fetched" in facts.unread[0]


def test_a_table_without_a_header_still_keeps_its_rows():
    xml = (
        "<article><body><table-wrap><tbody><tr><td>a</td></tr>"
        "</tbody></table-wrap></body></article>"
    )
    facts = article_facts(xml)
    assert facts.tables[0].rows == [["a"]]
    assert facts.tables[0].columns == []


def test_broken_xml_yields_empty_facts_not_an_exception():
    facts = article_facts("<article><body>truncated")
    assert facts.methods == "" and facts.tables == [] and facts.supplements == []
