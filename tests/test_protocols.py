"""Tests for what a paper's text says about the protocol and the sampling sites."""

from ampliconflow.enrich.protocols import extract_coordinates, extract_protocol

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
    # matched by the packaged snapshot's names; 515F is not one of them (515MCR is)
    assert set(fields["primers"].value) == {"806R"}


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
