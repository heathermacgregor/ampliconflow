"""Tests for the non-16S marker gate (qc.marker) and the accession role (enrich.publications)."""

from __future__ import annotations

from ampliconflow.enrich.publications import accession_role
from ampliconflow.qc.marker import markers_from_text, non_16s_marker


def test_a_chitinase_run_is_named_from_its_own_text():
    text = "454 GS FLX Titanium sequencing: Chitinases in diverse lake habitats"
    assert non_16s_marker(text) == "chitinase"
    assert markers_from_text(text) == ["chitinase"]


def test_a_16s_run_that_mentions_the_marker_is_not_dropped():
    # A 16S survey of chitinolytic communities is a 16S survey.
    text = "16S rRNA gene in diverse lake habitats, chitinase-degrading community"
    assert non_16s_marker(text) is None


def test_plain_english_its_is_not_a_marker():
    assert non_16s_marker("Sequencing of soil samples, its replicates and controls") is None
    assert non_16s_marker("ITS1 and ITS2 spacer amplicons") == "ITS"


def test_several_markers_are_all_reported():
    assert markers_from_text("nifH and 18S amplicons") == ["18S", "nifH"]


def test_an_absent_field_says_nothing():
    assert non_16s_marker(None) is None
    assert markers_from_text("") == []


def test_declared_accession_reads_as_declared():
    text = (
        "Data availability. Raw reads have been deposited in the ENA under BioProject "
        "PRJEB24081."
    )
    assert accession_role(text, "PRJEB24081") == "declared"


def test_reused_accession_reads_as_reused():
    # The spent-nuclear-fuel paper's own sentence about PRJNA188932.
    text = (
        "Filtered 16S rRNA gene amplicon libraries were retrieved from the Sequence Read "
        "Archive (SRA) through NCBI for representation of the following environmental "
        "communities: lake habitats (accession number PRJNA188932; ...)."
    )
    assert accession_role(text, "PRJNA188932") == "reused"


def test_a_paper_that_never_names_the_accession():
    assert accession_role("No accession here.", "PRJNA1") == "absent"
