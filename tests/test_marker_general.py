"""The pre-download text filter honours the expected marker (2026-10-14)."""

from __future__ import annotations

from ampliconflow.qc.marker import foreign_marker, non_16s_marker


def test_expected_marker_keeps_its_own_runs():
    assert foreign_marker("18S rRNA amplicon", "18S") is None
    assert foreign_marker("16S rRNA amplicon", "16S") is None
    assert foreign_marker("plain soil sample", "18S") is None
    assert foreign_marker(None, "18S") is None


def test_a_foreign_marker_is_dropped():
    assert foreign_marker("18S rRNA amplicon", "16S") == "18S"
    assert foreign_marker("16S rRNA amplicon", "18S") == "16S"


def test_non_16s_marker_is_unchanged():
    assert non_16s_marker("18S rRNA amplicon") == "18S"
    assert non_16s_marker("16S rRNA amplicon") is None
