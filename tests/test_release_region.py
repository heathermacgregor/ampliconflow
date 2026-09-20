"""Tests for the release-level region call (publish.release)."""

from __future__ import annotations

from ampliconflow.publish.release import _modal_value, _single_value


def test_single_value_needs_exactly_one_distinct_call() -> None:
    assert _single_value(["V4", "V4", None]) == "V4"
    assert _single_value(["V4", "V3-V4"]) is None
    assert _single_value([None, None]) is None


def test_modal_value_collapses_a_mixture_to_the_study_call() -> None:
    """The per-run region is an inference; the modal call is what the study is."""
    assert _modal_value(["V1", "V1", "V1-V3", "V3", "V3-V4", "V4"]) == "V1"
    assert _modal_value(["V4", "V4", "V3"]) == "V4"


def test_modal_value_breaks_a_tie_by_the_value_itself() -> None:
    assert _modal_value(["V4", "V3"]) == "V3"
    assert _modal_value([None, None]) is None
