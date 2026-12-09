"""Rules over paper text: design, manipulation and findings, without a model."""

from __future__ import annotations

from ampliconflow.enrich.paper_rules import (
    classify_study,
    clean,
    findings,
    manipulations,
)

TEXT = """
Methods
We conducted an on-field drought simulation using rainout shelters in a long-term field
trial. Each plot received one of two water treatments. We applied drought to half of the
plots for one year and the other half served as controls.

Results
Soil respiration decreased significantly under drought across the whole period. Fungal
richness increased in the drought plots while bacterial richness showed no significant
change. See https://doi.org/10.0000/example for the public dataset.
"""


def test_a_field_trial_is_classified_from_its_own_words() -> None:
    study = classify_study(TEXT)
    assert "field experiment" in study
    assert "rainout" in study["field experiment"].lower()


def test_a_manipulation_needs_an_experimental_cue() -> None:
    changes = manipulations(TEXT)
    assert "drought" in changes


def test_findings_keep_their_direction_and_skip_citations() -> None:
    items = findings(TEXT)
    directions = {item["direction"] for item in items}
    assert "decrease" in directions
    assert all("doi" not in item["sentence"].lower() for item in items)


def test_clean_repairs_hyphen_breaks_and_line_numbers() -> None:
    assert "community" in clean("commu-\nnity 117 structure")
    assert " 117 " not in clean("was 117 applied")
