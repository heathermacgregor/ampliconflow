"""Every marker the text detector knows has rules, and 16S keeps the behaviour it has today."""

from ampliconflow.qc import marker


def test_every_named_marker_has_rules() -> None:
    for label in marker.MARKERS:
        assert label in marker.RULES, f"{label} is named by the text detector but has no rules"


def test_16s_keeps_todays_behaviour() -> None:
    rules = marker.RULES["16S"]
    assert rules.signature is True
    assert rules.evidence == ("primer", "alignment", "signature")
    assert rules.region_scheme == "ecoli-vregion"
    assert rules.reference == "gsr-full"


def test_variable_markers_have_no_signature_step() -> None:
    for label in ("ITS", "COI", "nifH", "amoA", "nosZ", "18S"):
        rules = marker.RULES[label]
        assert rules.signature is False, label
        assert "signature" not in rules.evidence, label


def test_rules_for_an_unknown_label_is_none() -> None:
    assert marker.rules_for("not-a-marker") is None


def test_a_marker_named_in_text_has_rules() -> None:
    assert marker.non_16s_marker("COI sequencing of soil") == "COI"
    assert marker.non_16s_marker("16S rRNA gene amplicon") is None


def test_resolve_marker_refuses_an_unknown_label() -> None:
    import pytest

    from ampliconflow.errors import ConfigError

    assert marker.resolve_marker(None).label == "16S"
    assert marker.resolve_marker("COI").label == "COI"
    with pytest.raises(ConfigError, match="unknown marker"):
        marker.resolve_marker("no-such-marker")


def test_a_marker_names_its_registered_reference() -> None:
    # The identity check aligns against the marker own reference; markers whose call rests
    # on primers alone (COI, the functional genes without one) keep None.
    assert marker.RULES["16S"].reference == "gsr-full"
    assert marker.RULES["ITS"].reference == "unite"
    assert marker.RULES["nifH"].reference == "nifh"
    assert marker.RULES["COI"].reference is None
    assert marker.RULES["rpoB"].reference is None
