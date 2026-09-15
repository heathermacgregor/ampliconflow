"""Tests for the subfragment checker (qc.subfragment)."""

from __future__ import annotations

from ampliconflow.qc import subfragment


def test_primer_position_prefers_the_snapshot() -> None:
    # 806R is in the packaged probeBase snapshot at 787-808.
    assert subfragment.primer_position("806R") == (787, 808)


def test_primer_position_falls_back_for_common_primers() -> None:
    assert subfragment.primer_position("515F") == (515, 534)
    assert subfragment.primer_position("341F") == (341, 357)
    assert subfragment.primer_position("not-a-primer") is None


def test_identify_subfragment_for_common_pairs() -> None:
    assert subfragment.identify_subfragment(["515F", "806R"]) == "V4"
    assert subfragment.identify_subfragment(["341F", "806R"]) == "V3-V4"
    assert subfragment.identify_subfragment(["27F", "338R"]) == "V1-V2"


def test_identify_subfragment_collapses_wide_spans() -> None:
    # 27F to 806R covers V1 through V4; the label is the conventional range.
    assert subfragment.identify_subfragment(["27F", "806R"]) == "V1-V4"


def test_identify_subfragment_needs_two_known_primers() -> None:
    assert subfragment.identify_subfragment(["27F"]) is None
    assert subfragment.identify_subfragment([]) is None
    assert subfragment.identify_subfragment(["not-a-primer", "also-not"]) is None


def test_max_span_guard_rejects_impossible_pairs() -> None:
    # 27F to 806R spans about 800 bp of E. coli coordinates.
    assert subfragment.identify_subfragment(["27F", "806R"], max_span=1200) == "V1-V4"
    assert subfragment.identify_subfragment(["27F", "806R"], max_span=300) is None
    # A short V4 pair still fits well inside a 300 bp cap.
    assert subfragment.identify_subfragment(["515F", "806R"], max_span=450) == "V4"


def test_region_for_positions_and_expected_lengths() -> None:
    assert subfragment.region_for_positions(576, 682) == ("V4",)
    assert subfragment.expected_amplicon("V4") == (250, 350)
    assert subfragment.amplicon_length_ok("V4", 300) is True
    assert subfragment.amplicon_length_ok("V4", 1000) is False
    assert subfragment.amplicon_length_ok("unknown-region", 300) is False


def test_full_length_check() -> None:
    assert subfragment.is_full_length(1500) is True
    assert subfragment.is_full_length(300) is False


def test_single_forward_primer_uses_a_known_direction() -> None:
    # 515F alone, a 292 bp read, is bounded forward to V4 (direction from the fallback table).
    label, confidence = subfragment.identify_subfragment_scored(
        ["515F"], allow_single=True, read_length=292
    )
    assert label == "V4"
    assert confidence == subfragment.SINGLE_PRIMER_CONFIDENCE


def test_single_reverse_primer_uses_a_known_direction() -> None:
    # 806R alone, a 292 bp read, is bounded backward to V4.
    label, confidence = subfragment.identify_subfragment_scored(
        ["806R"], allow_single=True, read_length=292
    )
    assert label == "V4"
    assert confidence == subfragment.SINGLE_PRIMER_CONFIDENCE


def test_single_primer_needs_the_length_to_fit() -> None:
    # A 150 bp read is too short for V4's expected amplicon (250-350), so no call.
    assert subfragment.identify_subfragment(["515F"], allow_single=True, read_length=150) is None


def test_single_primer_needs_opt_in() -> None:
    # Without allow_single, one primer is never enough, however the length fits.
    assert subfragment.identify_subfragment(["515F"], read_length=292) is None
    assert subfragment.identify_subfragment_scored(["515F"], read_length=292) == (None, 0.0)


def test_pair_confidence_is_higher_than_single() -> None:
    label, confidence = subfragment.identify_subfragment_scored(["515F", "806R"])
    assert label == "V4"
    assert confidence == subfragment.PAIR_CONFIDENCE
    assert confidence > subfragment.SINGLE_PRIMER_CONFIDENCE


def test_a_pair_must_match_the_fragment_that_was_sequenced():
    """One fwd/rev set is definite, and a pair that cannot be the library's pair is dropped.

    Measured on the Lawrencium run: a 341F read plus a conserved-site reverse hit voted "V3"
    over the real V3-V4 pair, only because its span was narrower. The fragment that was
    sequenced (the merged read) rules that pair out.
    """
    from ampliconflow.qc.subfragment import identify_subfragment_scored

    names = ["341F", "806R", "515F"]

    blind, _ = identify_subfragment_scored(names)
    guarded, confidence = identify_subfragment_scored(names, observed_length=465)

    assert blind == "V3"              # the spurious narrow pair wins the tie
    assert guarded == "V3-V4"         # ruled out by the fragment that was sequenced
    assert confidence >= 0.9


def test_a_single_forward_reverse_set_is_the_call():
    from ampliconflow.qc.subfragment import identify_subfragment_scored

    label, confidence = identify_subfragment_scored(["341F", "806R"], observed_length=465)

    assert label == "V3-V4"
    assert confidence >= 0.9
