"""Tests for the MIxS-lite controlled environment vocabulary (offline)."""

from __future__ import annotations

from ampliconflow import vocab


def test_every_term_is_envo_and_every_alias_resolves():
    for label, term in vocab.TERMS.items():
        assert term.iri.startswith("http://purl.obolibrary.org/obo/ENVO_"), label
        assert term.curie.startswith("ENVO:"), label
    assert set(vocab.ALIASES.values()) <= set(vocab.TERMS)


def test_an_exact_label_matches():
    assert vocab.canonical("soil").curie == "ENVO:00001998"


def test_an_alias_matches():
    assert vocab.canonical("seawater").label == "sea water"


def test_case_and_punctuation_are_normalised():
    assert vocab.canonical("  Sea   Water ").label == "sea water"


def test_the_longest_whole_word_phrase_wins():
    assert vocab.canonical("forest soil sample").label == "forest soil"
    assert vocab.canonical("marine sediment from the shelf").label == "marine sediment"


def test_a_substring_is_not_a_match():
    assert vocab.canonical("airway swab") is None


def test_a_tie_is_ambiguous_and_stays_unknown():
    assert vocab.canonical("rock and soil") is None


def test_unrecognised_text_is_unknown():
    assert vocab.canonical("some laboratory blank") is None
    assert vocab.canonical(None) is None
    assert vocab.canonical("") is None


def test_match_takes_the_first_recognisable_candidate():
    assert vocab.match(None, "", "seawater").label == "sea water"
