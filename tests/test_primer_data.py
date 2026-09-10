"""Tests for the packaged primer snapshot and its loader."""

import re

from ampliconflow.qc import primer_data


def test_snapshot_counts():
    payload = primer_data.load_snapshot()
    assert payload["count"] == 175
    assert payload["unique_names"] == 160
    assert len(primer_data.duplicate_names()) == 13
    assert len(primer_data.primers()) == 175
    assert payload["source"]["revision"] == "de25d93"


def test_name_index_and_variants():
    assert primer_data.get("27F") is not None
    assert len(primer_data.variants("27f")) >= 2  # case-insensitive, variants kept
    assert primer_data.get("not-a-primer") is None
    assert primer_data.variants("not-a-primer") == ()


def test_numeric_fields_normalised():
    for primer in primer_data.primers():
        assert primer.tm is None or isinstance(primer.tm, float)
        assert primer.gc is None or isinstance(primer.gc, float)
        assert primer.length_nt is None or isinstance(primer.length_nt, int)
        assert set(primer.coverage) == {"bacteria", "archaea", "eukarya"}


def test_iupac_table_covers_every_sequence():
    for primer in primer_data.primers():
        unknown = {
            base.upper() for base in primer.seq if base.upper() not in primer_data.IUPAC_TO_REGEX
        }
        assert not unknown, f"{primer.name}: uncovered bases {unknown}"


def test_pattern_matches_known_realisation():
    # 806R = GGACTACHVGGGTATCTAAT; H->A, V->A gives this concrete sequence.
    pattern = primer_data._compile("GGACTACHVGGGTATCTAAT")
    assert isinstance(pattern, re.Pattern)
    match = pattern.search("GGACTACAAGGGTATCTAAT")
    assert match is not None
    assert match.start() == 0
