"""A primer pair names the amplicon; a partial read only says where it landed."""

from __future__ import annotations

from ampliconflow.enrich.primer_text import region_for_primers


def test_a_v3_v4_pair_reports_the_region_and_the_amplicon_length() -> None:
    region, span = region_for_primers(["U341F", "806R"])
    assert region == "V3-V4"
    assert span and 400 < span < 520  # 341 to 806 in E. coli numbering


def test_one_primer_is_not_a_pair() -> None:
    assert region_for_primers(["806R"]) == (None, None)


def test_an_unknown_name_is_ignored() -> None:
    assert region_for_primers(["not-a-primer", "also-not"]) == (None, None)
