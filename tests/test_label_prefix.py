"""A paper label that names the sample links to the archive's per-run spelling."""

from __future__ import annotations

from ampliconflow.enrich.linking import label_prefix_keys, link_samples
from ampliconflow.enrich.supplements import SupplementTable


def _table(rows):
    return SupplementTable(
        label="Data_Sheet_1.DOCX:table 1",
        caption=None,
        columns=["Sample", "Density"],
        rows=rows,
    )


def test_a_partial_label_finds_the_per_run_spelling():
    samples = {"SAMEA1": {"sample_title": "Pi06d.f"}, "SAMEA2": {"sample_title": "Pi07a.b"}}
    result = link_samples([_table([["Pi06", "0.5"]])], samples)
    assert [link.sample_accession for link in result.links] == ["SAMEA1"]
    assert result.strategies == {"label:prefix": 1}


def test_a_prefix_never_crosses_a_number():
    samples = {"SAMEA1": {"sample_title": "Pi17e.f"}}
    result = link_samples([_table([["Pi1", "0.5"]])], samples)
    assert result.links == []


def test_the_exact_spelling_is_preferred():
    samples = {"SAMEA1": {"sample_title": "Pi06d.f"}, "SAMEA2": {"sample_title": "Pi06"}}
    result = link_samples([_table([["Pi06", "0.5"]])], samples)
    assert [link.sample_accession for link in result.links] == ["SAMEA2"]


def test_the_keys_cut_only_at_a_non_digit_boundary():
    assert "pi06" in label_prefix_keys("Pi06d.f")
    assert "pi1" not in label_prefix_keys("Pi17e.f")
    assert "pi01" in label_prefix_keys("Pi01a.b")


def test_a_cell_with_no_key_at_all_does_not_crash():
    """A separator-only cell yields no key; the prefix guard must not index one."""
    samples = {"SAMEA1": {"sample_title": "Pi06d.f"}}
    result = link_samples([_table([["---", "0.5"]])], samples)
    assert result.links == []
