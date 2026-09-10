"""Tests for the probeBase fetcher (all network mocked; sockets disabled)."""

from pathlib import Path

import httpx
import pytest
import respx
from click.testing import CliRunner

from ampliconflow.cli import main
from ampliconflow.refs import probebase

FIXTURES = Path(__file__).parent / "fixtures"
LIST_HTML = (FIXTURES / "probebase_list.html").read_text(encoding="utf-8")
EXPORT_CSV = (FIXTURES / "probebase_export.csv").read_text(encoding="utf-8")
DETAIL_HTML = (FIXTURES / "probebase_detail.html").read_text(encoding="utf-8")


def test_parse_filter_options():
    options = probebase.parse_filter_options(LIST_HTML)
    assert options["target_rna"]["16S"] == "16"
    assert options["is_primer"]["Yes"] == "True"
    assert options["category"]["acetogenic bacteria"] == "4"


def test_resolve_filters_maps_labels_to_values():
    options = probebase.parse_filter_options(LIST_HTML)
    resolved = probebase.resolve_filters(options, target_rna="16S", is_primer=True)
    assert resolved == {"target_rna": "16", "is_primer": "True"}


def test_resolve_filters_rejects_unoffered_value():
    options = {"target_rna": {"16S": "16"}}
    with pytest.raises(ValueError, match="not offered"):
        probebase.resolve_filters(options, target_rna="23S")


def test_parse_probe_ids_from_links():
    ids = probebase.parse_probe_ids(LIST_HTML)
    assert ids == {"Aqua828": "2", "Bact531R": "63"}


def test_parse_export_rows():
    rows = probebase.parse_export(EXPORT_CSV)
    assert [r.name for r in rows] == ["Bact531R", "Aqua828"]
    assert rows[0].is_primer is True
    assert rows[0].is_fish is False
    assert rows[1].is_fish is True
    assert rows[0].target_rrna == "16S"


def test_parse_detail_fields_and_sequence():
    detail = probebase.parse_detail(DETAIL_HTML)
    assert detail.accession == "pB-2"
    assert detail.sequence == "GCAAGCCGTCCAACAACC"  # 5'-/3' and spaces stripped
    assert detail.length_nt == 18
    assert detail.gc_percent == 61.0
    assert detail.position == "828-845"
    assert detail.target_rrna == "16S"


@respx.mock
def test_update_snapshot_without_sequences(tmp_path):
    respx.get(url__regex=r"https://probebase\.net/lists/probes/$").mock(
        return_value=httpx.Response(200, text=LIST_HTML)
    )
    respx.get(url__regex=r"https://probebase\.net/lists/probes/\?.+").mock(
        return_value=httpx.Response(200, text=EXPORT_CSV)
    )
    out = tmp_path / "snapshot.json"
    payload = probebase.update_snapshot(out, target_rrna="16S", primers_only=True)
    assert payload["count"] == 2
    assert payload["with_sequences"] is False
    assert payload["source"]["filters"] == {"target_rna": "16", "is_primer": "True"}
    assert out.exists()
    again = probebase.read_snapshot(out)
    assert again["count"] == 2
    assert "sha256" in payload


@respx.mock
def test_update_snapshot_with_sequences(tmp_path):
    respx.get(url__regex=r"https://probebase\.net/lists/probes/$").mock(
        return_value=httpx.Response(200, text=LIST_HTML)
    )
    respx.get(url__regex=r"https://probebase\.net/lists/probes/\?.+").mock(
        return_value=httpx.Response(200, text=EXPORT_CSV)
    )
    respx.get(url__regex=r"https://probebase\.net/results/\d+/").mock(
        return_value=httpx.Response(200, text=DETAIL_HTML)
    )
    out = tmp_path / "snapshot.json"
    payload = probebase.update_snapshot(
        out,
        target_rrna="16S",
        primers_only=True,
        with_sequences=True,
        limit=1,
        detail_delay_s=0.0,
    )
    assert payload["count"] == 1
    assert payload["with_sequences"] is True
    assert payload["details_missing"] == []
    entry = payload["entries"][0]
    assert entry["detail"]["sequence"] == "GCAAGCCGTCCAACAACC"


def test_cli_refs_info_reads_bundled_snapshot():
    result = CliRunner().invoke(main, ["refs", "info"])
    assert result.exit_code == 0
    assert "entries: 175" in result.output
