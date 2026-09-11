"""Tests for the metadata response cache and its wiring into the ENA source."""

from __future__ import annotations

from pathlib import Path

import httpx
import respx
from click.testing import CliRunner

from ampliconflow.cache import MetadataCache, cache_key
from ampliconflow.cli import main
from ampliconflow.sources.ena import ENASource
from ampliconflow.sources.raw import RawStore

DAY = 86_400


def test_key_is_stable_and_order_free() -> None:
    assert cache_key("u", {"a": "1", "b": "2"}) == cache_key("u", {"b": "2", "a": "1"})
    assert cache_key("u") != cache_key("u", {"a": "1"})


def test_put_get_and_ttl_expiry(tmp_path: Path) -> None:
    now = [1_000.0]
    store = MetadataCache(tmp_path / "cache", ttl_days=1, clock=lambda: now[0])
    key = cache_key("https://example/x", {"a": "1"})
    store.put(key, "body", url="https://example/x?a=1")
    assert store.get(key) == "body"

    now[0] += 2 * DAY
    assert store.get(key) is None  # stale


def test_clear_and_stats(tmp_path: Path) -> None:
    store = MetadataCache(tmp_path / "cache")
    store.put(cache_key("https://example/a"), "a")
    store.put(cache_key("https://example/b"), "b")
    stats = store.stats()
    assert stats["count"] == 2 and stats["size_bytes"] > 0
    assert store.clear() == 2
    assert store.stats()["count"] == 0


def _handler(request: httpx.Request) -> httpx.Response:
    if request.url.path.endswith("/filereport"):
        return httpx.Response(200, json=[{"accession": dict(request.url.params).get("accession")}])
    return httpx.Response(200, text=f"<ROOT><ID>{request.url.path}</ID></ROOT>")


@respx.mock
def test_source_serves_the_second_fetch_from_the_cache(tmp_path: Path) -> None:
    route = respx.route(host="www.ebi.ac.uk").mock(side_effect=_handler)
    store = MetadataCache(tmp_path / "cache", ttl_days=7)
    source = ENASource(store=RawStore(tmp_path / "raw"), cache=store)

    source.fetch_portal("study", "PRJEB1")
    source.fetch_portal("study", "PRJEB1")

    assert route.call_count == 1  # the second read came from the cache


@respx.mock
def test_without_a_cache_every_fetch_hits_the_network(tmp_path: Path) -> None:
    route = respx.route(host="www.ebi.ac.uk").mock(side_effect=_handler)
    source = ENASource(store=RawStore(tmp_path / "raw"))
    source.fetch_portal("study", "PRJEB1")
    source.fetch_portal("study", "PRJEB1")
    assert route.call_count == 2


def test_cli_cache_show_and_clear(tmp_path: Path) -> None:
    runner = CliRunner()
    show = runner.invoke(main, ["--root", str(tmp_path), "cache"])
    assert show.exit_code == 0, show.output
    assert "entries:" in show.output
    cleared = runner.invoke(main, ["--root", str(tmp_path), "cache", "--clear"])
    assert cleared.exit_code == 0, cleared.output
    assert "cleared" in cleared.output
