"""A truncated JSON body from ENA is retried, never trusted or cached (2026-10-14)."""

from __future__ import annotations

from ampliconflow.cache import MetadataCache, cache_key
from ampliconflow.sources import ena

GOOD = '[{"run_accession": "SRR1"}]'
# An array that never closes: what the ENA portal returns when it truncates under load.
BAD = '[\n{"message": "Query: busy"}\n'


class _Resp:
    def __init__(self, text: str) -> None:
        self.text = text
        self.request = type("Req", (), {"url": "https://ena.example/x"})()


def _fake_http(monkeypatch, sequence):
    calls = {"n": 0}

    def fake(client, url, params=None, **kwargs):
        i = min(calls["n"], len(sequence) - 1)
        calls["n"] += 1
        return _Resp(sequence[i])

    monkeypatch.setattr(ena, "http_get", fake)
    return calls


def test_a_truncated_body_is_retried(monkeypatch):
    calls = _fake_http(monkeypatch, [BAD, GOOD])
    payload, _ = ena.ENASource()._get_json("https://ena.example/x", {"format": "json"})
    assert payload == [{"run_accession": "SRR1"}]
    assert calls["n"] == 2


def test_a_truncated_body_is_not_cached(tmp_path, monkeypatch):
    cache = MetadataCache(tmp_path, ttl_days=7)
    calls = _fake_http(monkeypatch, [BAD, GOOD])
    source = ena.ENASource(cache=cache)
    payload, _ = source._get_json("https://ena.example/x", {"format": "json"})
    assert payload == [{"run_accession": "SRR1"}]
    assert calls["n"] == 2
    # The parsed body is cached, so a second call is a hit (no new request).
    again, _ = source._get_json("https://ena.example/x", {"format": "json"})
    assert again == payload
    assert calls["n"] == 2


def test_a_poisoned_cache_entry_is_bypassed(tmp_path, monkeypatch):
    cache = MetadataCache(tmp_path, ttl_days=7)
    cache.put(cache_key("https://ena.example/x", {"format": "json"}), BAD)
    calls = _fake_http(monkeypatch, [GOOD])
    payload, _ = ena.ENASource(cache=cache)._get_json("https://ena.example/x", {"format": "json"})
    assert payload == [{"run_accession": "SRR1"}]
    assert calls["n"] == 1
