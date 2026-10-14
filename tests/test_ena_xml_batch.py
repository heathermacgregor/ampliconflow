"""One unknown accession must not fail the whole study (2026-10-14)."""

from __future__ import annotations

import httpx

from ampliconflow.sources import ena


def _fake_parse(text: str):
    return [{"accession": a, "attributes": {}, "xml": "<x/>"} for a in text.split(",") if a]


def test_a_missing_accession_is_skipped_not_fatal(monkeypatch):
    # Three samples in one batch; SAMN2 is unknown, so the whole-batch request 404s.

    def fake_get(self, url, params=None):
        batch = url.rsplit("/", 1)[-1].split(",")
        if "SAMN2" in batch:
            resp = httpx.Response(404, request=httpx.Request("GET", url))
            raise httpx.HTTPStatusError("404", request=resp.request, response=resp)
        return ",".join(batch), url

    monkeypatch.setattr(ena, "parse_sample_xml", _fake_parse)
    monkeypatch.setattr(ena.ENASource, "_get", fake_get)
    monkeypatch.setattr(ena.ENASource, "_keep", lambda self, *a, **k: None)

    samples = ena.ENASource().fetch_samples_xml(["SAMN1", "SAMN2", "SAMN3"], batch=3)
    assert sorted(s.accession for s in samples) == ["SAMN1", "SAMN3"]


def test_a_whole_batch_that_succeeds_is_unchanged(monkeypatch):
    def fake_get(self, url, params=None):
        return url.rsplit("/", 1)[-1], url

    monkeypatch.setattr(ena, "parse_sample_xml", _fake_parse)
    monkeypatch.setattr(ena.ENASource, "_get", fake_get)
    monkeypatch.setattr(ena.ENASource, "_keep", lambda self, *a, **k: None)

    samples = ena.ENASource().fetch_samples_xml(["SAMN1", "SAMN3"], batch=3)
    assert sorted(s.accession for s in samples) == ["SAMN1", "SAMN3"]
