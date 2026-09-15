"""The source registry: keys, rate limits, and each source's request shape.

No test touches the network: `httpx.MockTransport` answers every request, so a broken URL or
a dropped key shows up here rather than during a batch.
"""

import json
from pathlib import Path

import httpx

from ampliconflow.enrich import registry
from ampliconflow.enrich.secrets import contact, get_secret, read_secrets


def _client(handler) -> httpx.Client:
    return httpx.Client(transport=httpx.MockTransport(handler))


# --- secrets -----------------------------------------------------------------


def test_read_secrets_parses_key_values(tmp_path: Path):
    path = tmp_path / "secrets.env"
    path.write_text("# a comment\nCORE_API_KEY=abc123\nSPRINGER_OA_API_KEY='quoted'\n\nbroken\n")
    values = read_secrets(path)
    assert values == {"CORE_API_KEY": "abc123", "SPRINGER_OA_API_KEY": "quoted"}


def test_missing_secrets_file_is_empty_not_an_error(tmp_path: Path):
    assert read_secrets(tmp_path / "nope.env") == {}


def test_environment_wins_over_the_file(tmp_path: Path, monkeypatch):
    path = tmp_path / "secrets.env"
    path.write_text("CORE_API_KEY=from-file\n")
    monkeypatch.delenv("CORE_API_KEY", raising=False)
    monkeypatch.setenv("AMPLICONFLOW_SECRETS", str(path))
    assert get_secret("CORE_API_KEY") == "from-file"
    monkeypatch.setenv("CORE_API_KEY", "from-env")
    assert get_secret("CORE_API_KEY") == "from-env"
    assert get_secret("NOT_SET_ANYWHERE") is None


def test_contact_has_a_default_and_an_override(monkeypatch):
    monkeypatch.delenv("AMPLICONFLOW_CONTACT", raising=False)
    assert "@" in contact()
    monkeypatch.setenv("AMPLICONFLOW_CONTACT", "someone@else.org")
    assert contact() == "someone@else.org"


# --- rate limiting -----------------------------------------------------------


def test_rate_limiter_spaces_calls_within_a_source_only():
    clock = {"now": 100.0}
    slept: list[float] = []

    def sleep(seconds: float) -> None:
        slept.append(round(seconds, 2))
        clock["now"] += seconds

    limiter = registry.RateLimiter(clock=lambda: clock["now"], sleep=sleep)
    limiter.wait("a", 5.0)  # first call: no wait
    limiter.wait("a", 5.0)  # same source: waits the remainder
    limiter.wait("b", 5.0)  # a different source: independent
    assert slept == [5.0]


# --- availability ------------------------------------------------------------


def test_keyed_source_is_unavailable_without_its_key(tmp_path, monkeypatch):
    monkeypatch.setenv("AMPLICONFLOW_SECRETS", str(tmp_path / "none.env"))
    monkeypatch.delenv("CORE_API_KEY", raising=False)
    assert registry.SOURCES["core"].available() is False
    assert registry.SOURCES["doaj"].available() is True
    monkeypatch.setenv("CORE_API_KEY", "key")
    assert registry.SOURCES["core"].available() is True


def test_search_all_skips_keyed_sources_and_reports_why(tmp_path, monkeypatch):
    monkeypatch.setenv("AMPLICONFLOW_SECRETS", str(tmp_path / "none.env"))
    monkeypatch.delenv("CORE_API_KEY", raising=False)
    calls = {"n": 0}

    def handler(request: httpx.Request) -> httpx.Response:
        calls["n"] += 1
        return httpx.Response(200, json={"results": []})

    result = registry.search_all(
        "16S amplicon",
        sources=["core", "doaj"],
        client=_client(handler),
        limiter=registry.RateLimiter(),
    )
    assert result["skipped"] == {"core": "no CORE_API_KEY"}
    assert result["sources"]["doaj"]["ok"] is True
    assert calls["n"] == 1  # the keyless source was never called


# --- each source's request shape --------------------------------------------


def test_doaj_parses_hits_and_quotes_the_query():
    seen = {}

    def handler(request: httpx.Request) -> httpx.Response:
        seen["url"] = str(request.url)
        return httpx.Response(
            200,
            json={
                "results": [
                    {
                        "bibjson": {
                            "title": "Soil 16S study",
                            "year": "2019",
                            "identifier": [{"type": "doi", "id": "10.1/abc"}],
                            "journal": {"title": "Soil Journal"},
                            "link": [{"type": "fulltext", "url": "https://example.org/a.pdf"}],
                        }
                    }
                ]
            },
        )

    hits = registry.search_doaj(_client(handler), "petroleum soil")
    assert "petroleum%20soil" in seen["url"]
    assert hits[0].doi == "10.1/abc" and hits[0].pdf == "https://example.org/a.pdf"
    assert hits[0].oa is True


def test_core_sends_the_bearer_token(tmp_path, monkeypatch):
    monkeypatch.setenv("CORE_API_KEY", "secret-key")
    seen = {}

    def handler(request: httpx.Request) -> httpx.Response:
        seen["auth"] = request.headers.get("authorization")
        payload = {"results": [{"title": "T", "doi": "10.1/x", "yearPublished": 2021}]}
        return httpx.Response(200, json=payload)

    hits = registry.search_core(_client(handler), "query")
    assert seen["auth"] == "Bearer secret-key"
    assert hits[0].year == 2021


def test_elsevier_sends_the_api_key_header(tmp_path, monkeypatch):
    monkeypatch.setenv("ELSEVIER_API_KEY", "els-key")
    seen = {}

    def handler(request: httpx.Request) -> httpx.Response:
        seen["key"] = request.headers.get("x-els-apikey")
        return httpx.Response(
            200,
            json={
                "search-results": {
                    "entry": [
                        {
                            "dc:title": "Paper",
                            "prism:doi": "10.1/y",
                            "prism:coverDate": "2025-04-01",
                            "pii": "S000",
                            "prism:publicationName": "Env Poll",
                        }
                    ]
                }
            },
        )

    hits = registry.search_elsevier(_client(handler), "query")
    assert seen["key"] == "els-key"
    assert hits[0].doi == "10.1/y" and hits[0].year == 2025 and hits[0].extra["pii"] == "S000"


def test_unpaywall_resolves_the_best_location():
    def handler(request: httpx.Request) -> httpx.Response:
        assert "email=" in str(request.url)
        return httpx.Response(
            200,
            json={
                "title": "T",
                "doi": "10.1/z",
                "year": 2025,
                "is_oa": True,
                "best_oa_location": {"url_for_pdf": "https://example.org/t.pdf"},
                "oa_locations": [{"a": 1}, {"b": 2}],
            },
        )

    hits = registry.resolve_unpaywall(_client(handler), "10.1/z")
    assert hits[0].oa is True and hits[0].pdf == "https://example.org/t.pdf"
    assert hits[0].extra["locations"] == 2


def test_arxiv_reads_the_atom_feed():
    feed = """<?xml version="1.0"?>
    <feed xmlns="http://www.w3.org/2005/Atom">
      <entry><id>http://arxiv.org/abs/2401.00001v1</id><published>2024-01-01T00:00:00Z</published>
      <title>An amplicon
      paper</title>
      <link href="http://arxiv.org/pdf/2401.00001v1" type="application/pdf"/></entry>
    </feed>"""

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, text=feed, headers={"content-type": "application/atom+xml"})

    hits = registry.search_arxiv(_client(handler), "amplicon")
    assert hits[0].title == "An amplicon paper"
    assert hits[0].year == 2024 and hits[0].pdf.endswith("2401.00001v1")


def test_a_failing_source_does_not_fail_the_fan_out(tmp_path, monkeypatch):
    monkeypatch.setenv("AMPLICONFLOW_SECRETS", str(tmp_path / "none.env"))

    def handler(request: httpx.Request) -> httpx.Response:
        if "doaj" in str(request.url):
            return httpx.Response(500, text="boom")
        return httpx.Response(200, json={"message": {"items": [{"title": ["T"], "DOI": "10.1/a"}]}})

    result = registry.search_all(
        "q", sources=["doaj", "crossref"], client=_client(handler), limiter=registry.RateLimiter()
    )
    assert result["sources"]["doaj"]["ok"] is False
    assert "HTTPStatusError" in result["sources"]["doaj"]["error"]
    assert result["sources"]["crossref"]["ok"] is True
    assert len(result["hits"]) == 1


def test_summary_lists_every_source_with_availability(tmp_path, monkeypatch):
    monkeypatch.setenv("AMPLICONFLOW_SECRETS", str(tmp_path / "none.env"))
    rows = {row["name"]: row for row in registry.summary()}
    assert {"doaj", "arxiv", "biorxiv", "core", "elsevier", "springer", "unpaywall"} <= set(rows)
    assert rows["doaj"]["available"] is True
    assert rows["core"]["available"] is False
    assert json.dumps(rows)  # JSON-serializable, for the CLI and the hit-rate log
