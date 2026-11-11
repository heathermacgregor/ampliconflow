"""Tests for open-access resolution. No test touches the network."""

from __future__ import annotations

import httpx

from ampliconflow.enrich.access import EUROPE_PMC_XML, OpenAccessResolver


def client_with(handler) -> httpx.Client:
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_europepmc_open_access_comes_back_as_jats_first():
    def handler(request):
        if "europepmc" in request.url.path:
            return httpx.Response(200, json={"resultList": {"result": [{
                "pmcid": "PMC10640626", "inEPMC": "Y", "isOpenAccess": "Y", "license": "cc by",
                "fullTextUrlList": {"fullTextUrl": [
                    {"availabilityCode": "OA", "documentStyle": "PDF", "url": "https://x/y.pdf"}]},
            }]}})
        if "unpaywall" in request.url.host:
            return httpx.Response(200, json={})
        if "semanticscholar" in request.url.host:
            return httpx.Response(200, json={})
        raise AssertionError(f"unexpected call {request.url}")

    resolver = OpenAccessResolver(email="a@b.c", client=client_with(handler))
    found = resolver.candidates(doi="10.1038/s41467-023-43000-z")
    assert found[0].kind == "jats"
    assert found[0].url == EUROPE_PMC_XML.format(pmcid="PMC10640626")
    assert any(c.kind == "pdf" for c in found)
    assert resolver.failures == []


def test_unpaywall_answers_when_europepmc_has_nothing():
    def handler(request):
        if "europepmc" in request.url.path:
            return httpx.Response(200, json={"resultList": {"result": []}})
        if "unpaywall" in request.url.host:
            return httpx.Response(200, json={"best_oa_location": {
                "url_for_pdf": "https://repo.example/paper.pdf", "license": "cc-by",
                "host_type": "repository", "version": "acceptedVersion"}})
        if "semanticscholar" in request.url.host:
            return httpx.Response(200, json={"openAccessPdf": {"url": "https://s2/paper.pdf"}})
        raise AssertionError(f"unexpected call {request.url}")

    resolver = OpenAccessResolver(email="a@b.c", client=client_with(handler))
    found = resolver.candidates(doi="10.1/x")
    assert [c.source for c in found][:2] == ["unpaywall", "semantic-scholar"]
    assert found[0].kind == "pdf"


def test_a_rate_limited_source_is_recorded_and_does_not_stop_the_next():
    def handler(request):
        if "europepmc" in request.url.path:
            return httpx.Response(429, text="slow down")
        if "unpaywall" in request.url.host:
            return httpx.Response(200, json={"best_oa_location": {"url": "https://r/x.pdf",
                                                                 "url_for_pdf": "https://r/x.pdf"}})
        return httpx.Response(200, json={"openAccessPdf": {"url": "https://s/x.pdf"}})

    resolver = OpenAccessResolver(email="a@b.c", client=client_with(handler))
    found = resolver.candidates(doi="10.1/x")
    assert found, "a failing source must not empty the result"
    assert any("europepmc" in f for f in resolver.failures)


def test_a_doi_resolver_is_not_mistaken_for_a_pdf():
    def handler(request):
        if "europepmc" in request.url.path:
            return httpx.Response(200, json={"resultList": {"result": []}})
        if "unpaywall" in request.url.host:
            return httpx.Response(200, json={})
        return httpx.Response(200, json={"openAccessPdf": {"url": "https://doi.org/10.1/x"}})

    from ampliconflow.enrich.access import kind_for

    assert kind_for("https://doi.org/10.1/x") == "landing"
    resolver = OpenAccessResolver(email="a@b.c", client=client_with(handler))
    # a landing page is not a candidate for reading, so nothing is returned
    assert resolver.candidates(doi="10.1/x") == []


def test_no_identifier_is_an_empty_result_not_an_error():
    resolver = OpenAccessResolver(email="a@b.c", client=client_with(lambda r: httpx.Response(500)))
    assert resolver.candidates() == []


def test_duplicate_urls_are_collapsed():
    url = "https://repo.example/paper.pdf"

    def handler(request):
        if "europepmc" in request.url.path:
            return httpx.Response(200, json={"resultList": {"result": [{
                "pmcid": None, "inEPMC": "N",
                "fullTextUrlList": {"fullTextUrl": [
                    {"availabilityCode": "OA", "documentStyle": "PDF", "url": url}]}}]}})
        if "unpaywall" in request.url.host:
            return httpx.Response(200, json={"best_oa_location": {"url_for_pdf": url}})
        return httpx.Response(200, json={"openAccessPdf": {"url": url}})

    resolver = OpenAccessResolver(email="a@b.c", client=client_with(handler))
    found = resolver.candidates(doi="10.1/x")
    assert len(found) == 1
