"""Tests for the publication finder (Europe PMC, then PubMed), offline."""

import httpx
import pytest
import respx

from ampliconflow.cache import MetadataCache
from ampliconflow.enrich.publications import PublicationFinder, _clean_title, _year
from ampliconflow.errors import SourceError
from ampliconflow.sources.raw import RawStore

EPMC_HIT = {
    "hitCount": 2,
    "resultList": {
        "result": [
            {
                "id": "42576824",
                "pmcid": "PMC13375295",
                "doi": "10.1/abc",
                "title": "Simulated nitrogen deposition",
                "journalTitle": "Soil Biology and Biochemistry",
                "pubYear": "2025",
                "authorString": "Rue et al.",
                "abstractText": "We studied soil.",
                "isOpenAccess": "Y",
            },
            # the same paper again, as the portal sometimes repeats it
            {"id": "42576824", "doi": "10.1/abc", "title": "Simulated nitrogen deposition"},
        ]
    },
}
EPMC_EMPTY = {"hitCount": 0, "resultList": {"result": []}}
PUBMED_SEARCH = {"esearchresult": {"idlist": ["111"]}}
PUBMED_SUMMARY = {
    "result": {
        "111": {
            "title": "A fallback paper",
            "fulljournalname": "Journal of Tests",
            "pubdate": "2024 Jan",
            "authors": [{"name": "Rue"}],
            "articleids": [{"idtype": "doi", "value": "10.2/xyz"}],
        }
    }
}
EPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def _finder(tmp_path, **kwargs):
    return PublicationFinder(
        cache=MetadataCache(tmp_path / "cache"),
        raw=RawStore(tmp_path / "raw"),
        **kwargs,
    )


def test_clean_title_and_year():
    assert _clean_title('Simulated: "nitrogen"  deposition') == "Simulated nitrogen deposition"
    assert _year("2025") == 2025
    assert _year("2024 Jan") == 2024
    assert _year(None) is None


@respx.mock
def test_title_search_parses_dedupes_and_keeps_the_payload(tmp_path):
    def handler(request):
        query = request.url.params.get("query", "")
        return httpx.Response(200, json=EPMC_EMPTY if query.startswith("PRJTEST") else EPMC_HIT)

    route = respx.get(EPMC_SEARCH).mock(side_effect=handler)
    finder = _finder(tmp_path)

    found = finder.find(title="Simulated nitrogen deposition", accession="PRJTEST")

    assert [publication.id for publication in found] == ["42576824"]
    assert found[0].doi == "10.1/abc"
    assert found[0].journal == "Soil Biology and Biochemistry"
    assert found[0].year == 2025
    assert found[0].open_access is True
    assert found[0].provenance["payload_sha256"]
    assert route.call_count == 2  # the accession lookup, then the title lookup


@respx.mock
def test_second_run_is_served_from_the_cache(tmp_path):
    route = respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_HIT))
    finder = _finder(tmp_path)

    finder.find(title="Simulated nitrogen deposition", accession="PRJTEST")
    calls = route.call_count
    finder.find(title="Simulated nitrogen deposition", accession="PRJTEST")

    assert calls == 2
    assert route.call_count == calls  # nothing new went out


@respx.mock
def test_pubmed_fallback_when_europe_pmc_finds_nothing(tmp_path):
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_EMPTY))
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SEARCH)
    )
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SUMMARY)
    )
    finder = _finder(tmp_path)

    found = finder.find(title="A fallback paper", accession="PRJTEST")

    assert [publication.source for publication in found] == ["pubmed"]
    assert found[0].doi == "10.2/xyz"
    assert found[0].year == 2024


@respx.mock
def test_full_text_is_kept_raw(tmp_path):
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_HIT))
    respx.get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13375295/fullTextXML").mock(
        return_value=httpx.Response(200, text="<article><body>text</body></article>")
    )
    finder = _finder(tmp_path)

    found = finder.find(title="Simulated nitrogen deposition", full_text=True)

    assert found and found[0].pmcid == "PMC13375295"
    kept = list((tmp_path / "raw").rglob("fulltext_*.xml"))
    assert kept and "body" in kept[0].read_text()


@respx.mock
def test_a_dead_source_falls_through_to_the_other(tmp_path):
    # Europe PMC is down (503 on every attempt); PubMed still answers.
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(503))
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SEARCH)
    )
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SUMMARY)
    )
    finder = _finder(tmp_path)

    found = finder.find(title="A fallback paper", accession="PRJTEST")

    assert [publication.source for publication in found] == ["pubmed"]
    assert finder.failures  # the dead source is recorded, not hidden


@respx.mock
def test_every_source_down_is_one_clean_error(tmp_path):
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(503))
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(503)
    )
    finder = _finder(tmp_path)

    with pytest.raises(SourceError) as raised:
        finder.find(title="A fallback paper", accession="PRJTEST")

    assert "every source failed" in str(raised.value)
