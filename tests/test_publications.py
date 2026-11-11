"""Tests for the publication finder (Europe PMC, then PubMed), offline."""

import io
import zipfile

import httpx
import pytest
import respx

from ampliconflow.cache import MetadataCache
from ampliconflow.enrich.publications import Publication, PublicationFinder, _clean_title, _year, link_confidence
from ampliconflow.enrich.review import Review, load_review, merge_review, save_review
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
ENA_XML = "https://www.ebi.ac.uk/ena/browser/api/xml/PRJTEST"
# An ENA study record as its XML really looks, with the submitting organization and no
# paper attached: the center_name is what confirms a later scored title match.
ENA_STUDY = (
    '<?xml version="1.0" encoding="UTF-8"?>'
    '<STUDY_SET><STUDY accession="PRJTEST" center_name="University of Rue">'
    "<IDENTIFIERS><PRIMARY_ID>PRJTEST</PRIMARY_ID></IDENTIFIERS>"
    "<TITLE>Simulated nitrogen deposition</TITLE></STUDY></STUDY_SET>"
)
# A study whose submitters attached a paper: the archive declares the PMID itself.
ENA_DECLARED = ENA_STUDY.replace(
    "</STUDY></STUDY_SET>",
    "<XREF_LINK><DB>PUBMED</DB><ID>999</ID></XREF_LINK></STUDY></STUDY_SET>",
)


NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
OPENALEX = "https://api.openalex.org/works"
CROSSREF = "https://api.crossref.org/works"
# A BioProject record with no paper attached and one submitting organization.
EMPTY_BIOPROJECT = (
    '<RecordSet><DocumentSummary uid="1"><Project><ProjectID>'
    '<ArchiveID accession="PRJTEST" archive="NCBI" id="1"/></ProjectID></Project>'
    '<Submission><Description><Organization role="owner" type="institute">'
    "<Name>University of Rue</Name></Organization></Description></Submission>"
    "</DocumentSummary></RecordSet>"
)


def _ena_route(payload: str = ENA_STUDY):
    return respx.get(ENA_XML).mock(return_value=httpx.Response(200, text=payload))


def _ncbi_route(payload: str = EMPTY_BIOPROJECT):
    return respx.get(NCBI_EFETCH).mock(return_value=httpx.Response(200, text=payload))


def _loose_ok():
    """The two extra indexes answer, with nothing: enough for a test that misses."""
    respx.get(OPENALEX).mock(return_value=httpx.Response(200, json={"results": []}))
    respx.get(CROSSREF).mock(return_value=httpx.Response(200, json={"message": {"items": []}}))


def _xlsx(sheet: list[list[str]]) -> bytes:
    """A one-sheet XLSX, minimal but valid enough for the reader."""
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    values: list[str] = []
    for row in sheet:
        for cell in row:
            if cell and cell not in values:
                values.append(cell)
    shared = f'<sst xmlns="{ns}">' + "".join(f"<si><t>{v}</t></si>" for v in values) + "</sst>"
    body = "".join(
        f'<row r="{r}">'
        + "".join(
            f'<c r="{chr(64 + c)}{r}" t="s"><v>{values.index(cell)}</v></c>'
            for c, cell in enumerate(row, 1)
            if cell
        )
        + "</row>"
        for r, row in enumerate(sheet, 1)
    )
    payload = io.BytesIO()
    with zipfile.ZipFile(payload, "w") as archive:
        archive.writestr("xl/sharedStrings.xml", shared)
        archive.writestr(
            "xl/workbook.xml",
            f'<workbook xmlns="{ns}"><sheets><sheet name="T1"/></sheets></workbook>',
        )
        archive.writestr(
            "xl/worksheets/sheet1.xml",
            f'<worksheet xmlns="{ns}"><sheetData>{body}</sheetData></worksheet>',
        )
    return payload.getvalue()


_SUPPLEMENT_XLSX = _xlsx([["sample", "depth"], ["A", "1 m"]])


def _supplement_zip() -> bytes:
    payload = io.BytesIO()
    with zipfile.ZipFile(payload, "w") as archive:
        archive.writestr("table.xlsx", _SUPPLEMENT_XLSX)
    return payload.getvalue()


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

    _ena_route(ENA_STUDY)
    _ncbi_route()
    route = respx.get(EPMC_SEARCH).mock(side_effect=handler)
    finder = _finder(tmp_path)

    found = finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )

    assert [publication.id for publication in found] == ["42576824"]
    assert found[0].doi == "10.1/abc"
    assert found[0].journal == "Soil Biology and Biochemistry"
    assert found[0].year == 2025
    assert found[0].open_access is True
    assert found[0].provenance["payload_sha256"]
    assert route.call_count == 2  # the accession lookup, then the title lookup


@respx.mock
def test_second_run_is_served_from_the_cache(tmp_path):
    _ena_route(ENA_STUDY)
    _ncbi_route()
    route = respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_HIT))
    finder = _finder(tmp_path)

    finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )
    calls = route.call_count
    finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )

    assert calls == 2
    assert route.call_count == calls  # nothing new went out


@respx.mock
def test_pubmed_fallback_when_europe_pmc_finds_nothing(tmp_path):
    _ena_route(ENA_STUDY)
    _ncbi_route()
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_EMPTY))
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SEARCH)
    )
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SUMMARY)
    )
    finder = _finder(tmp_path)

    found = finder.find(
        title="A fallback paper", accession="PRJTEST", full_text=False, supplements=False
    )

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

    found = finder.find(title="Simulated nitrogen deposition", full_text=True, supplements=False)

    assert found and found[0].pmcid == "PMC13375295"
    kept = list((tmp_path / "raw").rglob("fulltext_*.xml"))
    assert kept and "body" in kept[0].read_text()


@respx.mock
def test_a_dead_source_falls_through_to_the_other(tmp_path):
    # Europe PMC is down (503 on every attempt); PubMed still answers.
    _ena_route()
    _ncbi_route()
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(503))
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SEARCH)
    )
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi").mock(
        return_value=httpx.Response(200, json=PUBMED_SUMMARY)
    )
    finder = _finder(tmp_path)

    found = finder.find(
        title="A fallback paper", accession="PRJTEST", full_text=False, supplements=False
    )

    assert [publication.source for publication in found] == ["pubmed"]
    assert finder.failures  # the dead source is recorded, not hidden


@respx.mock
def test_every_source_down_is_one_clean_error(tmp_path):
    respx.get(ENA_XML).mock(return_value=httpx.Response(503))
    respx.get(NCBI_EFETCH).mock(return_value=httpx.Response(503))
    respx.get(OPENALEX).mock(return_value=httpx.Response(503))
    respx.get(CROSSREF).mock(return_value=httpx.Response(503))
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(503))
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(503)
    )
    finder = _finder(tmp_path)

    with pytest.raises(SourceError) as raised:
        finder.find(
            title="A fallback paper", accession="PRJTEST", full_text=False, supplements=False
        )

    assert "every source failed" in str(raised.value)


JATS = (
    "<article><front><abstract><p>An abstract that names no kit.</p></abstract></front><body>"
    '<sec sec-type="materials|methods"><title>Materials and methods</title>'
    "<p>DNA was extracted with the DNeasy PowerSoil kit and amplified with 515MCR and 926R "
    "for 30 cycles at site 37.182 N, 91.174 W.</p></sec>"
    "<sec><title>Results</title><p>Chloroflexi dominated.</p></sec>"
    "<sec><title>References</title><p>Smith 2019 used the MoBio kit.</p></sec>"
    "<sec><title>Data availability</title><p>Reads: PRJNA851447</p></sec>"
    "<table-wrap><label>Table S1</label><caption><p>Sample metadata</p></caption>"
    "<thead><tr><th>sample</th><th>depth</th></tr></thead>"
    "<tbody><tr><td>A</td><td>1 m</td></tr></tbody></table-wrap>"
    "<supplementary-material><p>Supplemental_Files</p></supplementary-material>"
    "</body></article>"
)


@respx.mock
def test_the_methods_are_read_from_the_full_text(tmp_path):
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_HIT))
    respx.get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13375295/fullTextXML").mock(
        return_value=httpx.Response(200, text=JATS)
    )
    finder = _finder(tmp_path)

    found = finder.find(title="Simulated nitrogen deposition", full_text=True, supplements=False)

    methods = found[0].methods
    assert methods and "PowerSoil" in methods
    assert "Chloroflexi" not in methods  # results are not methods
    assert "Smith 2019" not in methods  # a kit named in a reference is not ours

    # the rest of the article rides along: its table, its supplement pointer, its
    # data-availability statement, and an honest note that the supplement was not fetched
    article = found[0].article
    assert article is not None
    assert article.tables[0].rows == [["A", "1 m"]]
    assert article.supplements == ["Supplemental_Files"]
    assert article.data_availability and "PRJNA851447" in article.data_availability
    assert article.unread


@respx.mock
def test_a_closed_paper_keeps_no_methods(tmp_path):
    closed = {
        "hitCount": 1,
        "resultList": {"result": [{"id": "5", "title": "Closed", "abstractText": "text"}]},
    }
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=closed))
    finder = _finder(tmp_path)

    found = finder.find(title="Closed", full_text=True, supplements=False)

    assert found[0].methods is None
    assert found[0].abstract == "text"


@respx.mock
def test_the_supplement_is_read_when_asked(tmp_path):
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_HIT))
    respx.get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13375295/fullTextXML").mock(
        return_value=httpx.Response(200, text=JATS)
    )
    respx.get(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13375295/supplementaryFiles"
    ).mock(return_value=httpx.Response(200, content=_supplement_zip()))
    finder = _finder(tmp_path)

    found = finder.find(title="Simulated nitrogen deposition", supplements=True, full_text=True)

    supplement = found[0].supplement
    assert supplement is not None
    assert supplement.tables[0].columns == ["sample", "depth"]
    assert supplement.tables[0].rows == [["A", "1 m"]]


@respx.mock
def test_a_declared_pubmed_id_is_read_before_any_search(tmp_path):
    _ncbi_route()
    _ena_route(ENA_DECLARED)

    # The accession query and the title query both find nothing; only the declared PMID hits.
    def handler(request):
        query = request.url.params.get("query", "")
        return httpx.Response(200, json=EPMC_HIT if "EXT_ID:999" in query else EPMC_EMPTY)

    respx.get(EPMC_SEARCH).mock(side_effect=handler)
    finder = _finder(tmp_path)

    found = finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )

    assert found and found[0].match == "declared"
    assert finder.ena_study("PRJTEST")[1] == "University of Rue"  # the center_name is exposed


@respx.mock
def test_the_submitters_organization_confirms_a_loose_title(tmp_path):
    _ena_route()
    _ncbi_route()
    loose = {
        "hitCount": 2,
        "resultList": {
            "result": [
                {
                    "id": "1",
                    "doi": "10.1/mine",
                    "title": "Simulated nitrogen deposition over temperate grassland",
                    "affiliation": "School of Life Sciences, University of Rue, CA",
                },
                {
                    "id": "2",
                    "doi": "10.1/other",
                    "title": "Simulated nitrogen deposition across a distant continent",
                    "affiliation": "Some Other Institute, Elsewhere",
                },
            ]
        },
    }
    # the accession and exact-title queries miss; only the loose bare-title query hits
    respx.get(EPMC_SEARCH).mock(
        side_effect=lambda request: httpx.Response(
            200,
            json=loose
            if request.url.params.get("query", "") == "Simulated nitrogen deposition"
            else EPMC_EMPTY,
        )
    )
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json={"esearchresult": {"idlist": []}})
    )
    _loose_ok()
    finder = _finder(tmp_path)

    found = finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )

    # only the paper with the submitters' organization is a match; the other is a lead
    assert [publication.doi for publication in found] == ["10.1/mine"]
    assert found[0].match == "verified"
    assert found[0].organization_match is True
    assert [publication.doi for publication in finder.candidates] == ["10.1/other"]
    assert finder.candidates[0].organization_match is False


@respx.mock
def test_an_ncbi_bioproject_declares_the_paper(tmp_path):
    # ENA carries no paper; NCBI's BioProject record does. Both are read.
    _ena_route()
    bioproject = EMPTY_BIOPROJECT.replace(
        "<Submission>",
        '<Publication id="777" status="ePublished">'
        "<DbType>ePubmed</DbType></Publication><Submission>",
    )
    _ncbi_route(bioproject)

    def handler(request):
        query = request.url.params.get("query", "")
        return httpx.Response(200, json=EPMC_HIT if "EXT_ID:777" in query else EPMC_EMPTY)

    respx.get(EPMC_SEARCH).mock(side_effect=handler)
    finder = _finder(tmp_path)

    found = finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )

    assert found and found[0].match == "declared"
    assert finder.ncbi_bioproject("PRJTEST")[1] == "University of Rue"


@respx.mock
def test_openalex_supplies_a_confirmed_candidate(tmp_path):
    # Europe PMC misses; OpenAlex returns the paper with the submitter's institution.
    _ena_route()
    _ncbi_route()
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_EMPTY))
    respx.get(CROSSREF).mock(return_value=httpx.Response(200, json={"message": {"items": []}}))
    respx.get(OPENALEX).mock(
        return_value=httpx.Response(
            200,
            json={
                "results": [
                    {
                        "id": "https://openalex.org/W1",
                        "doi": "https://doi.org/10.1/oa",
                        "title": "Simulated nitrogen deposition shapes soil communities",
                        "publication_year": 2023,
                        "authorships": [{"institutions": [{"display_name": "University of Rue"}]}],
                        "open_access": {"is_oa": True},
                    }
                ]
            },
        )
    )
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json={"esearchresult": {"idlist": []}})
    )
    finder = _finder(tmp_path)

    found = finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )

    assert [publication.source for publication in found] == ["openalex"]
    assert found[0].doi == "10.1/oa"
    assert found[0].organization_match is True
    assert found[0].match == "verified"


@respx.mock
def test_an_accession_in_the_text_finds_the_paper(tmp_path):
    # The paper's title shares nothing with the study title; only the accession matches,
    # the way a person would find it by pasting the accession into Google Scholar.
    _ena_route()
    _ncbi_route()
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_EMPTY))
    respx.get(CROSSREF).mock(return_value=httpx.Response(200, json={"message": {"items": []}}))

    def openalex_handler(request):
        if request.url.params.get("search") == "PRJTEST":
            return httpx.Response(
                200,
                json={
                    "results": [
                        {
                            "id": "https://openalex.org/W9",
                            "doi": "https://doi.org/10.1/acc",
                            "title": "A different title about bioreactor communities",
                            "publication_year": 2021,
                            "authorships": [
                                {"institutions": [{"display_name": "University of Rue"}]}
                            ],
                        }
                    ]
                },
            )
        return httpx.Response(200, json={"results": []})

    respx.get(OPENALEX).mock(side_effect=openalex_handler)
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json={"esearchresult": {"idlist": []}})
    )
    finder = _finder(tmp_path)

    found = finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        full_text=False,
        supplements=False,
    )

    assert [publication.doi for publication in found] == ["10.1/acc"]
    assert found[0].match == "verified"  # the organization confirmed it despite the title
    assert found[0].match_score < 0.55  # the title alone would never have kept it


def test_a_review_file_round_trips_and_merges(tmp_path):
    path = tmp_path / "review" / "PRJTEST.json"
    assert load_review(path).is_empty()
    save_review(path, Review(accept=["10.1/abc"]))
    merged = merge_review(load_review(path), accept=["42576824", "10.1/ABC"], reject=["10.2/xyz"])
    assert merged.accept == ["10.1/abc", "42576824"]  # duplicate DOI in a new case is ignored
    assert merged.reject == ["10.2/xyz"]


@respx.mock
def test_a_review_accepts_a_known_paper_and_rejects_a_lead(tmp_path):
    _ena_route()
    _ncbi_route()
    known = {
        "hitCount": 1,
        "resultList": {
            "result": [
                {"id": "55", "doi": "10.1/known", "title": "The known paper", "pubYear": "2020"}
            ]
        },
    }

    def epmc(request):
        query = request.url.params.get("query", "")
        return httpx.Response(200, json=known if 'DOI:"10.1/known"' in query else EPMC_EMPTY)

    respx.get(EPMC_SEARCH).mock(side_effect=epmc)
    respx.get(CROSSREF).mock(return_value=httpx.Response(200, json={"message": {"items": []}}))
    respx.get(OPENALEX).mock(
        return_value=httpx.Response(
            200,
            json={
                "results": [
                    {
                        "id": "https://openalex.org/W5",
                        "doi": "https://doi.org/10.1/lead",
                        "title": "Simulated nitrogen deposition in some place",
                        "publication_year": 2019,
                        "authorships": [{"institutions": [{"display_name": "University of Rue"}]}],
                    }
                ]
            },
        )
    )
    respx.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi").mock(
        return_value=httpx.Response(200, json={"esearchresult": {"idlist": []}})
    )
    finder = _finder(tmp_path)

    found = finder.find(
        title="Simulated nitrogen deposition",
        accession="PRJTEST",
        review=Review(accept=["10.1/known"], reject=["10.1/lead"]),
        full_text=False,
        supplements=False,
    )

    # the accepted DOI was fetched even though no search returned it; the lead was dropped
    assert [publication.doi for publication in found] == ["10.1/known"]
    assert found[0].match == "confirmed"
    assert finder.candidates == []


def test_pdf_extraction_prefers_pdftotext(monkeypatch):
    from ampliconflow.enrich import pdf

    monkeypatch.setattr(pdf, "_with_pdftotext", lambda data: "from pdftotext")
    monkeypatch.setattr(pdf, "_with_pypdf", lambda data: "from pypdf")
    assert pdf.extract_text(b"x") == ("from pdftotext", "pdftotext")
    monkeypatch.setattr(pdf, "_with_pdftotext", lambda data: None)
    assert pdf.extract_text(b"x") == ("from pypdf", "pypdf")
    monkeypatch.setattr(pdf, "_with_pypdf", lambda data: None)
    assert pdf.extract_text(b"x") == (None, "")


def test_methods_from_plain_text():
    from ampliconflow.enrich.protocols import methods_from_text

    text = "Intro\nMaterials and Methods\nDNA was extracted with the DNeasy kit.\nResults\nX\n"
    methods = methods_from_text(text)
    assert "DNeasy" in methods
    assert "Results" not in methods
    assert methods_from_text("no heading here") == ""


@respx.mock
def test_a_pdf_is_read_when_there_is_no_open_access_xml(tmp_path, monkeypatch):
    closed = {
        "hitCount": 1,
        "resultList": {
            "result": [{"id": "9", "doi": "10.1/pdf", "title": "A closed paper", "pubYear": "2021"}]
        },
    }
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=closed))
    respx.get(f"{OPENALEX}/https://doi.org/10.1/pdf").mock(
        return_value=httpx.Response(
            200, json={"best_oa_location": {"pdf_url": "https://example.org/paper.pdf"}}
        )
    )
    respx.get("https://example.org/paper.pdf").mock(
        return_value=httpx.Response(200, content=b"%PDF-1.4 not really")
    )
    monkeypatch.setattr(
        "ampliconflow.enrich.publications.extract_text",
        lambda data: (
            "Intro\nMaterials and Methods\nDNA was extracted with the DNeasy kit.\nResults\nX\n",
            "pypdf",
        ),
    )
    finder = _finder(tmp_path)

    found = finder.find(title="A closed paper", full_text=True, supplements=False)

    assert found[0].methods and "DNeasy" in found[0].methods
    assert found[0].full_text_source == "pdf:pypdf"


def test_web_search_finds_a_paywalled_paper_by_accession(monkeypatch):
    """The case the open indexes miss: a paywalled paper names its data only in its
    data-availability statement, which a web search sees (PRJNA1285686 / envpol)."""
    monkeypatch.setenv("FIRECRAWL_API_KEY", "test-key")
    from ampliconflow.enrich import publications as pub

    pii = "S0269749125013685"
    web = {
        "success": True,
        "data": [
            {
                "url": f"https://www.sciencedirect.com/science/article/pii/{pii}",
                "title": "Interactive effects of heavy metals and soil conditioners",
                "description": "Data are available under BioProject PRJTEST.",
            }
        ],
    }
    crossref = {
        "message": {
            "items": [
                {
                    "DOI": "10.1016/j.envpol.2025.126995",
                    "title": ["Interactive effects of heavy metals and soil conditioners"],
                    "container-title": ["Environmental Pollution"],
                    "issued": {"date-parts": [[2025]]},
                    "author": [{"given": "A", "family": "B"}],
                }
            ]
        }
    }
    with respx.mock(assert_all_called=False) as mock:
        mock.get(ENA_XML).mock(return_value=httpx.Response(200, text=ENA_STUDY))
        mock.get(pub.NCBI_EFETCH).mock(return_value=httpx.Response(200, text=EMPTY_BIOPROJECT))
        # every open index comes back empty
        mock.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_EMPTY))
        mock.get(pub.PUBMED_SEARCH).mock(
            return_value=httpx.Response(200, json={"esearchresult": {"idlist": []}})
        )
        # OpenAlex: nothing by title, but an open-access copy for the resolved DOI
        mock.get(url__regex=r"https://api\.openalex\.org/works.*").mock(
            return_value=httpx.Response(
                200,
                json={
                    "results": [],
                    "best_oa_location": {
                        "pdf_url": "https://example.org/oa.pdf",
                        "landing_page_url": "https://example.org/oa",
                    },
                },
            )
        )
        mock.get(pub.CROSSREF).mock(return_value=httpx.Response(200, json=crossref))
        mock.post(pub.WEB_SEARCH).mock(return_value=httpx.Response(200, json=web))
        # the page is fetched and read: the data-availability statement is what names it
        monkeypatch.setattr(
            pub.fulltext,
            "fetch_text",
            lambda url, **kw: pub.fulltext.FetchResult(
                url=url,
                kind="html",
                status=200,
                text="Data availability: the reads are deposited under PRJTEST in ENA.",
            ),
        )
        monkeypatch.setattr(pub, "WEB_PACE", 0)

        finder = PublicationFinder()
        found = finder.find(
            title="Soil Samples", accession="PRJTEST", limit=5, full_text=False, supplements=False
        )

    assert len(found) == 1
    assert found[0].doi == "10.1016/j.envpol.2025.126995"
    assert found[0].match == "accession"
    # a non-paywalled copy is preferred over the publisher's paywalled page
    assert found[0].open_access is True
    assert found[0].url == "https://example.org/oa.pdf"


def test_the_keyless_backend_is_used_when_there_is_no_key(monkeypatch):
    """No key is not no search: DuckDuckGo's HTML endpoint is the backend then."""
    monkeypatch.delenv("FIRECRAWL_API_KEY", raising=False)
    from ampliconflow.enrich import publications as pub

    asked: list[str] = []
    monkeypatch.setattr(pub, "WEB_PACE", 0)
    monkeypatch.setattr(pub.fulltext, "duckduckgo", lambda query, **kw: asked.append(query) or [])

    finder = PublicationFinder()
    assert finder.web_search("PRJTEST", accession="PRJTEST") == []
    assert asked == ["PRJTEST"]


def _web_finder(monkeypatch, rows, pages):
    """A finder whose web search returns fixed rows and whose pages read as fixed texts."""
    from ampliconflow.enrich import publications as pub

    monkeypatch.delenv("FIRECRAWL_API_KEY", raising=False)
    monkeypatch.setattr(pub, "WEB_PACE", 0)
    monkeypatch.setattr(pub.fulltext, "duckduckgo", lambda query, **kw: rows)

    def fetch(url, **kw):
        page = pages[url]
        return pub.fulltext.FetchResult(url=url, **page)

    monkeypatch.setattr(pub.fulltext, "fetch_text", fetch)
    return PublicationFinder(), pub


def test_a_web_candidate_is_a_match_only_if_the_page_names_the_accession(monkeypatch):
    """A search result is a title and a snippet; the accession is in the page, or nowhere."""
    rows = [
        {"url": "https://example.org/names-it", "title": "Soil fungi of the Sierra"},
        {"url": "https://example.org/flavonoid", "title": "Flavonoid biosynthesis in rice"},
    ]
    pages = {
        "https://example.org/names-it": {
            "kind": "html",
            "status": 200,
            "text": "Data are available in ENA under PRJEB100783. " * 5,
        },
        "https://example.org/flavonoid": {
            "kind": "html",
            "status": 200,
            "text": "Rice flavonoid biosynthesis was studied in this work. " * 5,
        },
    }
    finder, _ = _web_finder(monkeypatch, rows, pages)

    found = finder.web_search("PRJEB100783 soil fungi", accession="PRJEB100783")

    assert [publication.url for publication in found] == ["https://example.org/names-it"]
    assert found[0].match == "accession"
    assert found[0].full_text_source == "web:html"
    assert "PRJEB100783" in found[0].evidence["match"]["snippet"]
    assert found[0].evidence["backend"] == "duckduckgo"
    # the paper it was not: a lead, visible for review, never returned as a match
    assert [lead.url for lead in finder.candidates] == ["https://example.org/flavonoid"]
    assert finder.candidates[0].match == "candidate"
    assert finder.candidates[0].evidence["match"]["title_share"] is not None


def test_a_web_candidate_that_cannot_be_read_is_a_lead_not_a_match(monkeypatch):
    """A paywall is not evidence that the study is absent, nor that this is its paper."""
    rows = [{"url": "https://www.sciencedirect.com/science/article/pii/S000", "title": "Closed"}]
    pages = {
        "https://www.sciencedirect.com/science/article/pii/S000": {
            "kind": "unread",
            "status": 403,
            "note": "paywall or bot wall",
            "text": "",
        }
    }
    finder, _ = _web_finder(monkeypatch, rows, pages)

    found = finder.web_search("PRJEB104219", accession="PRJEB104219")

    assert found == []
    assert len(finder.candidates) == 1
    evidence = finder.candidates[0].evidence
    assert evidence["kind"] == "unread" and evidence["status"] == 403
    assert finder.candidates[0].full_text_source is None


def test_a_search_that_could_not_run_is_a_failure_not_an_empty_answer(monkeypatch):
    from ampliconflow.enrich import publications as pub

    monkeypatch.delenv("FIRECRAWL_API_KEY", raising=False)
    monkeypatch.setattr(
        pub.fulltext,
        "duckduckgo",
        lambda query, **kw: (_ for _ in ()).throw(pub.fulltext.SearchUnavailable("blocked")),
    )
    finder = PublicationFinder()

    with pytest.raises(SourceError) as refusal:
        finder.web_search("PRJTEST", accession="PRJTEST")

    # raised, so a blocked search is never recorded as "this study has no paper"
    assert "unavailable" in str(refusal.value)
    assert finder.failures == []


def test_a_blocked_page_is_read_from_an_open_copy_of_the_same_paper(monkeypatch):
    """A 403 is a bot wall as often as a paywall: an open Data in Brief article did it."""
    rows = [
        {
            "url": "https://www.sciencedirect.com/science/article/pii/S2352340923008892",
            "title": "A dataset",
        }
    ]
    pages = {
        "https://www.sciencedirect.com/science/article/pii/S2352340923008892": {
            "kind": "unread",
            "status": 403,
            "note": "paywall or bot wall",
            "text": "",
        },
        "https://example.org/oa.pdf": {
            "kind": "pdf",
            "status": 200,
            "text": "Data availability: PRJEB104219 in ENA. " * 5,
        },
    }
    finder, pub = _web_finder(monkeypatch, rows, pages)
    monkeypatch.setattr(pub, "PII_RE", pub.PII_RE)
    monkeypatch.setattr(
        finder, "_oa_locations", lambda doi, *, accession: ["https://example.org/oa.pdf"]
    )

    # the PII in the URL resolves to a DOI, which is what finds the copy
    monkeypatch.setattr(
        finder,
        "crossref_identifier",
        lambda value, *, accession: pub.Publication(
            source="crossref",
            id="10.1016/j.dib.2023.109",
            doi="10.1016/j.dib.2023.109",
            title="A dataset",
        ),
    )

    found = finder.web_search("PRJEB104219", accession="PRJEB104219")

    assert len(found) == 1 and found[0].match == "accession"
    assert found[0].full_text_source == "web:pdf"
    assert (
        found[0].evidence["via"]
        == "https://www.sciencedirect.com/science/article/pii/S2352340923008892"
    )


def test_a_link_is_only_made_when_the_paper_names_the_accession():
    """A candidate is a link only when its own text carries the accession, not when its title scores."""
    named = Publication(source="europepmc", id="1", title="A study", abstract="The raw reads were deposited in the ENA under PRJEB12345.")
    other = Publication(source="europepmc", id="2", title="A study", abstract="We compared many published datasets.")

    assert link_confidence(named, "PRJEB12345")[0] == "demonstrated"
    evidence, reason = link_confidence(other, "PRJEB12345")
    assert evidence == "unverified"
    assert "does not name" in reason


def test_reusing_someone_elses_data_is_a_lead_not_a_link():
    """A paper that retrieves the accession from elsewhere is not the source of this study."""
    record = Publication(
        source="europepmc",
        id="3",
        title="A reanalysis",
        abstract="The dataset was retrieved from the SRA under PRJEB12345 and reanalysed here.",
    )

    evidence, reason = link_confidence(record, "PRJEB12345")

    assert evidence == "unverified"
    assert "retrieves the data" in reason

@respx.mock
def test_a_slow_supplement_bundle_is_retried_under_a_longer_timeout(tmp_path):
    """The Europe PMC bundle can run past the client's 30 s; one retry must recover it.

    Measured on PMC11090169 (2026-10-06): the supplementary file read-timed-out at 57.5 s, so
    the paper's sample table was never read and nothing linked to the study's samples.
    """
    respx.get(EPMC_SEARCH).mock(return_value=httpx.Response(200, json=EPMC_HIT))
    respx.get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13375295/fullTextXML").mock(
        return_value=httpx.Response(200, text=JATS)
    )
    attempts = {"n": 0}

    def bundle(request):
        attempts["n"] += 1
        if attempts["n"] == 1:
            raise httpx.ReadTimeout("slow bundle", request=request)
        return httpx.Response(200, content=_supplement_zip())

    respx.get(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13375295/supplementaryFiles"
    ).mock(side_effect=bundle)

    found = _finder(tmp_path).find(
        title="Simulated nitrogen deposition", supplements=True, full_text=True
    )

    assert attempts["n"] == 2
    assert found[0].supplement is not None
    assert found[0].supplement.tables[0].columns == ["sample", "depth"]


def test_the_kit_variant_is_part_of_the_value():
    from ampliconflow.enrich.protocols import extract_protocol

    text = ("DNA was extracted from 0.25 g soil using the DNeasy PowerSoil Pro Kit (Qiagen, Milan) "
            "according to the manufacturer's instructions.")
    fields = extract_protocol(text)
    assert fields["extraction_kit"].value == "DNeasy PowerSoil Pro Kit"


def test_sampling_design_and_measurements_are_captured():
    from ampliconflow.enrich.protocols import extract_protocol

    text = ("Soil samples (n = 120; ~2.5 kg each) were taken at random between 5 and 20 cm depth, "
            "pooled, air-dried and sieved to < 2 mm. Soil pH, organic carbon, CEC and texture were "
            "measured, and dehydrogenase activity was assayed.")
    fields = extract_protocol(text)
    assert fields["sample_count"].value == "n = 120"
    assert fields["sampling_depth"].value == "between 5 and 20 cm"
    assert "pooled" in str(fields["composite"].value)
    assert "air-dried" in str(fields["storage"].value)
    assert "soil pH" in fields["measured_variables"].value


def test_a_measured_variable_carries_how_it_was_measured():
    from ampliconflow.enrich.protocols import measurement_details

    text = ("Soil pH was determined in water at a 1:2.5 ratio. Potential cation exchange capacity was "
            "measured with the BaCl2-triethanolamine method. Dissolved organic carbon was measured in "
            "1:10 suspensions.")
    details = {d["variable"]: d for d in measurement_details(text)}
    assert details["soil pH"]["method"].lower().startswith("in water")
    assert details["CEC"]["method"] == "BaCl2"
    assert "organic carbon" not in details  # DOC is a different pool


def test_soil_ph_and_electrical_conductivity_are_captured_with_their_medium():
    from ampliconflow.enrich.protocols import measurement_details

    text = ("Soil pH and electric conductivity (EC) were determined in a 1:5 soil to water "
            "suspension (ISO 2021).")
    details = {d["variable"]: d for d in measurement_details(text)}
    assert "soil pH" in details and details["soil pH"]["method"] == "1:5"
    assert "electrical conductivity" in details


def test_a_field_without_its_sentence_is_dropped():
    from ampliconflow.enrich.protocols import extract_protocol, verify

    text = "DNA was extracted with the DNeasy PowerSoil Pro Kit. Sequencing used a MiSeq."
    fields = extract_protocol(text)
    kept, dropped = verify(fields, text)
    assert "extraction_kit" in kept

    # the same fields checked against a different document must not survive
    kept2, dropped2 = verify(fields, "A paper about something else entirely.")
    assert kept2 == {} and set(dropped2) == set(fields)
