"""The full text is asked for whenever a PMC id exists, and a non-PDF answer is named."""

from __future__ import annotations

from ampliconflow.enrich import publications as pubs
from ampliconflow.enrich.publications import Publication, PublicationFinder

JATS = """<article><body><sec><title>Methods</title><p>DNA was extracted with the DNeasy kit
and amplified with primer 515F.</p></sec></body></article>"""


class _Finder(PublicationFinder):
    def __init__(self, *, xml=None, payload=None):
        self._xml = xml
        self._payload = payload
        self.pdf_url = "https://example.org/paper.pdf"
        self.email = None
        self.failures: list[str] = []

    def europepmc_full_text(self, pmcid, *, accession):  # noqa: D102 - test stub
        return self._xml

    def oa_pdf_url(self, doi, *, accession):  # noqa: D102 - test stub
        return self.pdf_url

    def _get_bytes(self, url, *, accession, level):  # noqa: D102 - test stub
        return self._payload

    def read_article_supplements(self, facts, publication, *, accession, base=None):  # noqa: D102
        return None


def test_a_closed_flag_does_not_stop_a_pmc_id_being_read():
    publication = Publication(source="europepmc", id="1", pmcid="PMC123", open_access=False)
    finder = _Finder(xml=JATS)
    finder.read_full_text([publication], accession="PRJTEST")
    assert publication.full_text_source == "jats"
    assert publication.methods and "DNeasy" in publication.methods


def test_a_page_that_is_not_a_pdf_is_named():
    publication = Publication(source="europepmc", id="2", doi="10.1/x", open_access=False)
    finder = _Finder(payload=b"\xef\xbb\xbf<html>not a pdf</html>")
    finder.read_full_text([publication], accession="PRJTEST")
    assert publication.full_text_source is None
    assert "not a PDF" in (publication.full_text_error or "")


def test_a_real_pdf_is_read(monkeypatch):
    """The PDF route records which reader answered; the methods text is a separate claim."""
    publication = Publication(source="europepmc", id="3", doi="10.1/y", open_access=False)
    finder = _Finder(payload=b"%PDF-1.4 fake")
    monkeypatch.setattr(
        pubs,
        "extract_text",
        lambda data: ("Methods: DNA was extracted with a DNeasy kit.", "pypdf"),
    )
    monkeypatch.setattr(pubs, "methods_from_text", lambda text: text)
    finder.read_full_text([publication], accession="PRJTEST")
    assert publication.full_text_source == "pdf:pypdf"
    assert publication.methods


def test_a_pdf_with_no_text_says_so(monkeypatch):
    publication = Publication(source="europepmc", id="4", doi="10.1/z", open_access=False)
    finder = _Finder(payload=b"%PDF-1.4 fake")
    monkeypatch.setattr(pubs, "extract_text", lambda data: ("", ""))
    finder.read_full_text([publication], accession="PRJTEST")
    assert "no extractable text" in (publication.full_text_error or "")
