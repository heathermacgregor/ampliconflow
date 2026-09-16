"""Reading what a page says, and the edge cases that stop a page being readable."""

from ampliconflow.enrich import fulltext


def test_html_becomes_prose_without_tags_scripts_or_entities():
    page = (
        b"<html><head><style>p{color:red}</style></head><body><h1>Data availability</h1>"
        b"<p>The reads are in ENA under PRJEB104219 &amp; mirrored.</p>"
        b"<script>var x = 'PRJEB99999999';</script>"
        b'<a href="https://example.org/paper.pdf">PDF</a></body></html>'
    )
    text, links = fulltext.html_to_text(page)

    assert "Data availability" in text
    assert "PRJEB104219" in text and "&" in text
    assert "PRJEB99999999" not in text  # a script is not the paper saying it
    assert "https://example.org/paper.pdf" in links


def test_a_pdf_is_recognised_by_its_bytes_not_its_header(monkeypatch):
    """Publishers serve PDFs as octet-stream, and a scanner serves html as a PDF."""
    monkeypatch.setattr(
        fulltext, "_get", lambda url, **kw: (b"%PDF-1.7 fake", 200, url, "text/html")
    )
    monkeypatch.setitem(
        __import__("sys").modules,
        "ampliconflow.enrich.pdf",
        type(
            "m",
            (),
            {"extract_text": staticmethod(lambda data: ("PRJEB104219 in the text", "pdftotext"))},
        ),
    )

    result = fulltext.fetch_text("https://example.org/paper")

    assert result.kind == "pdf" and result.readable
    assert result.evidence == {}  # evidence is computed by the caller


def test_a_pdf_with_no_text_layer_is_unread_not_empty(monkeypatch):
    monkeypatch.setattr(
        fulltext, "_get", lambda url, **kw: (b"%PDF-1.7 scanned", 200, url, "application/pdf")
    )
    monkeypatch.setitem(
        __import__("sys").modules,
        "ampliconflow.enrich.pdf",
        type("m", (), {"extract_text": staticmethod(lambda data: (None, ""))}),
    )

    result = fulltext.fetch_text("https://example.org/scanned.pdf")

    assert not result.readable
    assert "not read" in result.note


def test_a_bot_wall_is_reported_as_unread_with_its_status(monkeypatch):
    import urllib.error

    def refuse(url, **kw):
        raise urllib.error.HTTPError(url, 403, "Forbidden", {}, None)

    monkeypatch.setattr(fulltext, "_get", refuse)
    result = fulltext.fetch_text("https://www.sciencedirect.com/science/article/pii/S000")

    assert result.kind == "unread" and result.status == 403
    assert "paywall" in result.note


def test_a_short_page_follows_one_pdf_link(monkeypatch):
    landing = (
        b"<html><body>Cookie wall<script>x</script>"
        b'<a href="/article.pdf">Download PDF</a></body></html>'
    )
    calls: list[str] = []

    def get(url, **kw):
        calls.append(url)
        if url.endswith(".pdf"):
            return b"%PDF-1.7 body", 200, url, "application/pdf"
        return landing, 200, url, "text/html"

    monkeypatch.setattr(fulltext, "_get", get)
    monkeypatch.setitem(
        __import__("sys").modules,
        "ampliconflow.enrich.pdf",
        type(
            "m",
            (),
            {
                "extract_text": staticmethod(
                    lambda data: ("PRJEB104219 data availability", "pdftotext")
                )
            },
        ),
    )

    result = fulltext.fetch_text("https://example.org/article")

    assert result.kind == "pdf" and "PRJEB104219" in result.text
    # the relative link is resolved against the page it was found on
    assert calls == ["https://example.org/article", "https://example.org/article.pdf"]


def test_the_evidence_says_what_was_found_and_where():
    text = "Data availability: the reads were deposited under PRJEB104219. " * 3

    found = fulltext.evidence_in(text, accession="PRJEB104219", title="Dual locus study of soils")

    assert found["accession"] is True
    assert "PRJEB104219" in found["snippet"]
    assert found["title_share"] is not None and found["title_share"] <= 1.0


def test_an_absent_accession_is_not_evidence():
    found = fulltext.evidence_in("Nothing to see here", accession="PRJEB104219")

    assert found["accession"] is False and found["snippet"] is None
