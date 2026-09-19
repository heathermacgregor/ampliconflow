"""A PDF supplement is read, not refused: the tree already has a PDF text extractor."""

from __future__ import annotations

import io
import zipfile

from ampliconflow.enrich.supplements import read_supplement


def _zip_with(name: str, payload: bytes) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr(name, payload)
    return buffer.getvalue()


def test_ruled_rows_in_a_pdf_become_a_table(monkeypatch):
    text = (
        "Sample    pH    Depth\n"
        "A1        6.2   5 cm\n"
        "A2        6.4   10 cm\n"
        "A3        6.1   15 cm\n"
    )
    monkeypatch.setattr("ampliconflow.enrich.pdf.extract_text", lambda data: (text, "pypdf"))
    facts = read_supplement(_zip_with("Data_Sheet_1.pdf", b"%PDF-1.4 fake"), label="supplement")
    assert facts.tables, "the ruled rows should become a table"
    assert facts.tables[0].columns[:2] == ["Sample", "pH"]
    assert facts.tables[0].rows[0][:2] == ["A1", "6.2"]
    assert not any("PDF not read here" in note for note in facts.unread)


def test_a_pdf_without_extractable_text_is_recorded_honestly(monkeypatch):
    monkeypatch.setattr("ampliconflow.enrich.pdf.extract_text", lambda data: (None, ""))
    facts = read_supplement(_zip_with("Image_1.pdf", b"%PDF-1.4 fake"), label="supplement")
    assert facts.files and facts.files[0].kind == "document"
    assert any("could not be extracted" in note for note in facts.unread)


def test_prose_without_cells_does_not_invent_a_table(monkeypatch):
    text = "This supplementary note describes the sampling design in two paragraphs of prose."
    monkeypatch.setattr("ampliconflow.enrich.pdf.extract_text", lambda data: (text, "pypdf"))
    facts = read_supplement(_zip_with("notes.pdf", b"%PDF-1.4 fake"), label="supplement")
    assert not facts.tables
