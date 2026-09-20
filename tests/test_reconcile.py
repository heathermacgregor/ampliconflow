"""A link the supplement bundle already delivered is not an unfetched file."""

from __future__ import annotations

from types import SimpleNamespace

from ampliconflow.enrich.publications import PublicationFinder


def _publication(link: str, file_name: str):
    article = SimpleNamespace(
        supplement_links=[link],
        unread=[
            f"{link}: named but no URL to fetch",
            "supplementary files: 0 already read, 0 fetched, of 1",
        ],
    )
    supplement = SimpleNamespace(files=[SimpleNamespace(name=file_name)], tables=[])
    return SimpleNamespace(article=article, supplement=supplement)


def test_a_delivered_file_is_marked_covered():
    publication = _publication("Data_Sheet_1.DOCX", "Data_Sheet_1.DOCX")
    PublicationFinder._reconcile_supplement_links(publication)
    assert publication.article.unread == ["supplementary files: 1 of 1 delivered with the bundle"]


def test_a_name_with_different_punctuation_still_matches():
    publication = _publication("Data_Sheet_1.DOCX", "data-sheet-1.docx")
    PublicationFinder._reconcile_supplement_links(publication)
    assert publication.article.unread == ["supplementary files: 1 of 1 delivered with the bundle"]


def test_an_undelivered_file_keeps_its_note():
    publication = _publication("extra_file_9.xlsx", "Data_Sheet_1.DOCX")
    PublicationFinder._reconcile_supplement_links(publication)
    assert any("named but no URL" in note for note in publication.article.unread)
