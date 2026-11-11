"""Relative supplement links are resolved, not discarded.

JATS `<supplementary-material>` hrefs are frequently relative. The reader used to refuse them with
"named but no URL to fetch", which silently dropped the sample table a paper keeps in its
supplement. These tests pin the resolution and the fallback.
"""

from __future__ import annotations

from pathlib import Path

from ampliconflow.enrich.protocols import ArticleFacts
from ampliconflow.enrich.publications import Publication, PublicationFinder


class _Fetcher(PublicationFinder):
    """A finder whose binary GET is answered from a dict, so no socket is opened."""

    def __init__(self, payloads: dict[str, bytes]):
        super().__init__()
        self.payloads = payloads
        self.requested: list[str] = []

    def _get_bytes(self, url, *, accession, level, timeout=None, retries=0):  # noqa: ANN001
        self.requested.append(url)
        return self.payloads.get(url)


def _publication() -> Publication:
    return Publication(source="europepmc", id="1", pmcid="PMC1")


def test_a_relative_href_is_resolved_against_the_article_base(tmp_path: Path):
    csv = b"sample,Cu\nA,10\n"
    finder = _Fetcher({"https://europepmc.org/articles/PMC1/bin/MOESM1.csv": csv})
    facts = ArticleFacts(supplement_links=["bin/MOESM1.csv"])
    publication = _publication()

    finder.read_article_supplements(facts, publication, accession="PRJEB1",
                                    base="https://europepmc.org/articles/PMC1/")

    assert finder.requested == ["https://europepmc.org/articles/PMC1/bin/MOESM1.csv"]
    assert "named but no URL" not in " ".join(facts.unread)


def test_without_a_base_the_link_is_still_reported_as_unread():
    finder = _Fetcher({})
    facts = ArticleFacts(supplement_links=["bin/MOESM1.csv"])

    finder.read_article_supplements(facts, _publication(), accession="PRJEB1")

    assert any("relative link with no base" in line for line in facts.unread)
    assert finder.requested == []


def test_an_absolute_link_is_untouched():
    url = "https://example.org/supp/table.xlsx"
    finder = _Fetcher({url: b"not really xlsx"})
    facts = ArticleFacts(supplement_links=[url])

    finder.read_article_supplements(facts, _publication(), accession="PRJEB1",
                                    base="https://europepmc.org/articles/PMC1/")

    assert finder.requested == [url]
