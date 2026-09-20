"""A release may not call an archive page a publication."""

from __future__ import annotations

from ampliconflow.enrich.publications import bucket_artifact, record_kind


def test_a_paper_needs_a_doi_and_a_journal_or_year():
    assert record_kind({"doi": "10.1/x", "journal": "Soil Biol Biochem", "year": 2024}) == "paper"
    assert record_kind({"doi": "10.1/x", "year": 2024}) == "paper"
    assert record_kind({"doi": "10.1/x"}) == "paper"


def test_an_archive_page_is_not_a_paper():
    assert (
        record_kind(
            {
                "url": "https://www.ncbi.nlm.nih.gov/bioproject/1378275",
                "title": "soil metagenome (ID 1378275) - BioProject - NCBI",
            }
        )
        == "archive_page"
    )
    assert record_kind({"url": "https://seqout.org/p/PRJDB37670"}) == "archive_page"


def test_a_data_dump_is_its_own_kind_even_with_a_doi_and_a_year():
    assert (
        record_kind(
            {
                "url": "https://zenodo.org/records/3947784",
                "doi": "10.5281/zenodo.3947784",
                "year": 2020,
            }
        )
        == "data_dump"
    )
    assert (
        record_kind({"url": "https://figshare.com/articles/x", "doi": "10.6084/m9.x"})
        == "data_dump"
    )


def test_noise_is_other():
    assert (
        record_kind(
            {"url": "https://www.youtube.com/watch?v=6OglzLv6TBI", "title": "sunky - YouTube"}
        )
        == "other"
    )


def test_bucket_artifact_separates_the_lists():
    artifact = {
        "publications": [
            {"doi": "10.1/a", "journal": "J", "year": 2020},
            {"url": "https://www.ncbi.nlm.nih.gov/bioproject/1"},
            {"url": "https://zenodo.org/records/1", "doi": "10.5281/zenodo.1", "year": 2019},
            {"url": "https://www.youtube.com/watch?v=1"},
        ],
        "candidates": [{"url": "https://zenodo.org/records/2"}],
    }
    out = bucket_artifact(artifact)
    assert len(out["publications"]) == 1
    assert len(out["archive_pages"]) == 1
    assert len(out["data_dumps"]) == 1
    assert len(out["other_matches"]) == 1
    assert out["candidates"] == [{"url": "https://zenodo.org/records/2"}]
