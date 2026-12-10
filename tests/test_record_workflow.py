from ampliconflow.enrich.record import publications, build
from ampliconflow.enrich.workflow import stages, signature


def test_publications_dedupe_by_doi_and_keep_the_first_primary():
    pubs = publications({"doi": "10.1/a", "title": "A", "year": 2020},
                        [{"doi": "10.1/A", "title": "A again"}, {"doi": "10.1/b", "title": "B"}])
    assert [p["title"] for p in pubs] == ["A", "B"]
    assert pubs[0]["primary"] is True and pubs[1]["primary"] is False


def test_the_record_keeps_paper_and_archive_apart():
    rec = build({"study_accession": "PRJNA1", "counts": {"samples": 28, "reads": 1334989}},
                {"dataset_id": "PRJNA1-20260926", "created_at": "2026-09-26T10:00:00Z",
                 "publication": {"doi": "10.1/a", "title": "A"}})
    assert rec["archive"]["samples"] == 28
    assert rec["archive"]["submitted"] == "2026-09-26"
    assert rec["publications"][0]["doi"] == "10.1/a"


def test_workflow_keeps_empty_stages_visible():
    st = stages({"platform": {"value": "MiSeq"}}, has_coordinates=False)
    assert [s.key for s in st] == ["sample", "storage", "dna", "library", "sequencing", "processing", "taxonomy"]
    assert st[4].filled is True and st[2].filled is False and len(st) == 7


def test_signature_separates_studies_with_different_stages():
    a = signature({"platform": {"value": "MiSeq"}}, has_coordinates=True)
    b = signature({"platform": {"value": "MiSeq"}, "extraction_kit": {"value": "DNeasy"}},
                  has_coordinates=True)
    assert a != b
