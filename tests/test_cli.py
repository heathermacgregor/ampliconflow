from click.testing import CliRunner

from ampliconflow import __version__
from ampliconflow.cli import main


def test_help_lists_verbs():
    res = CliRunner().invoke(main, ["--help"])
    assert res.exit_code == 0
    for verb in ("find", "run", "analyze", "status", "cache", "refs"):
        assert verb in res.output


def test_version():
    res = CliRunner().invoke(main, ["--version"])
    assert res.exit_code == 0
    assert __version__ in res.output


def test_enrich_review_lists_the_artifact_and_records_a_decision(tmp_path):
    import json

    root = tmp_path / "root"
    publications = root / "publications"
    publications.mkdir(parents=True)
    artifact = {
        "accession": "PRJTEST",
        "publications": [{"id": "1", "doi": "10.1/a", "title": "A", "match": "verified"}],
        "candidates": [{"id": "2", "doi": "10.1/b", "title": "B", "match": "candidate"}],
        "review": {},
    }
    (publications / "PRJTEST.json").write_text(json.dumps(artifact))

    result = CliRunner().invoke(
        main, ["--root", str(root), "enrich", "review", "PRJTEST", "--accept", "10.1/b"]
    )

    assert result.exit_code == 0, result.output
    assert "1 match(es), 1 lead(s)" in result.output
    review = json.loads((root / "review" / "PRJTEST.json").read_text())
    assert review["accept"] == ["10.1/b"]


def test_enrich_review_without_an_artifact_is_a_clean_error(tmp_path):
    result = CliRunner().invoke(main, ["--root", str(tmp_path), "enrich", "review", "PRJTEST"])
    assert result.exit_code != 0
    assert "enrich publications" in result.output


def test_merge_selections_deduplicates_by_bioproject():
    from datetime import date

    from ampliconflow.cli import _merge_selections
    from ampliconflow.models import DataSource, Sample, SelectionSet, Study

    ena = SelectionSet(
        query={},
        created_at=date(2026, 9, 13),
        studies=[Study(accession="PRJEB105316", source=DataSource.ENA, bioproject="PRJEB105316")],
        samples=[Sample(accession="SAMEA1", study_accession="PRJEB105316", source=DataSource.ENA)],
    )
    sra = SelectionSet(
        query={},
        created_at=date(2026, 9, 13),
        studies=[Study(accession="ERP186520", source=DataSource.SRA, bioproject="PRJEB105316")],
        samples=[Sample(accession="ERS1", study_accession="ERP186520", source=DataSource.SRA)],
    )

    merged = _merge_selections([ena, sra])

    # one study, the ENA one; the SRA duplicate and its sample are gone
    assert [study.accession for study in merged.studies] == ["PRJEB105316"]
    assert [sample.accession for sample in merged.samples] == ["SAMEA1"]


def test_merge_selections_keeps_a_study_only_one_archive_has():
    from datetime import date

    from ampliconflow.cli import _merge_selections
    from ampliconflow.models import DataSource, SelectionSet, Study

    ena = SelectionSet(
        query={},
        created_at=date(2026, 9, 13),
        studies=[Study(accession="PRJEB1", source=DataSource.ENA, bioproject="PRJEB1")],
    )
    sra = SelectionSet(
        query={},
        created_at=date(2026, 9, 13),
        studies=[Study(accession="SRP2", source=DataSource.SRA, bioproject="PRJNA2")],
    )
    merged = _merge_selections([ena, sra])
    assert {study.accession for study in merged.studies} == {"PRJEB1", "SRP2"}
