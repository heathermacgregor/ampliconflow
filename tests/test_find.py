"""Tests for `ampflow find`: the query spec, the ENA search, and the CLI (offline)."""

from __future__ import annotations

from pathlib import Path

import httpx
import pytest
import respx
from click.testing import CliRunner

from ampliconflow.catalog.query import Query, parse, parse_years, row_coordinates
from ampliconflow.cli import main
from ampliconflow.errors import ConfigError
from ampliconflow.sources import ena as ena_mod
from ampliconflow.sources.ena import ENASource
from ampliconflow.sources.raw import RawStore

ROWS = [
    {
        "study_accession": "PRJ1",
        "sample_accession": "S1",
        "run_accession": "R1",
        "instrument_platform": "ILLUMINA",
        "instrument_model": "Illumina MiSeq",
        "target_gene": "16S rRNA",
        "first_public": "2018-05-01",
        "study_title": "16S rRNA V4 soil study",
    },
    {
        "study_accession": "PRJ1",
        "sample_accession": "S2",
        "run_accession": "R2",
        "instrument_platform": "ILLUMINA",
        "instrument_model": "Illumina MiSeq",
        "first_public": "2018-05-01",
        "study_title": "16S rRNA V4 soil study",
    },
    {
        "study_accession": "PRJ1",
        "sample_accession": "S3",
        "run_accession": "R3",
        "instrument_platform": "ILLUMINA",
        "instrument_model": "Illumina MiSeq",
        "first_public": "2018-05-01",
        "study_title": "16S rRNA V4 soil study",
    },
    {
        "study_accession": "PRJ2",
        "sample_accession": "S4",
        "run_accession": "R4",
        "instrument_platform": "ILLUMINA",
        "instrument_model": "Illumina MiSeq",
        "first_public": "2018-05-01",
        "study_title": "16S rRNA V4 soil study",
    },
    {
        "study_accession": "PRJ3",
        "sample_accession": "S5",
        "run_accession": "R5",
        "instrument_platform": "ILLUMINA",
        "instrument_model": "Illumina MiSeq",
        "first_public": "2018-05-01",
        "study_title": "shotgun metagenome",
    },
]


def _handler(request: httpx.Request) -> httpx.Response:
    if request.url.path.endswith("/search"):
        return httpx.Response(200, json=ROWS)
    return httpx.Response(200, json=[])


# -- the query spec ---------------------------------------------------------------


def test_parse_reads_keys_and_free_text() -> None:
    query = parse("gene=16S region=V4 soil years=2015-2023 min_samples=3")
    assert query.target_gene == "16S"
    assert query.region == "V4"
    assert query.environment is None
    assert query.text == "soil"
    assert query.years == (2015, 2023)
    assert query.min_samples_per_study == 3


def test_parse_rejects_an_unknown_key() -> None:
    with pytest.raises(ConfigError, match="unknown find filter"):
        parse("nope=1")


def test_parse_years_accepts_a_single_year() -> None:
    assert parse_years("2020") == (2020, 2020)


def test_matches_run_applies_the_filters() -> None:
    query = Query(target_gene="16S", region="V4", platform="illumina-miseq", years=(2015, 2020))
    assert query.matches_run(ROWS[0]) is True
    assert query.matches_run(ROWS[4]) is False  # no 16S in the title
    assert Query(years=(2021, 2022)).matches_run(ROWS[0]) is False


def test_server_conditions_push_gene_country_and_years() -> None:
    query = Query(target_gene="16S", geo={"place": "Sweden"}, years=(2015, 2020))
    assert query.server_conditions() == [
        'library_strategy="AMPLICON"',
        'target_gene="16S*"',
        'country="Sweden*"',
        "first_public>=2015-01-01",
        "first_public<2021-01-01",
    ]


def test_row_coordinates_prefers_numbers_then_dms() -> None:
    assert row_coordinates({"lat": "59.33", "lon": "18.06"}) == (59.33, 18.06)
    assert row_coordinates({"location": "59.33258 N 18.0649 E"}) == (59.33258, 18.0649)
    assert row_coordinates({"location": "33.6 S 70.5 W"}) == (-33.6, -70.5)
    assert row_coordinates({}) is None


def test_radius_filter_measures_distance() -> None:
    query = Query(geo={"near": (59.33, 18.06), "radius_km": 5})
    assert query.matches_run({"location": "59.33258 N 18.0649 E"}) is True
    assert query.matches_run({"location": "40.0 N 100.0 W"}) is False
    assert query.matches_run({}) is False  # no coordinates, cannot be within the radius


@respx.mock
def test_scan_walks_slices_and_splits_at_the_cap(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr(ena_mod, "ENA_ROW_LIMIT", 3)
    calls = {"n": 0}

    def handler(request: httpx.Request) -> httpx.Response:
        calls["n"] += 1
        rows = {
            1: [("PRJ1", "S1", "R1"), ("PRJ1", "S2", "R2"), ("PRJ2", "S3", "R3")],
            2: [("PRJ1", "S1", "R1"), ("PRJ1", "S2", "R2")],
            3: [("PRJ2", "S3", "R3")],
        }.get(calls["n"], [])
        body = "study_accession\tsample_accession\trun_accession\n" + "".join(
            f"{st}\t{sm}\t{rn}\n" for st, sm, rn in rows
        )
        return httpx.Response(200, text=body)

    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler)
    result = ENASource(store=RawStore(tmp_path / "raw")).search(Query(), whole=True)
    assert calls["n"] == 3  # one full slice, then its two halves
    assert {study.accession for study in result.studies} == {"PRJ1", "PRJ2"}
    assert sum(study.sample_count or 0 for study in result.studies) == 3
    assert result.samples == []  # archive mode does not materialise samples


# -- the ENA search ---------------------------------------------------------------


@respx.mock
def test_search_groups_runs_into_studies(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=_handler)
    source = ENASource(store=RawStore(tmp_path / "raw"))
    result = source.search(Query(target_gene="16S", platform="illumina-miseq"))
    by_accession = {study.accession: study for study in result.studies}
    assert by_accession["PRJ1"].sample_count == 3
    assert by_accession["PRJ2"].sample_count == 1
    assert "PRJ3" not in by_accession  # fails the gene filter
    assert result.studies[0].accession == "PRJ1"  # most samples first
    assert len(result.samples) == 4


@respx.mock
def test_search_applies_min_samples(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=_handler)
    source = ENASource(store=RawStore(tmp_path / "raw"))
    result = source.search(Query(target_gene="16S", min_samples_per_study=2))
    assert [study.accession for study in result.studies] == ["PRJ1"]


# -- the CLI ----------------------------------------------------------------------


@respx.mock
def test_cli_find_prints_studies(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=_handler)
    result = CliRunner().invoke(
        main, ["--root", str(tmp_path), "find", "--gene", "16S", "--min-samples", "2"]
    )
    assert result.exit_code == 0, result.output
    assert "PRJ1" in result.output
    assert "PRJ3" not in result.output


def test_cli_find_radius_needs_a_centre(tmp_path: Path) -> None:
    result = CliRunner().invoke(main, ["--root", str(tmp_path), "find", "--radius-km", "50"])
    assert result.exit_code != 0
    assert "--geo-near" in result.output


@respx.mock
def test_search_pushes_the_gene_filter_to_ena(tmp_path: Path) -> None:
    route = respx.route(host="www.ebi.ac.uk").mock(
        return_value=httpx.Response(200, json=ROWS)
    )
    ENASource(store=RawStore(tmp_path / "raw")).search(Query(target_gene="16S"))
    query = route.calls[0].request.url.params["query"]
    assert 'library_strategy="AMPLICON"' in query
    assert 'target_gene="16S*"' in query
