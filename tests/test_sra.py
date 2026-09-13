"""Tests for the SRA source (NCBI metadata, ENA-mirrored reads), offline."""

import httpx
import pytest
import respx

from ampliconflow.models import LibraryLayout
from ampliconflow.sources.raw import RawStore
from ampliconflow.sources.sra import SRASource, looks_like_run, parse_bioproject, parse_sra_runs

ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"

BIOPROJECT = (
    '<RecordSet><DocumentSummary uid="1"><Project><ProjectDescr>'
    "<Title>A soil 16S survey</Title>"
    "</ProjectDescr></Project>"
    '<Publication id="31406327" status="ePublished"><DbType>ePubmed</DbType></Publication>'
    "</DocumentSummary></RecordSet>"
)

SRA_XML = (
    "<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE>"
    "<EXPERIMENT accession=\"SRX1\"><STUDY_REF accession=\"SRP1\"/>"
    "<DESIGN><LIBRARY_DESCRIPTOR><LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>"
    "</LIBRARY_DESCRIPTOR></DESIGN></EXPERIMENT>"
    "<SAMPLE accession=\"SAMN1\"/>"
    "<RUN_SET><RUN accession=\"SRR1\" total_spots=\"1234\"/></RUN_SET>"
    "</EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>"
)


def _source(tmp_path):
    return SRASource(cache=None, raw=RawStore(tmp_path / "raw"))


def test_looks_like_run():
    assert looks_like_run("SRR1234567") is True
    assert looks_like_run("SRP123456") is False
    assert looks_like_run("PRJNA1") is False


def test_parse_bioproject_reads_title_and_pmid():
    title, pmids = parse_bioproject(BIOPROJECT)
    assert title == "A soil 16S survey"
    assert pmids == ["31406327"]


def test_parse_sra_runs_reads_run_sample_and_layout():
    runs = parse_sra_runs(SRA_XML)
    assert len(runs) == 1
    assert runs[0].accession == "SRR1"
    assert runs[0].sample_accession == "SAMN1"
    assert runs[0].read_count == 1234
    assert runs[0].layout == LibraryLayout.PAIRED


def test_parse_sra_runs_is_empty_on_a_non_xml_payload():
    assert parse_sra_runs("<not xml") == []


@respx.mock
def test_fetch_study_keeps_the_record_and_reads_the_title(tmp_path):
    route = respx.get(EFETCH).mock(return_value=httpx.Response(200, text=BIOPROJECT))
    source = _source(tmp_path)

    study = source.fetch_study("PRJNA1")

    assert study.accession == "PRJNA1"
    assert study.title == "A soil 16S survey"
    assert study.publication_ids == ["31406327"]
    assert study.source.value == "sra"
    assert route.call_count == 1
    assert (tmp_path / "raw" / "PRJNA1" / "bioproject.xml").exists()


@respx.mock
def test_fetch_runs_resolves_ena_mirror_urls(tmp_path):
    respx.get(ESEARCH).mock(
        return_value=httpx.Response(200, json={"esearchresult": {"idlist": ["1"]}})
    )
    respx.get(EFETCH).mock(return_value=httpx.Response(200, text=SRA_XML))
    respx.get(FILEREPORT).mock(
        return_value=httpx.Response(
            200,
            json=[
                {
                    "run_accession": "SRR1",
                    "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/SRR1.gz",
                    "fastq_md5": "abc123",
                }
            ],
        )
    )
    source = _source(tmp_path)

    runs = source.fetch_runs("SRP1")

    assert [run.accession for run in runs] == ["SRR1"]
    assert runs[0].urls == ["https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR1.gz"]
    assert runs[0].checksums == ["abc123"]


@respx.mock
def test_fetch_runs_with_no_search_hits_returns_nothing(tmp_path):
    respx.get(ESEARCH).mock(
        return_value=httpx.Response(200, json={"esearchresult": {"idlist": []}})
    )
    source = _source(tmp_path)
    assert source.fetch_runs("SRP1") == []


SRA_XML_PLATFORM = SRA_XML.replace(
    "</LIBRARY_DESCRIPTOR></DESIGN>",
    "</LIBRARY_DESCRIPTOR></DESIGN>"
    "<PLATFORM><ILLUMINA><INSTRUMENT_MODEL>MiSeq</INSTRUMENT_MODEL></ILLUMINA></PLATFORM>",
)


def test_sra_term_maps_the_query():
    from ampliconflow.catalog.query import Query
    from ampliconflow.sources.sra import _sra_term

    term = _sra_term(Query(target_gene="16S", platform="ILLUMINA", years=(2019, 2021)))
    assert "AMPLICON[Strategy]" in term
    assert '"16S"[All Fields]' in term
    assert '"2019:2021"[PDAT]' in term


def test_parse_experiment_packages_reads_study_sample_and_platform():
    from ampliconflow.sources.sra import parse_experiment_packages

    records = parse_experiment_packages(SRA_XML_PLATFORM)
    assert records[0]["study"] == "SRP1"
    assert records[0]["sample"] == "SAMN1"
    assert records[0]["platform"] == "illumina"


def test_search_refuses_geography(tmp_path):
    from ampliconflow.catalog.query import GeoFilter, Query
    from ampliconflow.errors import ConfigError

    with pytest.raises(ConfigError):
        _source(tmp_path).search(Query(geo=GeoFilter(place="Sweden")))


@respx.mock
def test_search_groups_studies_and_samples(tmp_path):
    from ampliconflow.catalog.query import Query

    respx.get(ESEARCH).mock(
        return_value=httpx.Response(200, json={"esearchresult": {"idlist": ["1"]}})
    )
    respx.get(EFETCH).mock(return_value=httpx.Response(200, text=SRA_XML))
    source = _source(tmp_path)

    result = source.search(Query(target_gene="16S"), limit=100)

    assert [study.accession for study in result.studies] == ["SRP1"]
    assert result.studies[0].source.value == "sra"
    assert result.studies[0].sample_count == 1
    assert [sample.accession for sample in result.samples] == ["SAMN1"]
    assert result.samples[0].source.value == "sra"
