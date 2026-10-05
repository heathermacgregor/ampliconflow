"""Tests for the metadata fallback: when the ENA portal is down, another copy answers.

On 2026-10-04 the ENA portal API answered HTTP 500 for every query while the rest of EBI
stayed healthy. These tests pin the second and third copies of the metadata (the SRA
E-utilities route and the browser summary route) so a portal outage is a degraded mode, not
a stopped batch.
"""

from __future__ import annotations

import httpx
import respx

from ampliconflow.sources.ena import ENASource
from ampliconflow.sources.fallback import parse_sra_xml

SRA_XML = """<EXPERIMENT_PACKAGE_SET>
 <EXPERIMENT_PACKAGE>
  <EXPERIMENT accession="ERX1" alias="a"><TITLE>run one</TITLE>
   <DESIGN><LIBRARY_DESCRIPTOR>
     <LIBRARY_STRATEGY>AMPLICON</LIBRARY_STRATEGY>
     <LIBRARY_SOURCE>GENOMIC</LIBRARY_SOURCE>
     <LIBRARY_SELECTION>PCR</LIBRARY_SELECTION>
     <LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>
   </LIBRARY_DESCRIPTOR></DESIGN>
   <PLATFORM><ILLUMINA><INSTRUMENT_MODEL>Illumina MiSeq</INSTRUMENT_MODEL></ILLUMINA></PLATFORM>
  </EXPERIMENT>
  <STUDY accession="ERP1"><DESCRIPTOR><STUDY_TITLE>Study</STUDY_TITLE></DESCRIPTOR></STUDY>
  <SAMPLE accession="ERS1"><TITLE>S1</TITLE>
    <SAMPLE_NAME><SCIENTIFIC_NAME>soil metagenome</SCIENTIFIC_NAME></SAMPLE_NAME></SAMPLE>
  <RUN_SET><RUN accession="ERR1" total_spots="100" total_bases="2000">
    <SRAFiles>
      <SRAFile url="http://ftp.sra.ebi.ac.uk/vol1/run/ERR1/ERR1_1.fastq.gz" md5="abc"
               semantic_name="fastq" supertype="Original"/>
      <SRAFile url="https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR1/ERR1"
               semantic_name="SRA Normalized" supertype="Primary ETL"/>
    </SRAFiles>
  </RUN></RUN_SET>
 </EXPERIMENT_PACKAGE>
</EXPERIMENT_PACKAGE_SET>"""


def test_parse_sra_xml_maps_to_the_portal_row_shape() -> None:
    rows = parse_sra_xml(SRA_XML)
    assert len(rows) == 1
    row = rows[0]
    assert row["run_accession"] == "ERR1"
    assert row["sample_accession"] == "ERS1"
    assert row["study_accession"] == "ERP1"
    assert row["library_strategy"] == "AMPLICON"
    assert row["library_layout"] == "PAIRED"
    assert row["read_count"] == "100"
    assert row["base_count"] == "2000"
    # Only the original fastq is a data file; the SRA-normalized copy is not.
    assert row["fastq_ftp"] == "ftp.sra.ebi.ac.uk/vol1/run/ERR1/ERR1_1.fastq.gz"
    assert row["fastq_md5"] == "abc"


@respx.mock
def test_fetch_runs_falls_back_to_sra_when_the_portal_is_down(tmp_path) -> None:
    """The portal 500s; the runs still come back, from NCBI SRA."""
    respx.route(host="www.ebi.ac.uk").mock(return_value=httpx.Response(500))

    def ncbi(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith("/esearch.fcgi"):
            return httpx.Response(200, json={"esearchresult": {"idlist": ["1"]}})
        return httpx.Response(200, text=SRA_XML)

    respx.route(host="eutils.ncbi.nlm.nih.gov").mock(side_effect=ncbi)

    runs = ENASource(store=tmp_path / "raw").fetch_runs("PRJEB2206")

    assert [r.accession for r in runs] == ["ERR1"]
    assert runs[0].library_strategy == "AMPLICON"
    assert runs[0].read_count == 100
    assert runs[0].urls == ["https://ftp.sra.ebi.ac.uk/vol1/run/ERR1/ERR1_1.fastq.gz"]


@respx.mock
def test_fetch_study_falls_back_to_the_browser_summary(tmp_path) -> None:
    def ebi(request: httpx.Request) -> httpx.Response:
        if "/summary/" in request.url.path:
            return httpx.Response(
                200, json={"summaries": [{"title": "Grote Nete", "description": "d"}]}
            )
        return httpx.Response(500)  # the portal, and every retry of it

    respx.route(host="www.ebi.ac.uk").mock(side_effect=ebi)

    study = ENASource(store=tmp_path / "raw").fetch_study("PRJNA630593")

    assert study.title == "Grote Nete"
