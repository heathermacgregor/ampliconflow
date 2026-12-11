"""ENA source: fetch the raw metadata levels, keep them, then parse.

Rue's requirement (2026-09-10): fetch every level raw first (study, project, sample,
experiment, run, submission), keep each record, then parse. The raw submission, sample and
experiment records (aliases, sample names, titles, descriptions) are usually the key that
maps a run to the paper's sample table.

Fetching:

- study, sample, experiment and run come from the ENA portal API (`filereport`); the run
  report is flattened across the four levels and also names the submission accession.
- project (BioProject `PRJ...`) and submission come from the ENA browser XML API.

Every response is handed to a `RawStore` before anything is parsed. The models
(`Study`, `Sample`, `Run`) are a thin parse of records already on disk, so the original is
always recoverable.

Origin: the `sources/ena.py` stub. The legacy tree had three generations of ENA fetchers
(see PROVENANCE.md); this is the one kept, with the raw-first rule applied.
"""

from __future__ import annotations

import csv
import io
import json
import os
import re
import time
import xml.etree.ElementTree as ET
from datetime import date, timedelta
from pathlib import Path
from typing import Any
from urllib.parse import urlencode

import httpx

from ..cache import MetadataCache, cache_key
from ..models import DataSource, LibraryLayout, Run, Sample, SelectionSet, Study
from ..errors import SourceError
from ..net import RETRY_STATUS, http_get
from .fallback import NCBI_EUTILS, parse_sra_xml
from .raw import RawRecord, RawStore, default_root

PORTAL_URL = "https://www.ebi.ac.uk/ena/portal/api"
XML_URL = "https://www.ebi.ac.uk/ena/browser/api/xml"
SUMMARY_URL = "https://www.ebi.ac.uk/ena/browser/api/summary"
USER_AGENT = "ampliconflow/0.0.1 (+https://github.com/)"

# Portal result type per level. Runs live under `read_run`.
# The `filereport` result names. Note `read_experiment`: a bare `experiment` is rejected
# ("Result experiment is invalid"), and a study accession is not valid for `sample`.
PORTAL_RESULT = {
    "study": "study",
    "sample": "sample",
    "experiment": "read_experiment",
    "run": "read_run",
}
# Levels that only the browser XML API serves.
XML_LEVELS = ("project", "submission")
# The XML API accepts comma-separated accessions; fetch this many per request.
XML_BATCH = 100

# The read_run columns a find query reads (and the report keeps raw).
SEARCH_FIELDS = (
    "study_accession",
    "secondary_study_accession",
    "sample_accession",
    "secondary_sample_accession",
    "run_accession",
    "instrument_platform",
    "instrument_model",
    "library_strategy",
    "library_source",
    "library_layout",
    "target_gene",
    "first_public",
    "study_title",
    "sample_title",
    "experiment_title",
    "sample_description",
    "read_count",
    "base_count",
    "country",
    "location",
    "lat",
    "lon",
    "collection_date",
    "environment_biome",
    "environmental_medium",
    "environment_feature",
    "environment_material",
)

# ENA has no paging on the search endpoint: `offset` is rejected and `limit` tops out here,
# while `limit=0` truncates unpredictably. So an archive walk slices by date and re-fetches
# any slice that comes back full.
ENA_ROW_LIMIT = 100_000
MAX_SPLIT_DEPTH = 8
EARLIEST_PUBLIC_YEAR = 2007

RUN_FIELDS = (
    "study_accession",
    "secondary_study_accession",
    "sample_accession",
    "secondary_sample_accession",
    "experiment_accession",
    "run_accession",
    "submission_accession",
    "scientific_name",
    "tax_id",
    "library_strategy",
    "library_source",
    "library_selection",
    "library_layout",
    "instrument_platform",
    "instrument_model",
    "target_gene",
    "read_count",
    "base_count",
    "fastq_ftp",
    "fastq_md5",
    "study_title",
    "sample_title",
    "experiment_title",
    "sample_description",
    "host",
    "collection_date",
    "country",
)

# The `sample` result's own columns. Its default set is only
# sample_accession/description/study_accession, which omits the sample title and alias: the
# submitter's own sample id, and the key a paper's table links on. Asking for them
# explicitly is what keeps the label in the sample table a pipeline run writes. The sample
# report rejects the run-level fields (experiment_title, run_alias, library_name), so only
# the sample-level spellings can be carried here.
SAMPLE_FIELDS = (
    "sample_accession",
    "study_accession",
    "sample_title",
    "sample_alias",
    "sample_description",
    "description",
)


def _layout(text: str | None) -> LibraryLayout:
    return LibraryLayout.PAIRED if (text or "").upper() == "PAIRED" else LibraryLayout.SINGLE


def _text(element: Any, path: str, default: str | None = None) -> str | None:
    node = element.find(path) if element is not None else None
    if node is None:
        return default
    text = (node.text or "").strip()
    return text or default


def _library_layout(library: Any) -> str | None:
    if library is None:
        return None
    node = library.find("LIBRARY_LAYOUT")
    if node is None or len(node) == 0:
        return None
    return node[0].tag.strip().lower()


def parse_experiment_xml(text: str) -> list[dict[str, Any]]:
    """Parse ENA experiment XML into per-experiment records.

    Carries the library descriptor (name, strategy, source, selection, layout and the
    construction protocol), the design description, the instrument model and any
    EXPERIMENT_ATTRIBUTE tags. The library construction protocol is free text, so it is
    where the PCR conditions and primer detail often survive.
    """
    root = ET.fromstring(text)
    elements = [root] if root.tag == "EXPERIMENT" else root.findall(".//EXPERIMENT")
    records: list[dict[str, Any]] = []
    for element in elements:
        library = element.find("DESIGN/LIBRARY_DESCRIPTOR")
        study_ref = element.find("STUDY_REF")
        sample_desc = element.find("SAMPLE_DESCRIPTOR")
        attributes: dict[str, str] = {}
        for attribute in element.findall(".//EXPERIMENT_ATTRIBUTE"):
            tag = (attribute.findtext("TAG") or "").strip()
            value = attribute.findtext("VALUE")
            if tag and value is not None:
                attributes[tag] = value.strip()
        columns = {
            "library_name": _text(library, "LIBRARY_NAME"),
            "library_strategy": _text(library, "LIBRARY_STRATEGY"),
            "library_source": _text(library, "LIBRARY_SOURCE"),
            "library_selection": _text(library, "LIBRARY_SELECTION"),
            "library_layout": _library_layout(library),
            "library_construction_protocol": _text(library, "LIBRARY_CONSTRUCTION_PROTOCOL"),
            "design_description": _text(element, "DESIGN/DESIGN_DESCRIPTION"),
            "instrument_model": _text(element, ".//INSTRUMENT_MODEL"),
            "targeted_loci": _text(element, ".//TARGETED_LOCI"),
        }
        records.append(
            {
                "accession": (element.get("accession") or "").strip(),
                "study_accession": study_ref.get("accession") if study_ref is not None else None,
                "sample_accession": (
                    sample_desc.get("accession") if sample_desc is not None else None
                ),
                "biosample_accession": _text(element, ".//SAMPLE_DESCRIPTOR//EXTERNAL_ID"),
                "columns": {key: value for key, value in columns.items() if value is not None},
                "attributes": attributes,
                "xml": ET.tostring(element, encoding="unicode"),
            }
        )
    return records


def _ftp_urls(value: str | None) -> list[str]:
    return [f"https://{part}" for part in (value or "").split(";") if part]


def _ftp_md5s(value: str | None) -> list[str]:
    return [part.strip() for part in (value or "").split(";") if part.strip()]


_RUN_ACCESSION = re.compile(r"^[EDSR]RR\d+$", re.IGNORECASE)
_STUDY_LIKE = re.compile(r"^(PRJ[EDN][A-Z]?|CRA)\d+$", re.IGNORECASE)


def looks_like_run(accession: str) -> bool:
    """Whether an accession names a single run (ERR/SRR/DRR), not a study."""
    return bool(_RUN_ACCESSION.match(accession))


# The portal fields that can name the amplicon target. Joined, not chosen: a run may say it
# in any of them, and the marker gate wants the whole sentence it was said in.
_MARKER_TEXT_FIELDS = (
    "design_description",
    "description",
    "experiment_title",
    "experiment_alias",
    "sample_title",
    "sample_description",
    "run_alias",
    "study_title",
)


def _marker_text(row: dict[str, Any]) -> str | None:
    parts = [str(row.get(field)).strip() for field in _MARKER_TEXT_FIELDS if row.get(field)]
    joined = " | ".join(part for part in parts if part)
    return joined or None


def _run_from_row(row: dict[str, Any]) -> Run:
    """A Run from one portal `read_run` row."""
    accession = row["run_accession"]
    return Run(
        accession=accession,
        sample_accession=row.get("sample_accession") or accession,
        source=DataSource.ENA,
        layout=_layout(row.get("library_layout")),
        read_count=int(row["read_count"]) if row.get("read_count") else None,
        library_strategy=(str(row.get("library_strategy")).strip() or None)
        if row.get("library_strategy")
        else None,
        description=_marker_text(row),
        urls=_ftp_urls(row.get("fastq_ftp")),
        checksums=_ftp_md5s(row.get("fastq_md5")),
    )


def parse_sample_xml(text: str) -> list[dict[str, Any]]:
    """Parse ENA / BioSample SAMPLE XML into per-sample records.

    A record carries the accession, the title, the scientific name and the submitted
    SAMPLE_ATTRIBUTE tags. Those tags are the custom columns the portal field catalog does
    not carry (pH, soil type, nitrate, ...), which is why the sample is fetched as XML.
    """
    root = ET.fromstring(text)
    elements = [root] if root.tag == "SAMPLE" else root.findall(".//SAMPLE")
    records: list[dict[str, Any]] = []
    for element in elements:
        attributes: dict[str, str] = {}
        for attribute in element.findall(".//SAMPLE_ATTRIBUTE"):
            tag = (attribute.findtext("TAG") or "").strip()
            value = attribute.findtext("VALUE")
            if tag and value is not None:
                attributes[tag] = value.strip()
        records.append(
            {
                "accession": (element.get("accession") or "").strip(),
                "title": (element.findtext("TITLE") or "").strip() or None,
                "scientific_name": (element.findtext(".//SCIENTIFIC_NAME") or "").strip() or None,
                "attributes": attributes,
                "xml": ET.tostring(element, encoding="unicode"),
            }
        )
    return records


_LOCATION = re.compile(r"(-?\d+(?:\.\d+)?)\s*([NS])\s+(-?\d+(?:\.\d+)?)\s*([EW])", re.I)


def location_to_lat_lon(text: str | None) -> tuple[float | None, float | None]:
    """Decimal latitude and longitude from an ENA `location` string (`35.033 N 135.784 E`)."""
    match = _LOCATION.search(text or "")
    if not match:
        return None, None
    latitude, north_south, longitude, east_west = match.groups()
    return (
        float(latitude) * (-1 if north_south.upper() == "S" else 1),
        float(longitude) * (-1 if east_west.upper() == "W" else 1),
    )


class ENASource:
    """Fetch ENA metadata raw, keep it, and expose thin parsed models."""

    name = "ena"

    def __init__(
        self,
        client: httpx.Client | None = None,
        *,
        store: RawStore | Path | str | None = None,
        portal_url: str = PORTAL_URL,
        xml_url: str = XML_URL,
        timeout: float = float(os.environ.get("AMPFLOW_ENA_TIMEOUT", "120")),
        cache: MetadataCache | None = None,
    ):
        self.client = client or httpx.Client(
            timeout=timeout, headers={"User-Agent": USER_AGENT}, follow_redirects=True
        )
        self.store = store if isinstance(store, RawStore) else (RawStore(store) if store else None)
        self.portal_url = portal_url.rstrip("/")
        self.xml_url = xml_url.rstrip("/")
        self.cache = cache

    def _raw_store(self) -> RawStore:
        if self.store is None:
            self.store = RawStore(default_root())
        return self.store

    def sample_rows(
        self, study_accession: str, *, attributes: bool = True
    ) -> dict[str, dict[str, Any]]:
        """A study's samples, keyed by accession, holding what the linker reads.

        The sample title, alias and description are where a paper's own sample id (R_001,
        S_011) usually survives, and that id is the key that links a published table to an
        archived sample. `lat`/`lon` are parsed out of the ENA `location` string so a table
        that only carries coordinates can link as well.

        `attributes=True` also pulls each sample's submitted XML attributes, because the
        custom columns are where an id hides when the portal fields do not carry it.
        """
        text, _ = self._get(
            f"{self.portal_url}/filereport",
            {
                "accession": study_accession,
                "result": "read_run",
                "format": "tsv",
                # Every title/alias/description field the portal offers for a run: the
                # experiment, the run and the sample each carry their own, and a submitter's
                # identifier can be in any of them. (There is no `submission` result in the
                # portal API: it answers 400. study_alias is the closest thing.)
                "fields": "sample_accession,sample_title,sample_alias,sample_description,"
                "experiment_title,experiment_alias,run_alias,study_alias,description,"
                "library_name,location,country,collection_date",
            },
        )
        lines = [line for line in text.splitlines() if line.strip()]
        if len(lines) < 2:
            return {}
        header = lines[0].split("\t")
        rows: dict[str, dict[str, Any]] = {}
        for line in lines[1:]:
            record: dict[str, Any] = dict(zip(header, line.split("\t"), strict=False))
            accession = (record.get("sample_accession") or "").strip()
            if not accession:
                continue
            latitude, longitude = location_to_lat_lon(record.get("location"))
            record["lat"] = latitude
            record["lon"] = longitude
            rows.setdefault(accession, record)
        if attributes and rows:
            # The sample XML carries every submitted attribute, tag and value. That is where
            # an archive often keeps the identifier a paper uses, and the portal's own field
            # list does not expose them. Batched, so this is a request or two per study.
            for sample in self.fetch_samples_xml(sorted(rows), study_accession=study_accession):
                row = rows.get(sample.accession)
                if row is not None and sample.attributes:
                    row["attributes"] = dict(sample.attributes)
        return rows

    # -- fallbacks (the portal is not the only copy of the metadata) -------------

    def _fallback_rows(
        self, result: str, accession: str, fields: tuple[str, ...] | None
    ) -> tuple[list[dict[str, Any]], str]:
        """Rows from a second source when the ENA portal API is unavailable.

        The portal answered 500 for every query on 2026-10-04 while the rest of EBI was
        healthy, which would have stalled a whole batch. `read_run` falls back to NCBI SRA
        (a different archive, through E-utilities) and a study record to the ENA browser
        summary API (a different EBI service, same archive).
        """
        if result in ("read_run", "run", "read_experiment", "experiment"):
            return self._sra_rows(accession)
        if result == "study":
            return self._browser_study_row(accession)
        if result == "sample":
            return self._sample_rows(accession)
        raise SourceError(
            f"no fallback for portal result {result!r} (accession {accession}); "
            "the ENA portal API is down"
        )

    def _sra_rows(self, study_accession: str) -> tuple[list[dict[str, Any]], str]:
        """A study's runs from NCBI SRA, in the portal `read_run` row shape."""
        search, _ = self._get_json(
            f"{NCBI_EUTILS}/esearch.fcgi",
            {
                "db": "sra",
                "term": study_accession,
                "retmax": "100000",
                "retmode": "json",
                "sort": "accession",
            },
        )
        ids = search.get("esearchresult", {}).get("idlist", [])
        rows: list[dict[str, Any]] = []
        url = f"{NCBI_EUTILS}/esearch.fcgi"
        for start in range(0, len(ids), 200):
            chunk = ids[start : start + 200]
            xml_text, url = self._get(
                f"{NCBI_EUTILS}/efetch.fcgi",
                {"db": "sra", "id": ",".join(chunk), "retmode": "xml"},
            )
            rows.extend(parse_sra_xml(xml_text))
        return rows, url

    def _sample_rows(self, accession: str) -> tuple[list[dict[str, Any]], str]:
        """Sample rows from the ENA browser XML API.

        Called either for a study (the samples its runs name) or for one sample accession,
        because both `fetch_study_bundle` (study-scoped) and `fetch_bundle` (run-scoped) read
        samples through this path.
        """
        if _STUDY_LIKE.match(accession):
            run_rows, url = self._sra_rows(accession)
            accessions = sorted(
                {r["sample_accession"] for r in run_rows if r.get("sample_accession")}
            )
        else:
            accessions, url = [accession], f"{self.xml_url}/{accession}"
        rows: list[dict[str, Any]] = []
        for sample in self.fetch_samples_xml(accessions):
            row: dict[str, Any] = {"sample_accession": sample.accession}
            if sample.attributes:
                row.update({key: str(value) for key, value in sample.attributes.items()})
            rows.append(row)
        return rows, url

    def _browser_study_row(self, accession: str) -> tuple[list[dict[str, Any]], str]:
        """A study record from the ENA browser summary API."""
        data, url = self._get_json(f"{SUMMARY_URL}/{accession}")
        summaries = data.get("summaries") or [{}]
        summary = summaries[0]
        return (
            [
                {
                    "study_accession": accession,
                    "study_title": summary.get("title"),
                    "study_name": summary.get("title"),
                    "description": summary.get("description"),
                }
            ],
            url,
        )

    def _keep(self, accession: str, level: str, payload: object, url: str) -> RawRecord:
        return self._raw_store().put(accession, level, payload, url)

    def _get(self, url: str, params: dict | None = None) -> tuple[str, str]:
        """Fetch a URL as text, through the cache when one is configured.

        Returns (text, canonical_url). On a cache hit the canonical URL stands in for the
        response URL, so a cached record and a live one read the same in the raw store.
        """
        key = cache_key(url, params)
        canonical = url if not params else f"{url}?{urlencode(sorted(params.items()))}"
        if self.cache is not None:
            cached = self.cache.get(key)
            if cached is not None:
                return cached, canonical
        response = http_get(self.client, url, params)
        text = response.text
        if self.cache is not None:
            self.cache.put(key, text, url=str(response.request.url))
        return text, str(response.request.url)

    def _get_json(
        self, url: str, params: dict | None = None, *, attempts: int = 5
    ) -> tuple[Any, str]:
        """Fetch a JSON body, retrying a malformed one.

        The ENA portal API intermittently truncates a response under load: a JSON
        array that never closes, so `json.loads` fails on the missing bracket. Retry
        the live fetch on a decode error, and never store a body that will not parse,
        since a fragment in the cache would fail every later read of the same URL. A
        cached entry that is itself malformed is treated as a miss.
        """
        key = cache_key(url, params)
        canonical = url if not params else f"{url}?{urlencode(sorted(params.items()))}"
        last: Exception | None = None
        for attempt in range(1, attempts + 1):
            if attempt == 1 and self.cache is not None:
                cached = self.cache.get(key)
                if cached is not None:
                    try:
                        return json.loads(cached), canonical
                    except json.JSONDecodeError:
                        pass  # a poisoned entry: ignore it and fetch afresh
            response = http_get(self.client, url, params)
            text = response.text
            try:
                parsed = json.loads(text)
            except json.JSONDecodeError as error:
                last = error
                if attempt < attempts:
                    time.sleep(0.5 * (2 ** (attempt - 1)))
                continue
            if self.cache is not None:
                self.cache.put(key, text, url=str(response.request.url))
            return parsed, str(response.request.url)
        assert last is not None
        raise last

    # -- fetching ---------------------------------------------------------------

    def fetch_portal(
        self, level: str, accession: str, *, fields: tuple[str, ...] | None = None
    ) -> RawRecord:
        """Fetch one portal record, keeping the raw rows before any parsing."""
        params = {
            "result": PORTAL_RESULT.get(level, level),
            "format": "json",
            "accession": accession,
        }
        if fields:
            params["fields"] = ",".join(fields)
        try:
            payload, url = self._get_json(f"{self.portal_url}/filereport", params)
        except httpx.HTTPStatusError as error:
            if error.response.status_code not in RETRY_STATUS:
                raise
            rows, url = self._fallback_rows(PORTAL_RESULT.get(level, level), accession, fields)
            return self._keep(accession, level, rows, url)
        return self._keep(accession, level, payload, url)

    def fetch_xml(self, level: str, accession: str) -> RawRecord:
        """Fetch one browser-XML record (project, submission), keeping the raw text."""
        text, url = self._get(f"{self.xml_url}/{accession}")
        return self._keep(accession, level, text, url)

    def fetch_sample_xml(self, accession: str, *, study_accession: str | None = None) -> Sample:
        """Fetch one sample as XML (custom attributes included), keep it raw, parse thin."""
        text, url = self._get(f"{self.xml_url}/{accession}")
        self._keep(accession, "sample", text, url)
        records = parse_sample_xml(text)
        record: dict[str, Any] = (
            records[0] if records else {"accession": accession, "attributes": {}}
        )
        return Sample(
            accession=record["accession"] or accession,
            study_accession=study_accession or "",
            source=DataSource.ENA,
            attributes=dict(record["attributes"]),
        )

    def _xml_records(self, accessions: list[str], parse) -> list[dict[str, Any]]:
        """Parse the XML for a comma-joined accession request, isolating an unknown one.

        The ENA XML API answers 404 for the whole request when any single accession is
        unknown, so one stale accession used to fail the study. On a 404 bisect the
        chunk: a request that parses yields its records, and a lone accession that
        still 404s is skipped, because it does not exist.
        """
        try:
            text, _ = self._get(f"{self.xml_url}/{','.join(accessions)}")
        except httpx.HTTPStatusError as error:
            if error.response.status_code != 404:
                raise
            if len(accessions) == 1:
                return []
            mid = len(accessions) // 2
            return self._xml_records(accessions[:mid], parse) + self._xml_records(
                accessions[mid:], parse
            )
        return list(parse(text))

    def fetch_samples_xml(
        self,
        accessions: list[str],
        *,
        study_accession: str | None = None,
        batch: int = XML_BATCH,
    ) -> list[Sample]:
        """Fetch many samples as XML, batched.

        The XML API takes comma-separated accessions, so this is one request per `batch`
        accessions rather than one per sample. Each sample's XML element is kept raw under
        its own accession.
        """
        samples: list[Sample] = []
        for start in range(0, len(accessions), batch):
            chunk = accessions[start : start + batch]
            url = f"{self.xml_url}/{','.join(chunk)}"
            for record in self._xml_records(chunk, parse_sample_xml):
                if not record["accession"]:
                    continue
                self._keep(record["accession"], "sample", record["xml"], url)
                samples.append(
                    Sample(
                        accession=record["accession"],
                        study_accession=study_accession or "",
                        source=DataSource.ENA,
                        attributes=dict(record["attributes"]),
                    )
                )
        return samples

    def fetch_experiment_xml(self, accession: str) -> dict[str, Any]:
        """Fetch one experiment's XML, keep it raw, and return its mapped library columns."""
        text, url = self._get(f"{self.xml_url}/{accession}")
        self._keep(accession, "experiment", text, url)
        records = parse_experiment_xml(text)
        return records[0] if records else {"accession": accession, "columns": {}, "attributes": {}}

    def fetch_experiments_xml(
        self, accessions: list[str], *, batch: int = XML_BATCH
    ) -> list[dict[str, Any]]:
        """Fetch many experiments as XML, batched, keeping each element raw."""
        records: list[dict[str, Any]] = []
        for start in range(0, len(accessions), batch):
            chunk = accessions[start : start + batch]
            url = f"{self.xml_url}/{','.join(chunk)}"
            for record in self._xml_records(chunk, parse_experiment_xml):
                if not record["accession"]:
                    continue
                self._keep(record["accession"], "experiment", record["xml"], url)
                records.append(record)
        return records

    def fetch_level(self, level: str, accession: str) -> RawRecord:
        if level in XML_LEVELS:
            return self.fetch_xml(level, accession)
        return self.fetch_portal(level, accession, fields=RUN_FIELDS if level == "run" else None)

    def fetch_run(self, run_accession: str) -> RawRecord:
        return self.fetch_portal("run", run_accession, fields=RUN_FIELDS)

    def fetch_bundle(self, run_accession: str) -> dict[str, RawRecord]:
        """Fetch every level for a run, raw, and keep each record.

        The run report names the other accessions, so the run record is fetched first and
        the rest follow from it.
        """
        bundle: dict[str, RawRecord] = {}
        run = self.fetch_run(run_accession)
        bundle["run"] = run
        rows = run.payload if isinstance(run.payload, list) else [run.payload]
        row = rows[0] if rows and isinstance(rows[0], dict) else {}

        accessions = {
            "study": row.get("study_accession") or row.get("secondary_study_accession"),
            "sample": row.get("sample_accession") or row.get("secondary_sample_accession"),
            "experiment": row.get("experiment_accession"),
            "submission": row.get("submission_accession"),
        }
        for level, accession in accessions.items():
            if not accession:
                continue
            bundle[level] = self.fetch_level(level, accession)

        project = row.get("secondary_study_accession")
        if project and project.upper().startswith("PRJ"):
            bundle["project"] = self.fetch_xml("project", project)
        return bundle

    def _report_rows(self, result: str, study_accession: str) -> RawRecord:
        """All columns for a study level, via `filereport` with fields=all."""
        params = {
            "accession": study_accession,
            "result": result,
            "fields": "all",
            "format": "json",
        }
        text, url = self._get(f"{self.portal_url}/filereport", params)
        payload = json.loads(text) if text.strip() else []
        if self.store is None:
            return RawRecord(accession=f"{study_accession}-{result}-all", level=result,
                             url=url, fetched_at="", sha256="", payload=payload)
        return self.store.put(f"{study_accession}-{result}-all", result, payload, url)

    def _study_rows(
        self, result: str, study_accession: str, fields: tuple[str, ...] | None
    ) -> RawRecord:
        # The `search` endpoint, not `filereport`: `filereport` requires an `accession`, and
        # rejects `result=sample` for a study accession outright.
        params = {
            "result": result,
            "format": "json",
            "query": f"study_accession={study_accession}",
            "limit": str(ENA_ROW_LIMIT),
        }
        if fields:
            params["fields"] = ",".join(fields)
        try:
            payload, url = self._get_json(f"{self.portal_url}/search", params)
        except httpx.HTTPStatusError as error:
            if error.response.status_code not in RETRY_STATUS:
                raise
            rows, url = self._fallback_rows(result, study_accession, fields)
            return self._keep(study_accession, result, rows, url)
        return self._keep(study_accession, result, payload, url)

    def fetch_study_bundle(
        self, study_accession: str, *, max_runs: int | None = None
    ) -> dict[str, object]:
        """Fetch a study's metadata raw: the study, its runs, its samples, and a per-run
        bundle for every run (capped by `max_runs`).

        Every response is kept by the raw store before anything is parsed, so dropping the
        parse step never loses the original fields.
        """
        study = self.fetch_portal("study", study_accession)
        # Every portal column, not a curated subset: the release must carry the archive
        # record in full. `search` returns only a default column set, so the report
        # endpoint is used with fields=all for runs and experiments.
        try:
            runs = self._report_rows("read_run", study_accession)
            experiments_report = self._report_rows("read_experiment", study_accession)
        except Exception:
            runs = self._study_rows("read_run", study_accession, None)
            experiments_report = None
        if not (isinstance(runs.payload, list) and runs.payload):
            runs = self._study_rows("read_run", study_accession, None)
        if experiments_report is not None and not (
            isinstance(experiments_report.payload, list) and experiments_report.payload
        ):
            experiments_report = None
        samples = self._study_rows("sample", study_accession, SAMPLE_FIELDS)

        rows = runs.payload if isinstance(runs.payload, list) else []
        limit = len(rows) if max_runs is None else min(max_runs, len(rows))
        bundles: dict[str, dict[str, RawRecord]] = {}
        for row in rows[:limit]:
            accession = row.get("run_accession") if isinstance(row, dict) else None
            if accession:
                bundles[accession] = self.fetch_bundle(accession)
        return {"study": study, "runs": runs, "samples": samples,
                "experiments": experiments_report, "bundles": bundles}

    # -- parsing (thin, from the raw records) -----------------------------------

    def fetch_runs(self, study_accession: str) -> list[Run]:
        """Runs of a study, from raw records kept during discovery."""
        record = self._study_rows("read_run", study_accession, RUN_FIELDS)
        rows = record.payload if isinstance(record.payload, list) else []
        runs: list[Run] = []
        for row in rows:
            accession = row.get("run_accession")
            if not accession:
                continue
            runs.append(_run_from_row(row))
        return runs

    def run_by_accession(self, accession: str) -> Run | None:
        """A single run's parsed model, for the downloader.

        Goes through `fetch_run`, so the raw row is kept by the raw store first (the
        raw-first rule holds for a one-off run exactly as it does for a study).
        """
        record = self.fetch_run(accession)
        rows = record.payload if isinstance(record.payload, list) else [record.payload]
        for row in rows:
            if isinstance(row, dict) and row.get("run_accession"):
                return _run_from_row(row)
        return None

    def fetch_samples(self, study_accession: str) -> list[Sample]:
        record = self._study_rows("sample", study_accession, None)
        rows = record.payload if isinstance(record.payload, list) else []
        samples: list[Sample] = []
        for row in rows:
            accession = row.get("sample_accession")
            if not accession:
                continue
            samples.append(
                Sample(
                    accession=accession,
                    study_accession=study_accession,
                    source=DataSource.ENA,
                    attributes={key: str(value) for key, value in row.items()},
                )
            )
        return samples

    def fetch_study(self, accession: str) -> Study:
        record = self.fetch_portal("study", accession)
        rows = record.payload if isinstance(record.payload, list) else [record.payload]
        row = rows[0] if rows and isinstance(rows[0], dict) else {}
        return Study(
            accession=accession,
            source=DataSource.ENA,
            title=row.get("study_title") or row.get("study_name"),
            platform=row.get("instrument_platform"),
        )

    def search(self, query, *, limit: int = 5_000, whole: bool = False) -> SelectionSet:
        """Studies matching a query.

        Two modes. The default reads one capped window of ENA `read_run`: fast, but a window
        rather than the archive, so `limit` bounds it. `whole=True` walks the archive in date
        slices instead (ENA is not pageable), which visits every matching run once.
        """
        if whole:
            rows = self._scan_archive(query)
        else:
            rows = self._fetch_rows(query.server_conditions(), limit=limit, keep=True)
        return self._selection_set(query, rows, keep_samples=not whole)

    def _fetch_rows(self, conditions, *, limit, fmt: str = "json", keep: bool = False):
        """One ENA search request as rows. `fmt` picks JSON (small windows) or TSV (slices)."""
        params = {
            "result": "read_run",
            "format": fmt,
            "fields": ",".join(SEARCH_FIELDS),
            "query": " AND ".join(conditions),
            "limit": str(limit),
        }
        if fmt == "json":
            rows, url = self._get_json(f"{self.portal_url}/search", params)
        else:
            text, url = self._get(f"{self.portal_url}/search", params)
            rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
        if keep:
            self._keep("search", "read_run", rows, url)
        return rows

    def _scan_archive(self, query):
        """Yield every matching row, walking ENA's `first_public` window in slices."""
        conditions = query.server_conditions()
        start = date(query.years[0], 1, 1) if query.years else date(EARLIEST_PUBLIC_YEAR, 1, 1)
        end = date(query.years[1] + 1, 1, 1) if query.years else date.today() + timedelta(days=1)
        seen: set[str] = set()
        yield from self._scan_window(conditions, start, end, seen, 0)

    def _scan_window(self, conditions, start, end, seen: set, depth: int):
        """Yield one date slice, halving it first if it came back at the row cap."""
        window = conditions + [
            f"first_public>={start.isoformat()}",
            f"first_public<{end.isoformat()}",
        ]
        rows = self._fetch_rows(window, limit=ENA_ROW_LIMIT, fmt="tsv")
        if len(rows) < ENA_ROW_LIMIT or depth >= MAX_SPLIT_DEPTH or (end - start).days <= 1:
            for row in rows:
                accession = row.get("run_accession")
                if accession and accession in seen:
                    continue
                if accession:
                    seen.add(accession)
                yield row
            return
        middle = start + (end - start) / 2
        yield from self._scan_window(conditions, start, middle, seen, depth + 1)
        yield from self._scan_window(conditions, middle, end, seen, depth + 1)

    def _selection_set(self, query, rows, *, keep_samples: bool = True) -> SelectionSet:
        """Group rows into studies (and, in window mode, keep their samples)."""
        studies: dict[str, dict[str, Any]] = {}
        samples: dict[str, Sample] = {}
        for row in rows:
            if not isinstance(row, dict) or not query.matches_run(row):
                continue
            accession = row.get("study_accession") or row.get("secondary_study_accession")
            if not accession:
                continue
            entry = studies.setdefault(
                accession,
                {
                    "runs": set(),
                    "samples": set(),
                    "platforms": set(),
                    "title": row.get("study_title"),
                },
            )
            if row.get("run_accession"):
                entry["runs"].add(row["run_accession"])
            sample = row.get("sample_accession") or row.get("secondary_sample_accession")
            if sample:
                entry["samples"].add(sample)
                if keep_samples:
                    samples.setdefault(
                        sample,
                        Sample(accession=sample, study_accession=accession, source=DataSource.ENA),
                    )
            if row.get("instrument_platform"):
                entry["platforms"].add(row["instrument_platform"])

        minimum = query.min_samples_per_study
        kept = [
            (accession, entry)
            for accession, entry in studies.items()
            if minimum is None or len(entry["samples"]) >= minimum
        ]
        kept.sort(key=lambda item: (-len(item[1]["samples"]), item[0]))
        kept_accessions = {accession for accession, _ in kept}
        return SelectionSet(
            query=query.model_dump(mode="json"),
            created_at=date.today(),
            studies=[
                Study(
                    accession=accession,
                    source=DataSource.ENA,
                    bioproject=accession,
                    title=entry["title"],
                    platform=", ".join(sorted(entry["platforms"])) or None,
                    sample_count=len(entry["samples"]),
                )
                for accession, entry in kept
            ],
            samples=[
                sample for sample in samples.values() if sample.study_accession in kept_accessions
            ],
        )
