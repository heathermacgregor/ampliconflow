"""SRA source (NCBI): BioProjects (PRJNA), SRA studies (SRP), samples (SAMN), runs (SRR).

Discovery and metadata come from NCBI E-utilities: the BioProject record for a study (title
and declared publications) and the SRA records for its runs (accession, sample, layout, spot
count). Every response is handed to a `RawStore` before it is parsed (Rue's raw-first rule,
2026-09-10), so the original is recoverable and a second run is offline.

The reads themselves are resolved from the ENA file report, which mirrors SRA and serves the
same runs under the same accession, so `download_study` needs no change. That is stated here
rather than hidden: `--source sra` is an NCBI view of the metadata and an ENA download of
the data.

Origin: the `sources/sra.py` stub (`SRA ingest lands in P3`). Discovery is a capped
`esearch` over `AMPLICON[Strategy]` plus the gene, platform and year terms; it refuses
geography and the archive walk rather than guessing at them.
"""

from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from datetime import date
from typing import Any
from urllib.parse import urlencode

import httpx

from ..cache import MetadataCache, cache_key
from ..errors import ConfigError
from ..models import DataSource, LibraryLayout, Run, Sample, SelectionSet, Study
from .raw import RawRecord, RawStore

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENA_PORTAL = "https://www.ebi.ac.uk/ena/portal/api"
USER_AGENT = "ampliconflow/0.0.1 (+https://github.com/)"

# SRA run and study accessions (SRA, ENA and DDBJ share the pattern with a different letter).
RUN_RE = re.compile(r"^[SED]RR\d+$", re.IGNORECASE)
STUDY_RE = re.compile(r"^[SED]RP\d+$", re.IGNORECASE)
# ENA file-report columns a run's reads are read from.
READ_FIELDS = ("run_accession", "fastq_ftp", "fastq_md5", "submitted_ftp", "submitted_md5")


def looks_like_run(accession: str) -> bool:
    """Whether a string is an SRA run accession (SRR/ERR/DRR)."""
    return bool(RUN_RE.match(accession.strip()))


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1].lower()


def _text(element: ET.Element | None) -> str | None:
    if element is None:
        return None
    value = re.sub(r"\s+", " ", "".join(element.itertext())).strip()
    return value or None


def parse_bioproject(xml_text: str) -> tuple[str | None, list[str]]:
    """A BioProject record's title and the PMIDs it declares."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return None, []
    title = _text(next(iter(root.iter("Title")), None))
    pmids: list[str] = []
    for publication in root.iter("Publication"):
        value = (publication.get("id") or "").strip()
        if value and value not in pmids:
            pmids.append(value)
    return title, pmids


def _sra_term(query) -> str:
    """The esearch term for a find query, in SRA's field vocabulary.

    SRA carries the strategy, the gene (as free text), the platform and the publication date;
    it has no country field, so geography is refused by `search` rather than pushed here.
    """
    terms = ["AMPLICON[Strategy]"]
    for value in (query.target_gene, query.region, query.environment, query.text, query.platform):
        if value:
            terms.append(f'"{value}"[All Fields]')
    if query.years:
        terms.append(f'"{query.years[0]}:{query.years[1]}"[PDAT]')
    return " AND ".join(terms)


def parse_experiment_packages(xml_text: str) -> list[dict[str, Any]]:
    """The (study, sample, platform, title) of each SRA experiment package, tolerated."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return []
    records: list[dict[str, Any]] = []
    for package in root.iter("EXPERIMENT_PACKAGE"):
        study = next(
            (node.get("accession") for node in package.iter("STUDY_REF") if node.get("accession")),
            None,
        )
        sample = next(
            (node.get("accession") for node in package.iter("SAMPLE") if node.get("accession")),
            None,
        )
        platform = next(
            (_local(child.tag) for node in package.iter("PLATFORM") for child in node if child.tag),
            None,
        )
        # The BioProject is how the same study is named in ENA (PRJEB/PRJNA), so it is the
        # key `find --source all` deduplicates on.
        bioproject = next(
            (
                (node.text or "").strip()
                for node in package.iter("EXTERNAL_ID")
                if (node.get("namespace") or "").lower() == "bioproject" and node.text
            ),
            None,
        )
        records.append(
            {
                "study": study or "",
                "sample": sample or "",
                "platform": platform or "",
                "bioproject": bioproject or "",
                "title": _text(next(iter(package.iter("TITLE")), None)),
            }
        )
    return records


def parse_sra_runs(xml_text: str) -> list[Run]:
    """The runs of an SRA `efetch` payload: accession, sample, layout, spot count.

    Tolerant on purpose: a record that is missing a field yields a run with that field
    empty, never a fabricated value, and a record with no run accession is dropped.
    """
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return []
    runs: list[Run] = []
    for package in root.iter("EXPERIMENT_PACKAGE"):
        sample_accession = next(
            (
                (node.get("accession") or "")
                for node in package.iter("SAMPLE")
                if node.get("accession")
            ),
            "",
        )
        paired = next(iter(package.iter("PAIRED")), None) is not None
        single = next(iter(package.iter("SINGLE")), None) is not None
        layout = (
            LibraryLayout.PAIRED
            if paired
            else (LibraryLayout.SINGLE if single else LibraryLayout.SINGLE)
        )
        strategy = next(
            (
                (node.text or "").strip()
                for node in package.iter("LIBRARY_STRATEGY")
                if (node.text or "").strip()
            ),
            None,
        )
        for node in package.iter("RUN"):
            accession = (node.get("accession") or "").strip()
            if not accession:
                continue
            spots = node.get("total_spots")
            runs.append(
                Run(
                    accession=accession,
                    sample_accession=sample_accession,
                    source=DataSource.SRA,
                    layout=layout,
                    read_count=int(spots) if spots and spots.isdigit() else None,
                    library_strategy=strategy,
                )
            )
    return runs


class SRASource:
    name = "sra"

    def __init__(
        self,
        *,
        client: httpx.Client | None = None,
        cache: MetadataCache | None = None,
        raw: RawStore | None = None,
        user_agent: str = USER_AGENT,
        timeout: float = 30.0,
    ):
        self.client = client or httpx.Client(
            headers={"User-Agent": user_agent}, timeout=timeout, follow_redirects=True
        )
        self.cache = cache
        self.raw = raw

    # -- fetching ---------------------------------------------------------------

    def _get(self, url: str, params: dict[str, Any] | None = None) -> tuple[str, str]:
        """Fetch a URL as text, through the cache when one is configured."""
        key = cache_key(url, params)
        canonical = url if not params else f"{url}?{urlencode(sorted(params.items()))}"
        if self.cache is not None:
            cached = self.cache.get(key)
            if cached is not None:
                return cached, canonical
        response = self.client.get(url, params=params)
        response.raise_for_status()
        text = response.text
        if self.cache is not None:
            self.cache.put(key, text, url=str(response.request.url))
        return text, str(response.request.url)

    def _keep(self, accession: str, level: str, payload: Any, url: str) -> RawRecord | None:
        """Hand a response to the raw store, when one is configured."""
        if self.raw is None:
            return None
        return self.raw.put(accession, level, payload, url)

    def _esearch(self, db: str, term: str, *, retmax: int = 100000) -> list[str]:
        text, url = self._get(
            f"{EUTILS}/esearch.fcgi",
            {"db": db, "term": term, "retmode": "json", "retmax": retmax},
        )
        payload = json.loads(text)
        self._keep(term, f"esearch_{db}", payload, url)
        return (payload.get("esearchresult", {}) or {}).get("idlist", []) or []

    def _efetch(self, db: str, ids: list[str], *, rettype: str = "xml") -> str:
        text, url = self._get(
            f"{EUTILS}/efetch.fcgi",
            {"db": db, "id": ",".join(ids), "rettype": rettype, "retmode": "xml"},
        )
        self._keep(f"{db}_{ids[0] if ids else 'none'}", f"efetch_{db}", text, url)
        return text

    # -- the study in front of us ----------------------------------------------

    def fetch_study(self, accession: str) -> Study:
        """A BioProject record as a `Study`: its title and any declared publications."""
        text, url = self._get(
            f"{EUTILS}/efetch.fcgi",
            {"db": "bioproject", "id": accession, "rettype": "xml", "retmode": "xml"},
        )
        self._keep(accession, "bioproject", text, url)
        title, pmids = parse_bioproject(text)
        return Study(accession=accession, source=DataSource.SRA, title=title, publication_ids=pmids)

    def fetch_runs(self, study_accession: str) -> list[Run]:
        """The study's runs from SRA, with read URLs resolved from the ENA mirror."""
        ids = self._esearch("sra", f"{study_accession}[Study]")
        if not ids:
            ids = self._esearch("sra", study_accession)
        if not ids:
            return []
        runs: list[Run] = []
        for start in range(0, len(ids), 500):
            runs.extend(parse_sra_runs(self._efetch("sra", ids[start : start + 500])))
        reads = self._ena_reads([run.accession for run in runs])
        for run in runs:
            run.urls, run.checksums = reads.get(run.accession, ([], []))
        return runs

    def run_by_accession(self, accession: str) -> Run | None:
        """One run by its SRA accession."""
        ids = self._esearch("sra", f"{accession}[Accession]", retmax=5)
        if not ids:
            return None
        runs = parse_sra_runs(self._efetch("sra", ids[:1]))
        for run in runs:
            if run.accession == accession:
                run.urls, run.checksums = self._ena_reads([run.accession]).get(accession, ([], []))
                return run
        return runs[0] if runs else None

    def fetch_samples(self, study_accession: str) -> list[Sample]:
        """The distinct samples named by the study's SRA runs (accessions only)."""
        seen: list[Sample] = []
        known: set[str] = set()
        for run in self.fetch_runs(study_accession):
            if run.sample_accession and run.sample_accession not in known:
                known.add(run.sample_accession)
                seen.append(
                    Sample(
                        accession=run.sample_accession,
                        study_accession=study_accession,
                        source=DataSource.SRA,
                    )
                )
        return seen

    def _ena_reads(self, accessions: list[str]) -> dict[str, tuple[list[str], list[str]]]:
        """Read URLs and checksums per run, from ENA's mirror of the same SRA runs.

        The reads are not on NCBI's E-utilities; ENA serves `fastq_ftp` for every mirrored
        run, which is what `download_study` consumes.
        """
        wanted = [accession for accession in accessions if accession]
        if not wanted:
            return {}
        query = " OR ".join(f'run_accession="{accession}"' for accession in wanted)
        text, url = self._get(
            f"{ENA_PORTAL}/filereport",
            {
                "result": "read_run",
                "query": query,
                "fields": ",".join(READ_FIELDS),
                "format": "json",
            },
        )
        self._keep(f"ena_reads_{wanted[0]}", "reads", text, url)
        try:
            rows = json.loads(text)
        except ValueError:
            return {}
        reads: dict[str, tuple[list[str], list[str]]] = {}
        for row in rows if isinstance(rows, list) else []:
            accession = row.get("run_accession")
            if not accession:
                continue
            reads[accession] = (_split_ftp(row), _split(row.get("fastq_md5")))
        return reads

    def search(self, query, *, limit: int = 5_000, whole: bool = False) -> SelectionSet:
        """Studies matching a query, from NCBI's SRA.

        A capped `esearch` over `AMPLICON[Strategy]`, not an archive walk: SRA has no date
        slice like ENA's `first_public`, so `whole` is refused. Geography is refused too:
        the SRA index carries no country field, and a place would silently degrade to a
        match on any field, which is worse than saying no.
        """
        if whole:
            raise ConfigError("--all walks ENA only; SRA discovery is a capped search")
        if query.geo.active():
            raise ConfigError(
                "SRA discovery has no geography (no country field); use the ENA source for "
                "--geo and --geo-near"
            )
        ids = self._esearch("sra", _sra_term(query), retmax=limit)
        empty = SelectionSet(query=query.model_dump(mode="json"), created_at=date.today())
        if not ids:
            return empty
        studies: dict[str, dict[str, Any]] = {}
        samples: dict[str, Sample] = {}
        for start in range(0, len(ids), 500):
            for record in parse_experiment_packages(self._efetch("sra", ids[start : start + 500])):
                accession = record["study"]
                if not accession:
                    continue
                entry = studies.setdefault(
                    accession,
                    {
                        "samples": set(),
                        "platforms": set(),
                        "title": record["title"],
                        "bioproject": record["bioproject"],
                    },
                )
                if not entry["bioproject"] and record["bioproject"]:
                    entry["bioproject"] = record["bioproject"]
                if record["sample"]:
                    entry["samples"].add(record["sample"])
                    samples.setdefault(
                        record["sample"],
                        Sample(
                            accession=record["sample"],
                            study_accession=accession,
                            source=DataSource.SRA,
                        ),
                    )
                if record["platform"]:
                    entry["platforms"].add(record["platform"])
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
                    source=DataSource.SRA,
                    bioproject=entry["bioproject"] or None,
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


def _split(value: Any) -> list[str]:
    if not value:
        return []
    return [part.strip() for part in str(value).split(";") if part.strip()]


def _split_ftp(row: dict[str, Any]) -> list[str]:
    """Absolute HTTPS URLs for the run's files, from the ENA report's FTP paths."""
    names = _split(row.get("fastq_ftp")) or _split(row.get("submitted_ftp"))
    return [f"https://{name}" if not name.startswith("http") else name for name in names]
