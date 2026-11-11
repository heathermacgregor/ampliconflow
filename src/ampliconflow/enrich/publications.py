"""Find the papers a study's data was published in.

An accession is not a publication key: asking an index for `PRJEB69514` finds nothing,
while the study *title* finds the paper. So the order is: what the archives declare, then
an exact title search, then a scored loose-title search confirmed by the submitter's
organization.

Declarations are read from both archives, because their coverage differs: ENA's study XML
(`<DB>PUBMED</DB>` / `center_name`) and NCBI's BioProject record (`<Publication>`, the
submitting `<Organization>`), where an SRA study's paper is attached. Searches run across
several indexes: Europe PMC (which also returns preprints, so bioRxiv and medRxiv are
covered), OpenAlex and Crossref (both carry author institutions). PubMed is the last
fallback, only when Europe PMC answered with nothing at all.

Every response is kept raw before it is parsed and cached on disk (Rue's raw-first rule,
2026-09-10), so a second run is offline and the original is recoverable. A publication
carries its provenance: the URL that answered, when, and the hash of the payload.

Origin: the legacy tree's `protocol_citation_db.py` and `batch_publication_enrich.py`
(see PROVENANCE.md). This is the finding-and-keeping half, ported to the package's rules;
the protocol extraction that consumes it is a later increment.
"""

from __future__ import annotations

import os
import re
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from difflib import SequenceMatcher
from typing import Any
from urllib.parse import urlencode, urljoin

import httpx
from pydantic import BaseModel, Field
from tenacity import retry, stop_after_attempt, wait_exponential

from ..cache import MetadataCache, cache_key
from ..errors import SourceError
from ..sources.raw import RawStore
from . import fulltext
from .pdf import extract_text, reader_available
from .protocols import ArticleFacts, article_facts, methods_from_text
from .review import Review, identifier_query
from .supplements import SupplementFacts, read_single_file, read_supplement

# Timeouts live on the request, not on the client. A client default of 30 s lets one study make a
# dozen slow calls, and a per-study alarm cannot interrupt a blocked socket: measured 2026-11-10, a
# study bounded at 45 s ran for 185 s. Each call now carries its own budget.
METADATA_TIMEOUT = 10.0
PDF_TIMEOUT = 30.0
MAX_JATS_CANDIDATES = 1
MAX_PDF_CANDIDATES = 2
PAPER_BUDGET = 120.0

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPE_PMC_FULL_TEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
EUROPE_PMC_SUPPLEMENT = (
    "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
)

# The supplement bundle Europe PMC serves can be large and slow; the client's 30 s default is
# too short for it (measured: PMC11090169 read-timed-out at 57.5 s, 2026-10-06), and a bundle
# that times out leaves the paper's sample table unread, so nothing links.
SUPPLEMENT_TIMEOUT = 180.0
PUBMED_SEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
PUBMED_SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
USER_AGENT = "ampliconflow/0.0.1 (+https://github.com/)"
ENA_XML = "https://www.ebi.ac.uk/ena/browser/api/xml"
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
OPENALEX = "https://api.openalex.org/works"
CROSSREF = "https://api.crossref.org/works"
UNPAYWALL = "https://api.unpaywall.org/v2/{doi}"
# A short pause between live calls to the open APIs: a burst is answered with 429.
DEFAULT_PACE = 0.25
# And a longer one between reading web candidates: those are publishers, not APIs, and the
# search engine that found them rate-limits quickly.
WEB_PACE = 1.0


MAILTO = "macgregor@berkeley.edu"  # a polite contact for the open APIs that ask for one
# A web search is the only index that sees a paywalled paper's data-availability statement,
# where the accession usually lives. Firecrawl is the search API; the key is read from the
# environment so the package carries no secret. No key means the search is skipped.
WEB_SEARCH = "https://api.firecrawl.dev/v1/search"
WEB_SEARCH_KEY_ENV = "FIRECRAWL_API_KEY"
DOI_RE = re.compile(r"10\.\d{4,9}/[-._;()/:A-Za-z0-9]+")
PII_RE = re.compile(r"S\d{10,}")
# A scored title match below this (or sharing fewer words) is not close enough to keep.
TITLE_CANDIDATE_THRESHOLD = 0.55
TITLE_CANDIDATE_MIN_SHARED = 3


class Publication(BaseModel):
    """One paper, with where the answer came from."""

    source: str  # europepmc | pubmed
    id: str  # pmid
    doi: str | None = None
    pmcid: str | None = None
    title: str | None = None
    journal: str | None = None
    year: int | None = None
    authors: str | None = None
    abstract: str | None = None
    methods: str | None = None  # the methods text, when a full text was read
    full_text_source: str | None = None  # jats, or pdf:pdftotext / pdf:pypdf
    full_text_error: str | None = None  # why a full text could not be read, when it could not
    # How the paper names the study accession when the match was made on the accession:
    # `declared` (its own data-availability statement), `reused` (someone else's dataset),
    # `mentioned`, or `absent`. A `reused` hit is a lead, not a match (issue 3).
    accession_role: str | None = None
    supplement_error: str | None = None  # why a supplement could not be read, when it could not
    evidence: dict[str, Any] = Field(default_factory=dict)  # what the page said, and where
    article: ArticleFacts | None = None  # captions, tables, links, supplement pointers
    supplement: SupplementFacts | None = None  # what the supplementary files held
    open_access: bool = False
    url: str | None = None
    # How the match was made: `declared` (the archive linked it), `verified` (exact title,
    # or a scored title the submitter's organization confirms), `candidate` (a scored
    # title only). A caller can trust `declared`/`verified` and treat `candidate` as a lead.
    match: str = "verified"
    match_score: float | None = None  # title similarity; 1.0 is an exact title
    affiliation: str | None = None  # the first author's affiliation, when the record has one
    affiliations: list[str] = Field(default_factory=list)  # every author affiliation seen
    organization_match: bool | None = None  # the submitter's organization seen in an affiliation
    provenance: dict[str, Any] = Field(default_factory=dict)


# A web hit is not always a paper. An archive page carries the sample attributes, a data dump
# carries the tables, and only a paper carries the methods. They are kept in their own lists so
# a release can say what it has and a caller can use each for what it is good at (Rue, 2026-09-19).
ARCHIVE_HOSTS = (
    "ncbi.nlm.nih.gov",
    "ebi.ac.uk",
    "ddbj.nig.ac.jp",
    "seqout.org",
    "omicsdi.org",
    "microbeatlas.org",
    "qiita.ucsd.edu",
    "mg-rast.org",
    "ebi.ac.uk/ena",
)
DATA_DUMP_HOSTS = (
    "zenodo.org",
    "figshare.com",
    "datadryad.org",
    "dryad.org",
    "osf.io",
    "mendeley.com",
    "kaggle.com",
    "dataverse",
    "gigadb.org",
    "protocols.io",
)


def _field(record: Any, name: str, default: Any = None) -> Any:
    """One field from a record that may be a model or the dict it was written as."""
    if isinstance(record, dict):
        return record.get(name, default)
    return getattr(record, name, default)


def record_kind(record: Any) -> str:
    """What a finder record is: ``paper``, ``archive_page``, ``data_dump`` or ``other``.

    The host decides first, because a Zenodo deposit has a DOI and a year and would otherwise
    look like a paper. A paper is a DOI with a journal or a year behind it.
    """
    evidence = _field(record, "evidence", {}) or {}
    url = str(
        _field(record, "url")
        or (evidence.get("url") if isinstance(evidence, dict) else "")
        or _field(record, "id")
        or ""
    )
    host = url.split("//")[-1].split("/")[0].lower()
    if any(known in host for known in DATA_DUMP_HOSTS):
        return "data_dump"
    doi = str(_field(record, "doi") or "").strip()
    if doi and (_field(record, "journal") or _field(record, "year")):
        return "paper"
    if any(known in host for known in ARCHIVE_HOSTS):
        return "archive_page"
    if doi:
        return "paper"  # a DOI without a journal is still a publication record
    return "other"


def bucket_artifact(artifact: dict[str, Any]) -> dict[str, Any]:
    """Split an artifact's confirmed records into papers, archive pages and data dumps.

    ``publications`` keeps the papers only. The other two get their own lists, because a release
    that called an NCBI BioProject page a publication was claiming something that was not true.
    """
    records = list(artifact.get("publications") or [])
    papers: list[Any] = []
    archive: list[Any] = []
    dumps: list[Any] = []
    other: list[Any] = []
    for record in records:
        kind = record_kind(record)
        if kind == "paper":
            papers.append(record)
        elif kind == "archive_page":
            archive.append(record)
        elif kind == "data_dump":
            dumps.append(record)
        else:
            other.append(record)
    artifact["publications"] = papers
    if archive:
        artifact["archive_pages"] = archive
    if dumps:
        artifact["data_dumps"] = dumps
    if other:
        artifact["other_matches"] = other
    return artifact


def _plain_name(name: str) -> str:
    """A file name reduced to what two sources agree on: letters and digits, lowercase."""
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def _evidence_names_the_accession(publication: Any) -> bool:
    """Whether a record's own evidence block carries the study accession."""
    evidence = getattr(publication, "evidence", None) or {}
    match = (evidence.get("match") or {}) if isinstance(evidence, dict) else {}
    return bool(match.get("accession"))


def link_confidence(publication: Any, accession: str | None) -> tuple[str, str]:
    """Whether this record's own text names the study accession.

    ``("demonstrated", how)`` when the paper declares or mentions the accession, else
    ``("unverified", why)``. A paper that retrieves someone else's data is a lead, not the
    source of this study, and a paper that never names the accession cannot be shown to
    describe it however well its title scores (2026-09-28).
    """
    if _evidence_names_the_accession(publication):
        return "demonstrated", "the record read for this link names the study accession"
    text = " ".join(str(_field(publication, name) or "") for name in ("abstract", "methods"))
    role = accession_role(text, accession) if accession else "absent"
    if role in ("declared", "mentioned"):
        return "demonstrated", f"the paper's own text names {accession} ({role})"
    if role == "reused":
        return "unverified", "the paper retrieves the data from elsewhere, so it is a lead, not this study's source"
    return "unverified", "the paper's own text does not name the study accession"


def _first(pattern: re.Pattern[str], text: str) -> str | None:
    """First regex match in a string, or None."""
    match = pattern.search(text or "")
    return match.group(0) if match else None


def _clean_title(title: str) -> str:
    """A title as a query term: drop the punctuation that breaks a phrase search."""
    return " ".join(part for part in title.replace('"', " ").replace(":", " ").split())


class PublicationFinder:
    """Europe PMC and PubMed, through one disk cache and one raw store."""

    def __init__(
        self,
        *,
        client: httpx.Client | None = None,
        cache: MetadataCache | None = None,
        raw: RawStore | None = None,
        user_agent: str = USER_AGENT,
        timeout: float = 30.0,
        pace: float = DEFAULT_PACE,
        email: str | None = None,
        text_root: str | None = None,
        parse_inline: bool = True,
    ):
        self.client = client or httpx.Client(
            headers={"User-Agent": user_agent}, timeout=timeout, follow_redirects=True
        )
        if cache is None:
            # Without a cache every query is a live call, and the same Europe PMC search is
            # repeated across studies. Measured 2026-11-10: seven Europe PMC calls at 3-10 s each
            # inside a single search. A default on-disk cache makes a rerun offline and collapses
            # duplicates within a run.
            from pathlib import Path

            cache = MetadataCache(Path.home() / ".cache" / "ampliconflow" / "metadata")
        self.cache = cache
        self._memo: dict[str, str] = {}
        self.pace = pace
        # Contact address for the open-access indexes (Unpaywall requires one). Without it the
        # ladder is skipped and only the PMC route is used, which is the old behaviour.
        self.email = email or os.environ.get("AMPLICONFLOW_EMAIL") or None
        # When a text root is set, every full text is written there with its provenance, and
        # `parse_inline=False` leaves parsing to a later, resumable step. Fetching and parsing have
        # different costs and different failures; keeping them apart is what bounds a batch run.
        self.text_root = text_root
        self.parse_inline = parse_inline
        # Set per search by `find`, and here too so a single `web_search` call has somewhere
        # to leave the leads it will not assert and the sources that did not answer.
        self.failures: list[str] = []
        self.candidates: list[Publication] = []
        self.raw = raw

    # -- fetching ---------------------------------------------------------------

    # A 5xx from a public API is normal; a lookup should survive it. Retry, then let the
    # caller move on to the other source rather than failing the whole search.
    @retry(stop=stop_after_attempt(3), wait=wait_exponential(multiplier=0.5, max=5), reraise=True)
    def _get(self, url: str, params: dict[str, Any]) -> tuple[str, str]:
        """One GET as text, through the cache. Returns (text, canonical url).

        The open APIs answer a burst with 429 (measured: a release sweep running alongside a
        relink did exactly that to OpenAlex and Crossref), so a live call is paced. A retry
        with backoff is deliberately left out: it made a suite run hang for minutes, and the
        pace removes the cause.
        """
        key = cache_key(url, params)
        canonical = f"{url}?{urlencode(sorted(params.items()))}"
        if key in self._memo:
            return self._memo[key], canonical
        if self.cache is not None:
            cached = self.cache.get(key)
            if cached is not None:
                return cached, canonical
        if self.pace:
            time.sleep(self.pace)
        try:
            response = self.client.get(url, params=params, timeout=METADATA_TIMEOUT)
            response.raise_for_status()
        except httpx.HTTPError as error:  # pragma: no cover - depends on the network
            raise SourceError(f"{url} failed: {error}") from error
        if self.cache is not None:
            self.cache.put(key, response.text, url=str(response.request.url))
        self._memo[key] = response.text
        return response.text, str(response.request.url)

    @retry(stop=stop_after_attempt(3), wait=wait_exponential(multiplier=0.5, max=5), reraise=True)
    def _post(self, url: str, body: dict[str, Any], headers: dict[str, str]) -> tuple[str, str]:
        """One POST as text, through the cache. Returns (text, canonical url)."""
        key = cache_key(url, body)
        canonical = f"{url}?{urlencode(sorted((k, str(v)) for k, v in body.items()))}"
        if self.cache is not None:
            cached = self.cache.get(key)
            if cached is not None:
                return cached, canonical
        try:
            response = self.client.post(url, json=body, headers=headers, timeout=METADATA_TIMEOUT)
            response.raise_for_status()
        except httpx.HTTPError as error:  # pragma: no cover - depends on the network
            raise SourceError(f"{url} failed: {error}") from error
        if self.cache is not None:
            self.cache.put(key, response.text, url=str(response.request.url))
        self._memo[key] = response.text
        return response.text, str(response.request.url)

    def _web_candidates(
        self, query: str, *, accession: str, limit: int, key: str | None
    ) -> tuple[list[dict[str, Any]], dict[str, Any], str]:
        """Candidate URLs for a query, from the keyed API when there is a key, then keyless."""
        if key:
            text, url = self._post(
                WEB_SEARCH, {"query": query, "limit": limit}, {"Authorization": f"Bearer {key}"}
            )
            payload = self._json(text, url)
            provenance = self._keep(accession, f"web_{_slug(query)}", payload, url)
            rows = [
                {
                    "url": str(row.get("url") or ""),
                    "title": row.get("title"),
                    "snippet": row.get("description") or "",
                }
                for row in payload.get("data") or []
            ]
            return rows, provenance, "firecrawl"
        try:
            results = fulltext.duckduckgo(query, limit=limit)
        except fulltext.SearchUnavailable as error:
            raise SourceError(f"web search unavailable: {error}") from error
        # The backend and the query are kept, so a match is traceable to how it was found
        # (Rue's rule for the keyless path, 2026-09-15).
        provenance = self._keep(
            accession,
            f"web_{_slug(query)}",
            {"backend": "duckduckgo", "query": query, "results": results},
            fulltext.DUCKDUCKGO_HTML,
        )
        return (
            [{"url": row["url"], "title": row.get("title"), "snippet": ""} for row in results],
            provenance,
            "duckduckgo",
        )

    def web_search(self, query: str, *, accession: str, limit: int = 5) -> list[Publication]:
        """A general web search, read. The index that sees a paywalled data statement.

        A paywalled paper names its accession only in its data-availability section, which
        Europe PMC, OpenAlex and Crossref do not hold, but a web index does. A search
        result is not that statement, though: it is a title and a snippet, and a web index
        will return a paper that merely shares a word with the query. So every candidate is
        fetched and read (`enrich.fulltext`, HTML or PDF, whatever the URL turns out to be),
        and it is a **match only when the accession is in the text that was read**, with the
        snippet recorded. A candidate that could not be read (a paywall, a bot wall, a
        scanned PDF) or that does not name the study is kept as a lead on `self.candidates`:
        visible for review, never asserted as the study's paper.

        Needs no key: the backend is DuckDuckGo's HTML endpoint unless a Firecrawl key is
        set. A ScienceDirect PII in a result is resolved to its DOI through Crossref.
        """
        key = os.environ.get(WEB_SEARCH_KEY_ENV)
        accession = accession or query
        rows, provenance, backend = self._web_candidates(
            query, accession=accession, limit=limit, key=key
        )
        found: list[Publication] = []
        leads: list[Publication] = []
        for position, row in enumerate(rows):
            link = row["url"]
            title = row.get("title")
            snippet = row.get("snippet") or ""
            doi = _first(DOI_RE, link) or _first(DOI_RE, snippet)
            pii = _first(PII_RE, link) or _first(PII_RE, snippet)
            if pii and not doi:
                resolved = self._try_value(
                    "crossref pii",
                    lambda pii=pii: self.crossref_identifier(pii, accession=accession),
                    None,
                )
                if resolved is not None:
                    doi = resolved.doi or doi
                    title = resolved.title or title
            publication = Publication(
                source="web",
                id=doi or pii or link or str(title or ""),
                doi=doi,
                title=title,
                url=link or None,
                abstract=snippet or None,
                provenance=provenance,
            )
            if not link:
                continue
            if position:
                time.sleep(WEB_PACE)  # one page at a time, and not a burst of them
            read = fulltext.fetch_text(link)
            copied_from: str | None = None
            if not read.readable and doi:
                # The publisher blocked us (a bot wall is as likely as a paywall), so read a
                # copy of the same paper elsewhere before giving up on it.
                for candidate_url in self._oa_locations(doi, accession=accession):
                    copy = fulltext.fetch_text(candidate_url)
                    if copy.readable:
                        copied_from, read = link, copy
                        break
            said = fulltext.evidence_in(read.text, accession=accession, title=title)
            publication.evidence = {**read.as_dict(), "match": said, "backend": backend}
            if copied_from:
                publication.evidence["via"] = copied_from
            if read.readable:
                publication.full_text_source = f"web:{read.kind}"
            if said["accession"]:
                publication.match = "accession"
                found.append(publication)
            else:
                # A lead, not a match: the page did not name the study in the text read.
                publication.match = "candidate"
                leads.append(publication)
        self.candidates.extend(leads)
        return found

    def _oa_locations(self, doi: str, *, accession: str) -> list[str]:
        """Where else a DOI is hosted, an open copy first (OpenAlex), the PDF before a page.

        Used twice: to point a record at a free copy, and to read a paper whose publisher
        refused us. A publisher 403 is a bot wall as often as a paywall (measured: an open
        Data in Brief article answered 403 to us), so a block is not the end of the read.
        """
        work = self._try_value(
            "openalex oa",
            lambda doi=doi: self.openalex_work(doi, accession=accession),
            None,
        )
        if not work:
            return []
        urls: list[str] = []
        best = work.get("best_oa_location") or {}
        for location in [best, *(work.get("locations") or [])]:
            if not isinstance(location, dict):
                continue
            for key in ("pdf_url", "landing_page_url"):
                url = location.get(key)
                if url and url not in urls:
                    urls.append(str(url))
        return urls

    def _prefer_open_access(self, publication: Publication, *, accession: str) -> None:
        """Point a publication at an open-access copy when one exists (OpenAlex), so a
        release links a non-paywalled source where possible. Leaves it alone otherwise."""
        if not publication.doi or publication.open_access:
            return
        locations = self._oa_locations(publication.doi, accession=accession)
        if locations:
            publication.open_access = True
            publication.url = locations[0]

    def crossref_identifier(self, value: str, *, accession: str) -> Publication | None:
        """A work by DOI, or by an Elsevier PII (`alternative-id`), as the DOI of record."""
        if value.startswith("10."):
            text, url = self._get(f"{CROSSREF}/{value}", {})
        else:
            text, url = self._get(
                CROSSREF, {"filter": f"alternative-id:{value}", "rows": 1, "mailto": MAILTO}
            )
        payload = self._json(text, url)
        if value.startswith("10."):
            item = payload.get("message") or {}
        else:
            items = (payload.get("message") or {}).get("items") or []
            item = items[0] if items else None
        if not item:
            return None
        doi = item.get("DOI")
        publication = Publication(
            source="crossref",
            id=doi or value,
            doi=doi,
            title=(item.get("title") or [None])[0],
            journal=(item.get("container-title") or [None])[0],
            year=_year((item.get("issued") or {}).get("date-parts", [[None]])[0][0]),
            affiliations=_crossref_affiliations(item),
            url=item.get("URL"),
            provenance=self._keep(accession, f"crossref_identifier_{_slug(value)}", payload, url),
        )
        return publication

    def _keep(self, accession: str, level: str, payload: Any, url: str) -> dict[str, Any]:
        """Hand a response to the raw store and build the provenance block."""
        retrieved_at = datetime.now(timezone.utc).isoformat()
        if self.raw is not None:
            record = self.raw.put(accession, level, payload, url, fetched_at=retrieved_at)
            return {
                "source": record.url,
                "retrieved_at": record.fetched_at,
                "payload_sha256": record.sha256,
                "raw": record.path,
            }
        return {"source": url, "retrieved_at": retrieved_at}

    # -- Europe PMC -------------------------------------------------------------

    def europepmc(self, query: str, *, accession: str, limit: int = 5) -> list[Publication]:
        """Europe PMC search; `query` is any Europe PMC query string.

        The same query is asked at two page sizes in one search (5 narrow, 10 wide), which cost a
        whole extra call: measured 2026-11-10, `PRJNA849367` was queried twice at 6.6 s and 2.4 s.
        Results are memoised by query string, and the wider page is used if it was asked first.
        """
        memo = getattr(self, "_epmc_queries", None)
        if memo is None:
            memo = self._epmc_queries = {}
        if query in memo:
            return memo[query]
        text, url = self._get(
            EUROPE_PMC, {"query": query, "format": "json", "resultType": "core", "pageSize": limit}
        )
        payload = self._json(text, url)
        provenance = self._keep(accession, f"europepmc_{_slug(query)}", payload, url)
        found: list[Publication] = []
        for row in payload.get("resultList", {}).get("result", []) or []:
            found.append(
                Publication(
                    source="europepmc",
                    id=str(row.get("id") or row.get("pmid") or ""),
                    doi=row.get("doi"),
                    pmcid=row.get("pmcid"),
                    title=row.get("title"),
                    journal=row.get("journalTitle"),
                    year=_year(row.get("pubYear")),
                    authors=row.get("authorString"),
                    abstract=row.get("abstractText"),
                    affiliation=row.get("affiliation"),
                    affiliations=_affiliations(row),
                    open_access=str(row.get("isOpenAccess", "")).upper() == "Y",
                    url=(
                        f"https://europepmc.org/article/MED/{row.get('id')}"
                        if row.get("id")
                        else None
                    ),
                    provenance=provenance,
                )
            )
        result = [publication for publication in found if publication.id]
        memo[query] = result
        return result

    def europepmc_full_text(self, pmcid: str, *, accession: str) -> str | None:
        """The JATS XML of an open-access article, kept raw. None when there is none."""
        url = EUROPE_PMC_FULL_TEXT.format(pmcid=pmcid)
        try:
            text, answered = self._get(url, {})
        except SourceError:
            return None
        self._keep(accession, f"fulltext_{pmcid}", text, answered)
        return text

    # -- PubMed -----------------------------------------------------------------

    def pubmed(self, term: str, *, accession: str, limit: int = 5) -> list[Publication]:
        """PubMed esearch + esummary, the fallback when Europe PMC finds nothing."""
        search_text, search_url = self._get(
            PUBMED_SEARCH, {"db": "pubmed", "term": term, "retmode": "json", "retmax": limit}
        )
        search = self._json(search_text, search_url)
        provenance = self._keep(accession, f"pubmed_{_slug(term)}", search, search_url)
        ids = (search.get("esearchresult", {}) or {}).get("idlist", []) or []
        if not ids:
            return []
        summary_text, summary_url = self._get(
            PUBMED_SUMMARY, {"db": "pubmed", "id": ",".join(ids), "retmode": "json"}
        )
        summary = self._json(summary_text, summary_url)
        provenance = self._keep(accession, f"pubmed_summary_{_slug(term)}", summary, summary_url)
        found: list[Publication] = []
        for pmid in ids:
            row = (summary.get("result", {}) or {}).get(pmid) or {}
            if not row:
                continue
            found.append(
                Publication(
                    source="pubmed",
                    id=str(pmid),
                    doi=_doi(row),
                    title=row.get("title"),
                    journal=row.get("fulljournalname") or row.get("source"),
                    year=_year(row.get("pubdate")),
                    authors=", ".join(
                        author.get("name", "") for author in (row.get("authors") or [])[:8]
                    )
                    or None,
                    url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                    provenance=provenance,
                )
            )
        return found

    # -- what the archive itself declares ---------------------------------------

    def ena_study(self, accession: str) -> tuple[list[str], str | None]:
        """The publication IDs an ENA study/project record declares, and its center.

        ENA's XML carries a `<DB>PUBMED</DB>` cross-reference, or a `<PUBLICATION>` with a
        `pubmed_id`, when the submitters attached a paper to the record; it also carries
        `center_name`, the submitting organization. This is authoritative (no title
        guessing) and cheap, so it is tried before any search.
        """
        text, answered = self._get(f"{ENA_XML}/{accession}", {})
        self._keep(accession, "ena_study", text, answered)
        return _pubmed_ids(text), _center_name(text)

    def ncbi_bioproject(self, accession: str) -> tuple[list[str], str | None]:
        """The PMIDs NCBI's BioProject record declares, and its submitting organization.

        An SRA study's paper is attached to its BioProject, and a project mirrored in ENA
        often carries the link on one side and not the other, so both archives are read.
        """
        text, answered = self._get(
            NCBI_EFETCH, {"db": "bioproject", "id": accession, "rettype": "xml"}
        )
        self._keep(accession, "ncbi_bioproject", text, answered)
        return _ncbi_pubmed_ids(text), _ncbi_organization(text)

    # -- searching more than one index -----------------------------------------

    def _openalex_rows(
        self, payload: dict[str, Any], provenance: dict[str, Any]
    ) -> list[Publication]:
        """OpenAlex results as Publications (shared by the title and full-text searches)."""
        found: list[Publication] = []
        for row in payload.get("results", []) or []:
            doi = (row.get("doi") or "").replace("https://doi.org/", "") or None
            found.append(
                Publication(
                    source="openalex",
                    id=str(row.get("id") or doi or ""),
                    doi=doi,
                    title=row.get("title") or row.get("display_name"),
                    year=_year(row.get("publication_year")),
                    journal=((row.get("primary_location") or {}).get("source") or {}).get(
                        "display_name"
                    ),
                    affiliations=_openalex_affiliations(row),
                    open_access=bool((row.get("open_access") or {}).get("is_oa")),
                    url=row.get("id"),
                    provenance=provenance,
                )
            )
        return [publication for publication in found if publication.id]

    def openalex(self, query: str, *, accession: str, limit: int = 10) -> list[Publication]:
        """OpenAlex title search; carries every author's institutions and the preprints."""
        text, url = self._get(OPENALEX, {"search": query, "per-page": limit, "mailto": MAILTO})
        payload = self._json(text, url)
        provenance = self._keep(accession, f"openalex_{_slug(query)}", payload, url)
        return self._openalex_rows(payload, provenance)

    def openalex_fulltext(
        self, query: str, *, accession: str, limit: int = 10
    ) -> list[Publication]:
        """OpenAlex full-text search: finds an accession named in a paper's body text.

        A paper states its data accession in the data-availability section, which the
        full-text index covers and the title/abstract fields do not. This is the same
        evidence a web search uses.
        """
        text, url = self._get(
            OPENALEX, {"filter": f"fulltext.search:{query}", "per-page": limit, "mailto": MAILTO}
        )
        payload = self._json(text, url)
        provenance = self._keep(accession, f"openalex_fulltext_{_slug(query)}", payload, url)
        return self._openalex_rows(payload, provenance)

    def crossref(self, query: str, *, accession: str, limit: int = 10) -> list[Publication]:
        """Crossref bibliographic search; the DOI of record, with author affiliations."""
        text, url = self._get(
            CROSSREF, {"query.bibliographic": query, "rows": limit, "mailto": MAILTO}
        )
        payload = self._json(text, url)
        provenance = self._keep(accession, f"crossref_{_slug(query)}", payload, url)
        found: list[Publication] = []
        for item in (payload.get("message", {}) or {}).get("items", []) or []:
            doi = item.get("DOI")
            issued = ((item.get("issued") or {}).get("date-parts") or [[None]])[0]
            found.append(
                Publication(
                    source="crossref",
                    id=doi or "",
                    doi=doi,
                    title=(item.get("title") or [None])[0],
                    journal=(item.get("container-title") or [None])[0],
                    year=_year(issued[0] if issued else None),
                    authors=_crossref_authors(item),
                    affiliations=_crossref_affiliations(item),
                    url=f"https://doi.org/{doi}" if doi else None,
                    provenance=provenance,
                )
            )
        return [publication for publication in found if publication.id]

    # -- a paper's PDF, when no open-access XML exists --------------------------

    def openalex_work(self, doi: str, *, accession: str) -> dict[str, Any]:
        """One OpenAlex work, reached by its DOI, with every location it is hosted at."""
        text, url = self._get(f"{OPENALEX}/https://doi.org/{doi}", {})
        payload = self._json(text, url)
        self._keep(accession, f"openalex_doi_{_slug(doi)}", payload, url)
        return payload

    def unpaywall(self, doi: str, *, accession: str) -> dict[str, Any]:
        """Unpaywall's record for a DOI; its whole purpose is the best free copy."""
        text, url = self._get(UNPAYWALL.format(doi=doi), {"email": MAILTO})
        payload = self._json(text, url)
        self._keep(accession, f"unpaywall_{_slug(doi)}", payload, url)
        return payload

    def oa_pdf_url(self, doi: str, *, accession: str) -> str | None:
        """An open-access PDF URL for a DOI: OpenAlex first, then Unpaywall, then None."""
        work = self._try_value(
            "openalex oa", lambda: self.openalex_work(doi, accession=accession), None
        )
        url = _openalex_pdf_url(work) if work else None
        if url:
            return url
        row = self._try_value("unpaywall", lambda: self.unpaywall(doi, accession=accession), None)
        return _unpaywall_pdf_url(row) if row else None

    def _json(self, text: str, url: str) -> dict[str, Any]:
        import json

        try:
            return json.loads(text)
        except ValueError as error:
            raise SourceError(f"{url} did not answer with JSON") from error

    # -- the study in front of us ----------------------------------------------

    def _try(self, what: str, call: Any) -> list[Publication]:
        """One source call; an unreachable source is reported, never fatal on its own."""
        try:
            return call()
        except SourceError as error:
            self.failures.append(f"{what}: {error}")
            return []

    def _try_value(self, what: str, call: Any, default: Any = None) -> Any:
        """A source call that returns a value (not a list); an error yields `default`."""
        try:
            return call()
        except SourceError as error:
            self.failures.append(f"{what}: {error}")
            return default

    def find(
        self,
        *,
        title: str | None = None,
        accession: str | None = None,
        organization: str | None = None,
        limit: int = 5,
        accessions: list[str] | None = None,
        review: Review | None = None,
        full_text: bool = True,
        supplements: bool = True,
        candidates: bool = True,
    ) -> list[Publication]:
        """The papers for a study, most reliable first.

        Order of confidence:

        1. what the ENA record declares (`<DB>PUBMED</DB>`), authoritative and cheap;
        2. an exact title match (Europe PMC, PubMed as the fallback);
        3. a scored loose-title match, kept only when the submitting organization
           appears in the paper's author affiliations.

        When nothing exact or declared is found, a wider pass also searches the accessions
        themselves, because a paper usually names its data in the data-availability statement
        even when its title says something else. That statement is in the full text, so the
        accession is searched there (Europe PMC `FULL_TEXT`/`ACCESSION_ID`, OpenAlex
        `fulltext.search`, PubMed) and a verbatim hit is returned as a match; the looser
        title/term searches are leads the organization has to confirm. `accessions` adds more
        to try; the study accession is always tried.

        A person may also accept a lead or reject a false one `review` (`Review`): a
        rejected paper leaves the results and the leads, an accepted one is promoted to
        `confirmed`, and an accepted identifier the search never found is fetched by that
        identifier. The decisions never edit a field a release carries.

        The submitter's organization (`center_name`, or `organization`) is the confirming
        key: a paper whose affiliations never mention the submitters is a plausible hit,
        not a match, so it is recorded on `self.candidates` and kept out of the returned
        papers. When every source fails the search raises; when the sources answer but
        hold no paper, it returns an empty list (no paper found is a result, not an error).
        """
        key = accession or (title or "unknown")
        self.failures = []
        self.candidates = []
        found: list[Publication] = []

        # 1. what the archives themselves declare (authoritative, no title guessing); ENA
        #    and NCBI BioProject are read together, since their coverage differs.
        declared_pmids: list[str] = []
        center: str | None = None
        if accession:
            for what, lookup in (
                ("ena study", lambda: self.ena_study(accession)),
                ("ncbi bioproject", lambda: self.ncbi_bioproject(accession)),
            ):
                pmids, org = self._try_value(what, lookup, ([], None))
                for pmid in pmids:
                    if pmid not in declared_pmids:
                        declared_pmids.append(pmid)
                center = center or org
            for pmid in declared_pmids[:limit]:
                for publication in self._try(
                    "europepmc declared",
                    lambda pmid=pmid: self.europepmc(
                        f"EXT_ID:{pmid} AND SRC:MED", accession=key, limit=1
                    ),
                ):
                    publication.match = "declared"
                    found.append(publication)

        organization = organization or center
        searched = failed = 0

        def search(what: str, call: Any) -> list[Publication]:
            """A primary source call, counted so an all-failed search can be told apart."""
            nonlocal searched, failed
            searched += 1
            try:
                return call()
            except SourceError as error:
                self.failures.append(f"{what}: {error}")
                failed += 1
                return []

        if accession:
            found.extend(
                search(
                    "europepmc accession",
                    lambda: self.europepmc(accession, accession=key, limit=limit),
                )
            )

        exact: list[Publication] = []
        if title:
            clean = _clean_title(title)
            exact = search(
                "europepmc title",
                lambda: self.europepmc(f'TITLE:"{clean}"', accession=key, limit=limit),
            )
            if not exact and not found:
                # PubMed only when Europe PMC has answered with nothing at all, so one
                # healthy source is never backed by a second needless call.
                exact = search(
                    "pubmed title",
                    lambda: self.pubmed(f'"{clean}"[Title]', accession=key, limit=limit),
                )
            for publication in exact:
                publication.match = "verified"
                publication.match_score = _title_similarity(clean, publication.title or "")[0]
            found.extend(exact)

        if candidates and not exact and not declared_pmids:
            # Nothing exact and nothing declared: cast wider. A title term is scored against
            # the study title; an accession term is a lead on its own, since a paper that
            # names the accession is about that data even when its title reads differently.
            # Europe PMC also returns preprints (bioRxiv, medRxiv); OpenAlex and Crossref add
            # the author institutions the organization check needs.
            terms: list[tuple[str, str]] = []
            if title:
                terms.append((_clean_title(title), "title"))
            for term in dict.fromkeys(accessions or ([accession] if accession else [])):
                if term:
                    terms.append((term, "accession"))
            wide = max(limit * 2, 10)

            def _epmc(query: str) -> list[Publication]:
                return self.europepmc(query, accession=key, limit=wide)

            def _openalex(query: str) -> list[Publication]:
                return self.openalex(query, accession=key, limit=wide)

            def _openalex_ft(query: str) -> list[Publication]:
                return self.openalex_fulltext(query, accession=key, limit=wide)

            def _crossref(query: str) -> list[Publication]:
                return self.crossref(query, accession=key, limit=wide)

            for term, kind in terms:
                if kind == "accession":
                    # A paper states its accession in the data-availability statement, which
                    # lives in the full text, not the title: search it there, the way a web
                    # search does. A verbatim accession hit is strong evidence, so it is
                    # returned as a match; the looser term searches stay leads that the
                    # organization has to confirm.
                    quoted = f'"{term}"'
                    strong = (
                        ("europepmc fulltext", lambda q=f"FULL_TEXT:{quoted}": _epmc(q)),
                        ("openalex fulltext", lambda t=term: _openalex_ft(t)),
                    )
                    for what, call in strong:
                        for publication in search(f"{what} {kind}", call):
                            # A verbatim accession in the full text is only evidence when
                            # the paper declares the data as its own. A paper that reused
                            # the dataset names it too (the spent-fuel paper and
                            # PRJNA188932), so a reused or bare mention stays a lead the
                            # organization check has to confirm.
                            # Demote a clear reuse ("retrieved from SRA") to a lead. The
                            # full text is not in hand at this point, so the check runs on
                            # what we have; the role is kept for the review pass.
                            role = accession_role(publication.abstract or "", term)
                            publication.accession_role = role
                            if role == "reused":
                                publication.match = "candidate"
                                self.candidates.append(publication)
                            else:
                                publication.match = "accession"
                                found.append(publication)
                for what, call in (
                    ("europepmc", lambda t=term: _epmc(t)),
                    ("openalex", lambda t=term: _openalex(t)),
                    ("crossref", lambda t=term: _crossref(t)),
                ):
                    for publication in search(f"{what} {kind}", call):
                        score, shared = _title_similarity(
                            _clean_title(title or ""), publication.title or ""
                        )
                        publication.match_score = score
                        if kind == "accession" or (
                            score >= TITLE_CANDIDATE_THRESHOLD
                            and shared >= TITLE_CANDIDATE_MIN_SHARED
                        ):
                            if score >= 0.999 and _evidence_names_the_accession(publication):
                                # An exact title plus the accession in the record's own evidence
                                # is stronger than an affiliation we may simply have failed to
                                # extract. The organization stays the tie-breaker for a loose
                                # title, not a veto on an exact one (2026-09-19).
                                publication.match = "verified"
                                found.append(publication)
                            else:
                                publication.match = "candidate"
                                self.candidates.append(publication)

        # Last resort, and the one that matches a plain web search: a paywalled paper names
        # its accession only in its data-availability statement, which the open indexes do
        # not hold but a web index does. Keyless by default; every candidate is read, and
        # only a page that names the accession is returned (the rest are kept as leads).
        if accession and not found and not declared_pmids:
            # Not counted as a primary source: a missing search key must not make an
            # otherwise-all-failed search look like it had an answer (it is a no-op).
            for publication in self._try(
                "web search",
                lambda: self.web_search(accession, accession=key, limit=max(limit, 5)),
            ):
                publication.match = "accession"
                # Prefer a non-paywalled source: a web hit is often the publisher's
                # paywalled page, so point the record at the open copy when one exists.
                self._prefer_open_access(publication, accession=key)
                found.append(publication)

        if not found and searched and failed == searched:
            raise SourceError("every source failed: " + "; ".join(self.failures))

        # The organization confirms a scored candidate; confirmed ones become matches and
        # the rest stay on `self.candidates` as leads, never mixed into the returned papers.
        leads: list[Publication] = []
        for publication in self.candidates:
            affiliations = publication.affiliations or (
                [publication.affiliation] if publication.affiliation else []
            )
            publication.organization_match = _organization_match(organization, affiliations)
            if publication.organization_match:
                publication.match = "verified"
                found.append(publication)
            else:
                leads.append(publication)
        self.candidates = _dedupe(leads)

        if review is not None and not review.is_empty():
            found = self._apply_review(found, review, key)

        found = _dedupe(found)
        if full_text:
            self.read_full_text(found, accession=key)
        if supplements:
            self.read_supplements(found, accession=key)
        return found[:limit]

    def _apply_review(
        self, found: list[Publication], review: Review, key: str
    ) -> list[Publication]:
        """A person's decisions, applied last: reject removes, accept promotes or fetches."""
        rejected = review.rejected()
        found = [publication for publication in found if not _named(publication, rejected)]
        self.candidates = [
            publication for publication in self.candidates if not _named(publication, rejected)
        ]
        accepted = {item.strip().lower() for item in review.accept if item.strip()}
        leads: list[Publication] = []
        for publication in self.candidates:
            if _named(publication, accepted):
                publication.match = "confirmed"
                found.append(publication)
            else:
                leads.append(publication)
        self.candidates = leads
        for publication in found:
            if _named(publication, accepted):
                publication.match = "confirmed"
        for identifier in review.accept:
            if any(_named(publication, {identifier.strip().lower()}) for publication in found):
                continue
            for publication in self._try(
                "europepmc accepted",
                lambda identifier=identifier: self.europepmc(
                    identifier_query(identifier), accession=key, limit=1
                ),
            ):
                publication.match = "confirmed"
                found.append(publication)
                break
        return found

    def _get_bytes(
        self,
        url: str,
        *,
        accession: str,
        level: str,
        timeout: float | None = None,
        retries: int = 0,
    ) -> bytes | None:
        """A binary GET (a supplement archive), kept raw and reused on a second run.

        `timeout` overrides the client's own, and `retries` re-tries a transport failure: a
        large Europe PMC supplement bundle can run well past the client's 30 s, and a bundle
        that timed out left the paper's sample table unread (2026-10-06).
        """
        from pathlib import Path

        if self.raw is not None:
            path: Path | None = None
            try:
                record = self.raw.get(accession, level)
                if record is not None and record.path:
                    path = Path(record.path)
            except Exception:  # noqa: BLE001 - a cache entry we cannot parse is not fatal
                # Fall back to the file the index points at. A cached payload we cannot read
                # must not stop the enrichment; the bytes are still on disk.
                path = None
            if path is not None and path.exists():
                return path.read_bytes()
        for _ in range(retries + 1):
            try:
                response = (
                    self.client.get(url, timeout=timeout)
                    if timeout is not None
                    else self.client.get(url)
                )
                response.raise_for_status()
                break
            except httpx.HTTPError:  # pragma: no cover - depends on the network
                continue
        else:
            return None
        data = response.content
        if self.raw is not None:
            self.raw.put(accession, level, data, str(response.request.url))
        return data

    def read_supplements(self, publications: list[Publication], *, accession: str) -> None:
        """Read each open-access paper's supplementary files into `Publication.supplement`.

        This is where a paper keeps the sample table it never put in ENA. A supplement that
        cannot be fetched leaves `supplement = None`, and one that holds only a PDF says so
        in its `unread` list rather than appearing covered.
        """
        for publication in publications:
            # A PMC id is enough: the flag understates, and a supplement we can fetch is worth
            # more than a supplement we assumed we could not (2026-09-19).
            if not publication.pmcid:
                continue
            data = self._get_bytes(
                EUROPE_PMC_SUPPLEMENT.format(pmcid=publication.pmcid),
                accession=accession,
                level=f"supplement_{publication.pmcid}",
                timeout=SUPPLEMENT_TIMEOUT,
                retries=1,
            )
            if not data:
                continue
            self._keep_text(publication, data, accession=accession, kind="zip",
                            source=f"europepmc-supplement:{publication.pmcid}")
            if not getattr(self, "parse_inline", True):
                continue
            try:
                publication.supplement = read_supplement(data, label=publication.pmcid)
                self._reconcile_supplement_links(publication)
            except Exception as error:  # noqa: BLE001 - one unreadable supplement is not the study
                # The docstring promises a supplement we cannot read leaves `supplement = None`.
                # It said that before this guard existed, and a zip we could not parse took the
                # whole step down instead.
                publication.supplement_error = f"{type(error).__name__}: {error}"

    @staticmethod
    def _reconcile_supplement_links(publication: Any) -> None:
        """A file the bundle delivered is covered, not "named but no URL to fetch".

        The full text is read before the supplement bundle, so when the article's links were
        resolved the bundle was not in hand and every link looked unfetched. The check runs
        again here, once it is, comparing names with punctuation and case removed because one
        source writes `Data_Sheet_1.DOCX` and the other may write it differently (2026-09-19).
        """
        article = getattr(publication, "article", None)
        supplement = getattr(publication, "supplement", None)
        if article is None or supplement is None:
            return
        links = list(getattr(article, "supplement_links", []) or [])
        if not links:
            return
        have = {_plain_name(getattr(file, "name", "")) for file in (supplement.files or [])}
        covered = sum(1 for link in links if _plain_name(str(link).rsplit("/", 1)[-1]) in have)
        if not covered:
            return
        article.unread = [
            note
            for note in (getattr(article, "unread", []) or [])
            if "named but no URL to fetch" not in note
            and not note.startswith("supplementary files")
        ]
        article.unread.append(
            f"supplementary files: {covered} of {len(links)} delivered with the bundle"
        )

    def read_article_supplements(
        self, facts: Any, publication: Publication, *, accession: str,
        base: str | None = None,
    ) -> None:
        """Fetch the supplementary files an article points at and read them.

        The JATS names them and this reader used to record only their number, "supplementary
        files (N): not fetched", so the per-sample table a paper keeps there was never seen. Each
        file is fetched and read with `read_single_file`, and what could not be read is recorded.
        """
        links = list(getattr(facts, "supplement_links", []) or [])
        if not links:
            return
        have: set[str] = set()
        supplement = getattr(publication, "supplement", None)
        if supplement is not None:
            have = {file.name.rsplit("/", 1)[-1] for file in (supplement.files or [])}
        fetched = 0
        covered = 0
        for url in links:
            short = url.rsplit("/", 1)[-1] or url
            if short in have:
                # The Europe PMC bundle already delivered this file, so calling it "not fetched"
                # was wrong: the tables from it are in the supplement (2026-09-19).
                covered += 1
                continue
            # JATS hrefs are frequently relative ("MOESM1_ESM.xlsx", "/articles/PMC1/bin/x").
            # Refusing those was losing the sample table a paper keeps in its supplement, so a
            # relative link is resolved against the article's own URL (2026-11-10).
            attempts: list[str] = []
            if not url.lower().startswith("http"):
                if not base:
                    facts.unread.append(f"{short}: relative link with no base URL")
                    continue
                # Two layouts are common: the file beside the article, and the file under bin/.
                attempts = [urljoin(base, url), urljoin(base, f"bin/{short}")]
            else:
                attempts = [url]
            data = None
            for candidate_url in attempts:
                data = self._get_bytes(
                    candidate_url, accession=accession, level=f"supplement_file_{_slug(short)}"
                )
                if data:
                    break
            if not data:
                facts.unread.append(f"{short}: not fetched")
                continue
            try:
                part = read_single_file(data, name=short)
            except Exception as error:  # noqa: BLE001 - one unreadable file is not the study
                facts.unread.append(f"{short}: {type(error).__name__}")
                continue
            fetched += 1
            if publication.supplement is None:
                publication.supplement = part
            else:
                publication.supplement.tables.extend(part.tables)
                publication.supplement.files.extend(part.files)
                publication.supplement.unread.extend(part.unread)
        facts.unread = [
            note for note in facts.unread if not note.startswith("supplementary files (")
        ]
        facts.unread.append(
            f"supplementary files: {covered} already read, {fetched} fetched, of {len(links)}"
        )

    def _keep_text(self, publication: Publication, payload: bytes | str, *, accession: str,
                   kind: str, source: str, url: str | None = None) -> None:
        """Write the payload to the text root when one is configured."""
        if not getattr(self, "text_root", None):
            return
        from .fulltext_store import store_full_text

        store_full_text(self.text_root, accession=accession, payload=payload, kind=kind,
                        source=source, url=url, doi=publication.doi,
                        pmid=publication.id, pmcid=publication.pmcid)

    def _read_open_access(
        self, publication: Publication, *, accession: str, tried: set[str]
    ) -> bool:
        """Try the open-access ladder for one paper. True when a full text was read.

        JATS candidates are read through the same Europe PMC path as a declared PMCID, so the
        parsing and the raw-store provenance stay in one place. PDF candidates are fetched and
        checked for a real PDF before extraction, because an open-access link often answers with
        a landing page or a consent wall.
        """
        if not getattr(self, "email", None):
            return False
        from .access import open_access_for

        deadline = time.monotonic() + PAPER_BUDGET
        jats_used = pdf_used = 0
        for candidate in open_access_for(publication, email=self.email):
            if time.monotonic() > deadline:
                self.failures.append(f"paper budget {PAPER_BUDGET:.0f}s exhausted")
                return False
            if candidate.url in tried:
                continue
            tried.add(candidate.url)
            if candidate.kind == "landing":
                # A landing page is not a text; fetching it spends the budget for nothing.
                continue
            if candidate.kind == "jats":
                if jats_used >= MAX_JATS_CANDIDATES:
                    continue
                jats_used += 1
                pmcid = candidate.evidence.get("pmcid") or ""
                if not pmcid:
                    parts = [p for p in candidate.url.split("/") if p]
                    if "fullTextXML" in parts:
                        pmcid = parts[parts.index("fullTextXML") - 1]
                if not pmcid:
                    continue
                xml = self.europepmc_full_text(pmcid, accession=accession)
                if not xml:
                    self.failures.append(f"oa jats {candidate.source} {pmcid}: no text")
                    continue
                self._keep_text(publication, xml, accession=accession, kind="jats",
                                source=candidate.source, url=candidate.url)
                if not getattr(self, "parse_inline", True):
                    publication.pmcid = publication.pmcid or pmcid
                    publication.full_text_source = f"jats:stored:{candidate.source}"
                    return True
                facts = article_facts(xml)
                publication.methods = facts.methods or None
                publication.article = facts
                publication.pmcid = publication.pmcid or pmcid
                publication.full_text_source = f"jats:{candidate.source}"
                self.read_article_supplements(facts, publication, accession=accession,
                                              base=f"https://europepmc.org/articles/{pmcid}/")
                return True
            if candidate.kind == "pdf":
                if pdf_used >= MAX_PDF_CANDIDATES:
                    continue
                pdf_used += 1
                if not reader_available():
                    publication.full_text_error = (
                        "no PDF reader installed (pip install 'ampliconflow[pdf]' or pdftotext)")
                    self.failures.append("pdf reader missing")
                    continue
                data = self._get_bytes(candidate.url, accession=accession,
                                       level=f"pdf_{_slug(candidate.source)}",
                                       timeout=PDF_TIMEOUT)
                if not data:
                    self.failures.append(f"oa pdf {candidate.source}: no bytes")
                    continue
                if bytes(data).lstrip()[:4] != b"%PDF":
                    publication.full_text_error = (
                        f"{candidate.url} answered {len(data)} bytes that are not a PDF")
                    continue
                self._keep_text(publication, data, accession=accession, kind="pdf",
                                source=candidate.source, url=candidate.url)
                if not getattr(self, "parse_inline", True):
                    publication.full_text_source = f"pdf:stored:{candidate.source}"
                    return True
                text, how = extract_text(data)
                if not text:
                    publication.full_text_error = (
                        f"{candidate.url} gave a PDF with no extractable text")
                    continue
                publication.methods = methods_from_text(text) or None
                publication.full_text_source = f"pdf:{how}:{candidate.source}"
                return True
        return False

    def read_full_text(self, publications: list[Publication], *, accession: str) -> None:
        """Read each open-access paper: methods into `methods`, the rest into `article`.

        The abstract rarely names a kit or a primer; the methods do, and the tables and
        supplement pointers carry the sample metadata a paper never put in ENA. A paper we
        cannot read (no PMC id, or not open access) keeps `methods = None` and
        `article = None`, and the caller falls back to the abstract rather than pretending.
        """
        for publication in publications:
            # A PMC id is the archive's own statement that the text exists, and Europe PMC's
            # `open_access` flag understates it: measured 2026-09-19, five studies carry a PMC id
            # the flag calls closed, so the attempt is made whenever a PMC id exists.
            xml = (
                self.europepmc_full_text(publication.pmcid, accession=accession)
                if publication.pmcid
                else None
            )
            if xml:
                self._keep_text(publication, xml, accession=accession, kind="jats",
                                source="europepmc", url=None)
                if not getattr(self, "parse_inline", True):
                    publication.full_text_source = "jats:stored"
                    continue
                facts = article_facts(xml)
                publication.methods = facts.methods or None
                publication.article = facts
                publication.full_text_source = "jats"
                self.read_article_supplements(
                    facts, publication, accession=accession,
                    base=f"https://europepmc.org/articles/{publication.pmcid}/")
                continue
            # No XML from the PMC id: ask the open-access ladder, which also covers papers with
            # no PMC id at all. JATS first because the tables arrive structured, then PDFs in the
            # order the indexes rank them. A candidate that fails is recorded and the next is
            # tried; the ladder never touches a publisher page.
            if self._read_open_access(publication, accession=accession, tried=set()):
                continue
            # Last resort: the publisher's own PDF for the DOI. `full_text_source` records which
            # reader answered, so a release never passes one off as the other.
            if publication.doi:
                url = self.oa_pdf_url(publication.doi, accession=accession)
                if url:
                    data = self._get_bytes(
                        url, accession=accession, level=f"pdf_{_slug(publication.doi)}"
                    )
                    if data and bytes(data).lstrip()[:4] != b"%PDF":
                        # A publisher that answers with a landing page, a consent wall or a block
                        # page returns bytes that are not a PDF. Naming that beats a silent empty
                        # read (2026-09-19: two of three sampled open-access links were not PDFs).
                        publication.full_text_error = (
                            f"{url} answered {len(data)} bytes that are not a PDF"
                        )
                    elif data:
                        text, how = extract_text(data)
                        if text:
                            publication.methods = methods_from_text(text) or None
                            publication.full_text_source = f"pdf:{how}"
                        else:
                            publication.full_text_error = (
                                f"{url} gave a PDF with no extractable text"
                            )


def _slug(text: str) -> str:
    keep = [character if character.isalnum() else "-" for character in text.lower()]
    return "".join(keep).strip("-")[:60] or "query"


def _year(value: Any) -> int | None:
    text = str(value or "")
    for token in text.replace("/", " ").split():
        if token[:4].isdigit():
            return int(token[:4])
    return None


def _doi(row: dict[str, Any]) -> str | None:
    for article in row.get("articleids") or []:
        if article.get("idtype") == "doi":
            return article.get("value")
    return None


_MATCH_RANK = {"confirmed": 4, "declared": 3, "verified": 2, "candidate": 1}


def _named(publication: Publication, identifiers: set[str]) -> bool:
    """Whether a paper carries one of these identifiers (DOI, PMID, PMC id, work id)."""
    if not identifiers:
        return False
    known = {
        (publication.doi or "").lower(),
        (publication.id or "").lower(),
        (publication.pmcid or "").lower(),
        (publication.id or "").rsplit("/", 1)[-1].lower(),
    }
    return bool(known & identifiers)


def _dedupe(found: list[Publication]) -> list[Publication]:
    """One entry per paper: by DOI, else by PMID, keeping the most confident match."""
    best: dict[str, Publication] = {}
    order: list[str] = []
    for publication in found:
        key = (publication.doi or publication.id or "").lower()
        if not key:
            continue
        current = best.get(key)
        if current is None:
            best[key] = publication
            order.append(key)
        elif _MATCH_RANK.get(publication.match, 0) > _MATCH_RANK.get(current.match, 0):
            best[key] = publication
    return [best[key] for key in order]


# -- reading the archive's and a paper's own words --------------------------------


def _pubmed_ids(xml_text: str) -> list[str]:
    """The PMIDs an ENA study/project XML declares, in order, deduplicated."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return []
    ids: list[str] = []
    for xref in root.iter("XREF_LINK"):
        if (xref.findtext("DB") or "").strip().upper() == "PUBMED":
            value = (xref.findtext("ID") or "").strip()
            if value and value not in ids:
                ids.append(value)
    for node in root.iter("PUBLICATION"):
        value = (node.get("pubmed_id") or "").strip()
        if value and value not in ids:
            ids.append(value)
    return ids


def _center_name(xml_text: str) -> str | None:
    """The submitting organization on an ENA study/project XML record, when present."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return None
    for tag in ("STUDY", "PROJECT"):
        node = root.find(f".//{tag}")
        if node is not None and node.get("center_name"):
            return node.get("center_name")
    return None


def _openalex_pdf_url(work: dict[str, Any]) -> str | None:
    """A PDF URL from an OpenAlex work: the best open location, then any, then the OA page."""
    best = work.get("best_oa_location") or {}
    if best.get("pdf_url"):
        return best["pdf_url"]
    for location in work.get("locations") or []:
        if location.get("pdf_url"):
            return location["pdf_url"]
    return (work.get("open_access") or {}).get("oa_url")


def _unpaywall_pdf_url(row: dict[str, Any]) -> str | None:
    """A PDF URL from an Unpaywall record, the best open location first."""
    best = row.get("best_oa_location") or {}
    return best.get("url_for_pdf") or best.get("url")


def _ncbi_pubmed_ids(xml_text: str) -> list[str]:
    """The PMIDs an NCBI BioProject XML declares, in order, deduplicated."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return []
    ids: list[str] = []
    for publication in root.iter("Publication"):
        if (publication.findtext("DbType") or "").strip().lower() in ("epubmed", "pubmed"):
            value = (publication.get("id") or "").strip()
            if value and value not in ids:
                ids.append(value)
    return ids


def _ncbi_organization(xml_text: str) -> str | None:
    """The submitting organization on an NCBI BioProject XML record, when present."""
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return None
    node = root.find(".//Organization/Name")
    return node.text.strip() if node is not None and node.text else None


def _openalex_affiliations(row: dict[str, Any]) -> list[str]:
    """Every institution named across an OpenAlex work's authorships, deduplicated."""
    names: list[str] = []
    for authorship in row.get("authorships") or []:
        for institution in authorship.get("institutions") or []:
            name = institution.get("display_name")
            if name and name not in names:
                names.append(name)
    return names


def _crossref_authors(item: dict[str, Any]) -> str | None:
    """The first few author names on a Crossref item, given then family."""
    names = [
        " ".join(part for part in (author.get("given"), author.get("family")) if part)
        for author in item.get("author") or []
    ]
    names = [name for name in names if name]
    return ", ".join(names[:8]) or None


def _crossref_affiliations(item: dict[str, Any]) -> list[str]:
    """Every author affiliation a Crossref item carries, deduplicated."""
    names: list[str] = []
    for author in item.get("author") or []:
        for affiliation in author.get("affiliation") or []:
            name = affiliation.get("name")
            if name and name not in names:
                names.append(name)
    return names


def _affiliations(row: dict[str, Any]) -> list[str]:
    """Every author affiliation a Europe PMC core record carries, first author first."""
    found: list[str] = []
    top = row.get("affiliation")
    if top:
        found.append(top)
    for author in (row.get("authorList") or {}).get("author") or []:
        affiliation = author.get("affiliation") if isinstance(author, dict) else None
        if affiliation and affiliation not in found:
            found.append(affiliation)
    return found


_WORD = re.compile(r"[a-z0-9]+")
_STOPWORDS = frozenset(
    {
        "the",
        "and",
        "for",
        "with",
        "from",
        "into",
        "over",
        "under",
        "between",
        "study",
        "studies",
        "sample",
        "samples",
        "dataset",
        "datasets",
        "data",
        "using",
        "based",
        "analysis",
        "characterization",
        "characterisation",
    }
)


def _tokens(text: str) -> set[str]:
    """The significant lowercase words of a title or an affiliation."""
    return {
        word
        for word in _WORD.findall((text or "").lower())
        if len(word) >= 3 and word not in _STOPWORDS
    }


def _title_similarity(left: str, right: str) -> tuple[float, int]:
    """A title match score in [0, 1] and the number of shared words."""
    a, b = _tokens(left), _tokens(right)
    if not a or not b:
        return 0.0, 0
    shared = a & b
    jaccard = len(shared) / len(a | b)
    ratio = SequenceMatcher(None, " ".join(sorted(a)), " ".join(sorted(b))).ratio()
    return round(max(jaccard, 0.9 * ratio), 3), len(shared)


def _normalize(text: str) -> str:
    return " ".join(_WORD.findall((text or "").lower()))


def _organization_match(organization: str | None, affiliations: list[str]) -> bool | None:
    """Whether the submitters' organization appears in a candidate's affiliations.

    `None` when there is no organization to check with (unknown, not a mismatch).
    A full-name substring or two shared words counts as the same organization.
    """
    if not organization:
        return None
    target = _normalize(organization)
    wanted = _tokens(organization)
    for affiliation in affiliations or []:
        if not affiliation:
            continue
        if target and target in _normalize(affiliation):
            return True
        if len(wanted & _tokens(affiliation)) >= 2:
            return True
    return False


# Where an accession appears decides what it means. A paper that DEPOSITED the data names it
# in its data-availability statement; a paper that REUSED it names it in the methods or a
# comparison table ("retrieved from SRA ... for representation of the following
# environmental communities", the spent-nuclear-fuel paper and PRJNA188932). Only the first
# is evidence that the paper is this study's paper, which is why an accession hit alone was
# not enough (issue 3, 2026-09-16).
_DECLARED_CUES = re.compile(
    r"data availability|data accessibility|availability of data|accession numbers?|"
    r"deposited|have been deposited|submitted to|available (?:in|at|under|from) the "
    r"(?:ena|sra|ncbi|genbank)|bio ?project",
    re.IGNORECASE,
)
_REUSED_CUES = re.compile(
    r"retrieved from|obtained from|downloaded from|previously published|publicly available|"
    r"public data|reanalys|re-analys|comparison|we included|were retrieved",
    re.IGNORECASE,
)


def accession_role(text: str | None, accession: str) -> str:
    """How a paper names an accession: `declared`, `reused`, `mentioned`, or `absent`.

    The window around each occurrence is what counts, not the whole paper: "were retrieved
    from SRA" 40 characters away is the giveaway that the study is someone else's.
    """
    if not text or not accession:
        return "absent"
    haystack = text.lower()
    needle = accession.lower()
    roles: list[str] = []
    for match in re.finditer(re.escape(needle), haystack):
        window = haystack[max(0, match.start() - 400) : match.end() + 400]
        if _REUSED_CUES.search(window):
            roles.append("reused")
        elif _DECLARED_CUES.search(window):
            roles.append("declared")
        else:
            roles.append("mentioned")
    for role in ("declared", "reused", "mentioned"):
        if role in roles:
            return role
    return "absent"
