"""Find the papers a study's data was published in (Europe PMC, then PubMed).

An accession is not a publication key: asking Europe PMC or PubMed for `PRJEB69514` finds
nothing, while the study *title* finds the paper. So the path is title -> Europe PMC search
-> DOI/PMCID -> abstract, and for an open-access article the full text as well. Accession
lookups are still tried first, because they are cheap and sometimes hit.

Every response is kept raw before it is parsed and cached on disk (Rue's raw-first rule,
2026-09-10), so a second run is offline and the original is recoverable. A publication
carries its provenance: the URL that answered, when, and the hash of the payload.

Origin: the legacy tree's `protocol_citation_db.py` and `batch_publication_enrich.py`
(see PROVENANCE.md). This is the finding-and-keeping half, ported to the package's rules;
the protocol extraction that consumes it is a later increment.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from difflib import SequenceMatcher
from typing import Any
from urllib.parse import urlencode

import httpx
from pydantic import BaseModel, Field
from tenacity import retry, stop_after_attempt, wait_exponential

from ..cache import MetadataCache, cache_key
from ..errors import SourceError
from ..sources.raw import RawStore
from .protocols import ArticleFacts, article_facts
from .supplements import SupplementFacts, read_supplement

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPE_PMC_FULL_TEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
EUROPE_PMC_SUPPLEMENT = (
    "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
)
PUBMED_SEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
PUBMED_SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
USER_AGENT = "ampliconflow/0.0.1 (+https://github.com/)"
ENA_XML = "https://www.ebi.ac.uk/ena/browser/api/xml"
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
    methods: str | None = None  # the methods text, when the open-access full text was read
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
    ):
        self.client = client or httpx.Client(
            headers={"User-Agent": user_agent}, timeout=timeout, follow_redirects=True
        )
        self.cache = cache
        self.raw = raw
        self.failures: list[str] = []

    # -- fetching ---------------------------------------------------------------

    # A 5xx from a public API is normal; a lookup should survive it. Retry, then let the
    # caller move on to the other source rather than failing the whole search.
    @retry(stop=stop_after_attempt(4), wait=wait_exponential(multiplier=1, max=10), reraise=True)
    def _get(self, url: str, params: dict[str, Any]) -> tuple[str, str]:
        """One GET as text, through the cache. Returns (text, canonical url)."""
        key = cache_key(url, params)
        canonical = f"{url}?{urlencode(sorted(params.items()))}"
        if self.cache is not None:
            cached = self.cache.get(key)
            if cached is not None:
                return cached, canonical
        try:
            response = self.client.get(url, params=params)
            response.raise_for_status()
        except httpx.HTTPError as error:  # pragma: no cover - depends on the network
            raise SourceError(f"{url} failed: {error}") from error
        if self.cache is not None:
            self.cache.put(key, response.text, url=str(response.request.url))
        return response.text, str(response.request.url)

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
        """Europe PMC search; `query` is any Europe PMC query string."""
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
        return [publication for publication in found if publication.id]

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

        # 1. the archive's own declaration (authoritative, no title guessing)
        declared_pmids: list[str] = []
        center: str | None = None
        if accession:
            declared_pmids, center = self._try_value(
                "ena study", lambda: self.ena_study(accession), ([], None)
            )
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
                # No exact hit and no declaration: cast wider, then score every title.
                for publication in search(
                    "europepmc loose",
                    lambda: self.europepmc(clean, accession=key, limit=max(limit * 2, 10)),
                ):
                    score, shared = _title_similarity(clean, publication.title or "")
                    publication.match_score = score
                    if score >= TITLE_CANDIDATE_THRESHOLD and shared >= TITLE_CANDIDATE_MIN_SHARED:
                        publication.match = "candidate"
                        self.candidates.append(publication)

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
        self.candidates = leads

        found = _dedupe(found)
        if full_text:
            self.read_full_text(found, accession=key)
        if supplements:
            self.read_supplements(found, accession=key)
        return found[:limit]

    def _get_bytes(self, url: str, *, accession: str, level: str) -> bytes | None:
        """A binary GET (a supplement archive), kept raw and reused on a second run."""
        from pathlib import Path

        if self.raw is not None:
            record = self.raw.get(accession, level)
            if record is not None and Path(record.path).exists():
                return Path(record.path).read_bytes()
        try:
            response = self.client.get(url)
            response.raise_for_status()
        except httpx.HTTPError:  # pragma: no cover - depends on the network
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
            if not (publication.pmcid and publication.open_access):
                continue
            data = self._get_bytes(
                EUROPE_PMC_SUPPLEMENT.format(pmcid=publication.pmcid),
                accession=accession,
                level=f"supplement_{publication.pmcid}",
            )
            if data:
                publication.supplement = read_supplement(data, label=publication.pmcid)

    def read_full_text(self, publications: list[Publication], *, accession: str) -> None:
        """Read each open-access paper: methods into `methods`, the rest into `article`.

        The abstract rarely names a kit or a primer; the methods do, and the tables and
        supplement pointers carry the sample metadata a paper never put in ENA. A paper we
        cannot read (no PMC id, or not open access) keeps `methods = None` and
        `article = None`, and the caller falls back to the abstract rather than pretending.
        """
        for publication in publications:
            if not (publication.pmcid and publication.open_access):
                continue
            xml = self.europepmc_full_text(publication.pmcid, accession=accession)
            if not xml:
                continue
            facts = article_facts(xml)
            publication.methods = facts.methods or None
            publication.article = facts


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


_MATCH_RANK = {"declared": 3, "verified": 2, "candidate": 1}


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
