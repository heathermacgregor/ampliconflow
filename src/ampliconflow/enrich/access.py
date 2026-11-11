"""Resolve a paper to a readable full text without touching a publisher page.

Publisher sites answer an unauthenticated client with 403 and a bot challenge (measured 2026-11-10:
ScienceDirect, Wiley and ASM all 403; Nature returns a consent redirect). Breaking that is both
against the terms and counterproductive, because publishers retaliate against the institutional IP
range. So this module only asks indexes that are meant to be asked:

 - Europe PMC, which knows the PMCID and whether the paper is in the open-access subset;
 - the PMC open-access JATS endpoint, which returns structured XML with the tables in it;
 - Unpaywall, which indexes repository and publisher copies by DOI;
 - Semantic Scholar, which exposes an ``openAccessPdf`` field.

Each source has its own time budget. A source that answers 429, times out or returns nothing is
recorded in ``failures`` and the search moves on, because one slow index must not cost the study. The
result is an ordered list of candidates, best parse target first: JATS XML before PDF before a
landing page. Nothing here downloads the document; that is the caller's job, with its own policy.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from typing import Any

import httpx

from ..cache import MetadataCache, cache_key

EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPE_PMC_XML = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
UNPAYWALL = "https://api.unpaywall.org/v2/{doi}"
SEMANTIC_SCHOLAR = "https://api.semanticscholar.org/graph/v1/paper/DOI:{doi}"

DEFAULT_TIMEOUT = 10.0
USER_AGENT = "ampliconflow/0.0 (mailto:{email})"


def kind_for(url: str) -> str:
    """Classify a URL by what it will actually return, not by which field named it.

    Semantic Scholar's `openAccessPdf.url` is sometimes a DOI resolver, and a DOI resolver returns a
    landing page, so the URL is inspected rather than trusted.
    """
    lowered = url.lower()
    if lowered.startswith("doi.org/") or "doi.org/" in lowered.split("?")[0][:40]:
        return "landing"
    if lowered.endswith(".pdf") or "/pdf" in lowered or "pdfdirect" in lowered:
        return "pdf"
    return "landing"


@dataclass(frozen=True)
class FullTextCandidate:
    """One place a full text might be read from."""

    url: str
    source: str  # europepmc | pmc-oa | unpaywall | semantic-scholar
    kind: str  # jats | pdf | landing
    licence: str | None = None
    evidence: dict[str, Any] = field(default_factory=dict)


@dataclass
class OpenAccessResolver:
    """Find the open copies of a paper, with a per-source budget and no publisher scraping."""

    email: str
    client: httpx.Client | None = None
    cache: MetadataCache | None = None
    timeout: float = DEFAULT_TIMEOUT
    failures: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        if self.client is None:
            self.client = httpx.Client(
                headers={"User-Agent": USER_AGENT.format(email=self.email)},
                timeout=self.timeout, follow_redirects=True)

    # -- plumbing ---------------------------------------------------------------

    def _get_json(self, url: str, params: dict[str, Any] | None = None) -> Any | None:
        """One JSON GET with a hard timeout; a failure is recorded, never raised."""
        key = cache_key(url, params or {})
        if self.cache is not None:
            cached = self.cache.get(key)
            if cached is not None:
                try:
                    return json.loads(cached)
                except ValueError:
                    pass
        started = time.monotonic()
        try:
            response = self.client.get(url, params=params, timeout=self.timeout)
            response.raise_for_status()
        except httpx.HTTPError as error:
            elapsed = time.monotonic() - started
            self.failures.append(f"{url} after {elapsed:.1f}s: {type(error).__name__}: {error}")
            return None
        if self.cache is not None:
            self.cache.put(key, response.text, url=str(response.request.url))
        return response.json()

    # -- sources ----------------------------------------------------------------

    def _europepmc(self, *, doi: str | None, pmid: str | None, pmcid: str | None) -> list[FullTextCandidate]:
        # Prefer the most specific identifier. A PMID is tried before a DOI only when it looks
        # like one: `Publication.id` can hold a placeholder, and a query for EXT_ID:1 finds
        # nothing while the DOI beside it would have found the paper (2026-11-10).
        query = None
        if pmcid:
            query = f"PMCID:{pmcid}"
        elif doi:
            query = f'DOI:"{doi}"'
        elif pmid and str(pmid).isdigit():
            query = f"EXT_ID:{pmid}"
        if query is None:
            return []
        payload = self._get_json(EUROPE_PMC, {"query": query, "format": "json", "resultType": "core"})
        if not payload:
            return []
        results = (payload.get("resultList") or {}).get("result") or []
        out: list[FullTextCandidate] = []
        for row in results[:1]:
            found_pmcid = row.get("pmcid")
            if found_pmcid and row.get("inEPMC") in (True, "Y", "y"):
                out.append(FullTextCandidate(
                    url=EUROPE_PMC_XML.format(pmcid=found_pmcid), source="europepmc", kind="jats",
                    licence=(row.get("license") or None),
                    evidence={"pmcid": found_pmcid, "is_open_access": row.get("isOpenAccess")}))
            for entry in ((row.get("fullTextUrlList") or {}).get("fullTextUrl") or []):
                if str(entry.get("availabilityCode", "")).upper() != "OA":
                    continue
                url = entry.get("url")
                style = str(entry.get("documentStyle", "")).lower()
                if not url:
                    continue
                out.append(FullTextCandidate(
                    url=url, source="europepmc",
                    kind="pdf" if "pdf" in style else kind_for(url),
                    evidence={"document_style": style, "site": entry.get("site")}))
        return out

    def _unpaywall(self, doi: str) -> list[FullTextCandidate]:
        payload = self._get_json(UNPAYWALL.format(doi=doi), {"email": self.email})
        if not payload:
            return []
        out: list[FullTextCandidate] = []
        for key in ("best_oa_location", "first_oa_location"):
            location = payload.get(key) or {}
            url = location.get("url_for_pdf") or location.get("url")
            if not url:
                continue
            out.append(FullTextCandidate(
                url=url, source="unpaywall",
                kind="pdf" if location.get("url_for_pdf") else kind_for(url),
                licence=location.get("license"),
                evidence={"host_type": location.get("host_type"), "version": location.get("version")}))
        return out

    def _semantic_scholar(self, doi: str) -> list[FullTextCandidate]:
        payload = self._get_json(SEMANTIC_SCHOLAR.format(doi=doi), {"fields": "openAccessPdf,title"})
        if not payload:
            return []
        pdf = payload.get("openAccessPdf") or {}
        url = pdf.get("url")
        if not url:
            return []
        return [FullTextCandidate(url=url, source="semantic-scholar", kind=kind_for(url),
                                  evidence={"title": payload.get("title")})]

    # -- public -----------------------------------------------------------------

    def candidates(self, *, doi: str | None = None, pmid: str | None = None,
                   pmcid: str | None = None) -> list[FullTextCandidate]:
        """Every open candidate for a paper, best parse target first, deduplicated by URL."""
        found: list[FullTextCandidate] = []
        found += self._europepmc(doi=doi, pmid=pmid, pmcid=pmcid)
        if doi:
            found += self._unpaywall(doi)
            found += self._semantic_scholar(doi)
        order = {"jats": 0, "pdf": 1, "landing": 2}
        seen: set[str] = set()
        unique: list[FullTextCandidate] = []
        for candidate in sorted(found, key=lambda c: order.get(c.kind, 3)):
            if candidate.url in seen:
                continue
            seen.add(candidate.url)
            unique.append(candidate)
        # A short list is a feature: every candidate costs a fetch, and the caller has a budget.
        jats = [c for c in unique if c.kind == "jats"][:1]
        pdfs = [c for c in unique if c.kind == "pdf"][:2]
        return jats + pdfs


def open_access_for(publication: Any, *, email: str,
                    cache: MetadataCache | None = None) -> list[FullTextCandidate]:
    """Candidates for a ``Publication``-like object: uses whatever identifiers it carries."""
    return OpenAccessResolver(email=email, cache=cache).candidates(
        doi=getattr(publication, "doi", None),
        pmid=getattr(publication, "id", None),
        pmcid=getattr(publication, "pmcid", None))
