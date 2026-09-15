"""One place for every literature source: its key, its rate limit, its cache namespace.

The finder in `publications.py` grew its sources inline. This is the layer that makes the
set explicit and extensible, so a source can be added, disabled, or measured without
touching the linking logic. Each source answers one of two questions:

  search   which papers match this title/identifier?
  resolve  what is available for this DOI (open-access copies, full text, metadata)?

Every source declares whether it needs a key, so a keyless run is a smaller run, not a
failed one. Nothing here writes to the release; it returns normalized `Hit` records and the
caller decides. No shadow libraries, by design and by policy.
"""

from __future__ import annotations

import time
import xml.etree.ElementTree as ET
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from typing import Any
from urllib.parse import quote

import httpx

from .secrets import contact, get_secret

USER_AGENT = "ampliconflow/0.1 (+https://github.com/heathermacgregor/ampliconflow)"


@dataclass
class Hit:
    """One normalized paper record, whatever the source looked like."""

    source: str
    title: str
    doi: str | None = None
    year: int | None = None
    venue: str | None = None
    oa: bool | None = None
    pdf: str | None = None
    full_text: str | None = None
    identifier: str | None = None
    extra: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {key: value for key, value in self.__dict__.items() if value not in (None, {}, "")}


@dataclass(frozen=True)
class Source:
    """A source and how to treat it."""

    name: str
    summary: str
    kind: str  # "search" or "resolve"
    key_env: str | None = None
    min_interval: float = 1.0  # seconds between calls, our politeness, not the API's limit
    needs_contact: bool = False
    url: str = ""

    def available(self) -> bool:
        """True when the source can run: no key needed, or the key is present."""
        return not self.key_env or bool(get_secret(self.key_env))


SOURCES: dict[str, Source] = {
    "europepmc": Source(
        "europepmc",
        "Europe PMC: search and full-text XML",
        "search",
        url="https://www.ebi.ac.uk/europepmc/webservices/rest/search",
    ),
    "pubmed": Source(
        "pubmed",
        "PubMed via NCBI eutils",
        "search",
        url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
    ),
    "crossref": Source(
        "crossref",
        "Crossref metadata and TDM links",
        "search",
        needs_contact=True,
        url="https://api.crossref.org/works",
    ),
    "openalex": Source(
        "openalex",
        "OpenAlex works",
        "search",
        needs_contact=True,
        url="https://api.openalex.org/works",
    ),
    "doaj": Source(
        "doaj",
        "DOAJ: open-access journal articles",
        "search",
        url="https://doaj.org/api/search/articles/",
    ),
    "arxiv": Source(
        "arxiv",
        "arXiv preprints",
        "search",
        min_interval=3.0,
        url="https://export.arxiv.org/api/query",
    ),
    "biorxiv": Source(
        "biorxiv", "bioRxiv preprints", "search", url="https://api.biorxiv.org/details/biorxiv/"
    ),
    "core": Source(
        "core",
        "CORE: aggregated open-access full text",
        "search",
        key_env="CORE_API_KEY",
        url="https://api.core.ac.uk/v3/search/works",
    ),
    "springer": Source(
        "springer",
        "Springer Nature: open access and metadata",
        "search",
        key_env="SPRINGER_OA_API_KEY",
        url="https://api.springernature.com/openaccess/json",
    ),
    "elsevier": Source(
        "elsevier",
        "Elsevier: Scopus metadata and abstracts",
        "search",
        key_env="ELSEVIER_API_KEY",
        url="https://api.elsevier.com/content/search/scopus",
    ),
    "unpaywall": Source(
        "unpaywall",
        "Unpaywall: open-access locations for a DOI",
        "resolve",
        needs_contact=True,
        url="https://api.unpaywall.org/v2/",
    ),
}


class RateLimiter:
    """One sleep between calls to the same host, so a fan-out stays polite."""

    def __init__(
        self,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
    ) -> None:
        self._clock = clock
        self._sleep = sleep
        self._last: dict[str, float] = {}

    def wait(self, name: str, interval: float) -> None:
        last = self._last.get(name)
        now = self._clock()
        if last is not None:
            remaining = interval - (now - last)
            if remaining > 0:
                self._sleep(remaining)
        self._last[name] = self._clock()


def _get(
    client: httpx.Client,
    url: str,
    *,
    headers: Mapping[str, str] | None = None,
    params: Mapping[str, Any] | None = None,
) -> httpx.Response:
    """A GET that raises for the caller to catch, with a timeout that cannot hang a batch."""
    return client.get(url, headers=dict(headers or {}), params=dict(params or {}), timeout=30.0)


def _year(value: Any) -> int | None:
    try:
        year = int(str(value)[:4])
    except (TypeError, ValueError):
        return None
    return year if 1800 < year < 2200 else None


# --- search -----------------------------------------------------------------


def search_europepmc(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    response = _get(
        client,
        SOURCES["europepmc"].url,
        params={"query": query, "format": "json", "pageSize": limit, "resultType": "core"},
    )
    response.raise_for_status()
    hits = []
    for row in response.json().get("resultList", {}).get("result", []):
        hits.append(
            Hit(
                "europepmc",
                row.get("title", ""),
                doi=row.get("doi"),
                year=_year(row.get("pubYear")),
                venue=row.get("journalTitle"),
                oa=(row.get("isOpenAccess") == "Y") if row.get("isOpenAccess") else None,
                identifier=row.get("pmid") or row.get("pmcid"),
            )
        )
    return hits


def search_crossref(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    response = _get(
        client,
        SOURCES["crossref"].url,
        params={"query.bibliographic": query, "rows": limit, "mailto": contact()},
    )
    response.raise_for_status()
    hits = []
    for item in response.json().get("message", {}).get("items", []):
        titles = item.get("title") or [""]
        issued = (item.get("issued") or {}).get("date-parts") or [[None]]
        hits.append(
            Hit(
                "crossref",
                titles[0],
                doi=item.get("DOI"),
                year=_year(issued[0][0]),
                venue=(item.get("container-title") or [None])[0],
            )
        )
    return hits


def search_openalex(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    response = _get(
        client,
        SOURCES["openalex"].url,
        params={"search": query, "per-page": limit, "mailto": contact()},
    )
    response.raise_for_status()
    hits = []
    for row in response.json().get("results", []):
        oa = row.get("open_access") or {}
        source = (row.get("primary_location") or {}).get("source") or {}
        hits.append(
            Hit(
                "openalex",
                row.get("title") or "",
                doi=(row.get("doi") or "").split("/")[-1],
                year=row.get("publication_year"),
                venue=source.get("display_name"),
                oa=oa.get("is_oa"),
                pdf=oa.get("oa_url"),
                identifier=row.get("id", "").split("/")[-1],
            )
        )
    return hits


def search_doaj(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    response = _get(client, SOURCES["doaj"].url + quote(query), params={"pageSize": limit})
    response.raise_for_status()
    hits = []
    for row in response.json().get("results", []):
        bib = row.get("bibjson", {})
        links = bib.get("link") or []
        pdf = next((link.get("url") for link in links if link.get("type") == "fulltext"), None)
        ids = {entry.get("type"): entry.get("id") for entry in bib.get("identifier", [])}
        hits.append(
            Hit(
                "doaj",
                bib.get("title", ""),
                doi=ids.get("doi"),
                year=_year(bib.get("year")),
                venue=(bib.get("journal") or {}).get("title"),
                oa=True,
                pdf=pdf,
            )
        )
    return hits


_ATOM = "{http://www.w3.org/2005/Atom}"


def search_arxiv(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    response = _get(
        client,
        SOURCES["arxiv"].url,
        params={"search_query": f'all:"{query}"', "max_results": limit},
    )
    response.raise_for_status()
    hits = []
    for entry in ET.fromstring(response.text).findall(f"{_ATOM}entry"):
        title = (entry.findtext(f"{_ATOM}title") or "").strip()
        published = entry.findtext(f"{_ATOM}published") or ""
        link = next(
            (
                node.get("href")
                for node in entry.findall(f"{_ATOM}link")
                if node.get("type") == "application/pdf"
            ),
            None,
        )
        hits.append(
            Hit(
                "arxiv",
                " ".join(title.split()),
                year=_year(published),
                pdf=link,
                identifier=(entry.findtext(f"{_ATOM}id") or "").rsplit("/", 1)[-1],
                extra={"type": "preprint"},
            )
        )
    return hits


def search_biorxiv(client: httpx.Client, doi_or_query: str, *, limit: int = 10) -> list[Hit]:
    """bioRxiv resolves by DOI; the details endpoint is the documented one."""
    doi = doi_or_query.replace("https://doi.org/", "").strip()
    response = _get(client, SOURCES["biorxiv"].url + quote(doi), params={"format": "json"})
    response.raise_for_status()
    hits = []
    for row in (response.json().get("collection") or [])[:limit]:
        hits.append(
            Hit(
                "biorxiv",
                row.get("title", ""),
                doi=row.get("doi"),
                year=_year(row.get("date")),
                venue="bioRxiv",
                identifier=row.get("doi"),
                extra={"type": "preprint"},
            )
        )
    return hits


def search_core(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    key = get_secret("CORE_API_KEY")
    response = _get(
        client,
        SOURCES["core"].url,
        headers={"Authorization": f"Bearer {key}"},
        params={"q": query, "limit": limit},
    )
    response.raise_for_status()
    hits = []
    for row in response.json().get("results", []):
        hits.append(
            Hit(
                "core",
                row.get("title") or "",
                doi=row.get("doi"),
                year=row.get("yearPublished"),
                oa=True,
                pdf=row.get("downloadUrl"),
                identifier=str(row.get("id") or ""),
                extra={"full_text": bool(row.get("fullText"))},
            )
        )
    return hits


def search_springer(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    """Springer's open-access endpoint, then their metadata endpoint, whichever has a key."""
    hits: list[Hit] = []
    for key_env in ("SPRINGER_OA_API_KEY", "SPRINGER_META_API_KEY"):
        key = get_secret(key_env)
        if not key:
            continue
        url = (
            "https://api.springernature.com/openaccess/json"
            if "OA" in key_env
            else "https://api.springernature.com/meta/v2/json"
        )
        response = _get(client, url, params={"q": query, "p": limit, "api_key": key})
        if response.status_code != 200:
            continue
        for row in response.json().get("records", []):
            creators = [c.get("creator") for c in row.get("creators", [])]
            links = row.get("url") or []
            hits.append(
                Hit(
                    "springer",
                    row.get("title", ""),
                    doi=row.get("doi"),
                    year=_year(row.get("publicationDate")),
                    venue=row.get("publicationName"),
                    oa=("OA" in key_env),
                    pdf=links[0].get("value") if links else None,
                    identifier=row.get("identifier"),
                    extra={"creators": creators[:3]},
                )
            )
        if hits:
            break
    return hits


def search_elsevier(client: httpx.Client, query: str, *, limit: int = 10) -> list[Hit]:
    """Scopus search. The article endpoint needs an entitlement this key does not carry."""
    key = get_secret("ELSEVIER_API_KEY")
    response = _get(
        client,
        SOURCES["elsevier"].url,
        headers={"X-ELS-APIKey": key or "", "Accept": "application/json"},
        params={"query": query, "count": limit},
    )
    response.raise_for_status()
    hits = []
    for row in response.json().get("search-results", {}).get("entry", []):
        hits.append(
            Hit(
                "elsevier",
                row.get("dc:title") or "",
                doi=row.get("prism:doi"),
                year=_year(row.get("prism:coverDate")),
                venue=row.get("prism:publicationName"),
                identifier=row.get("dc:identifier"),
                extra={"pii": row.get("pii"), "citedby": row.get("citedby-count")},
            )
        )
    return hits


def resolve_unpaywall(client: httpx.Client, doi: str, *, limit: int = 1) -> list[Hit]:
    response = _get(client, SOURCES["unpaywall"].url + quote(doi), params={"email": contact()})
    response.raise_for_status()
    row = response.json()
    best = row.get("best_oa_location") or {}
    return [
        Hit(
            "unpaywall",
            row.get("title") or "",
            doi=row.get("doi"),
            year=row.get("year"),
            oa=row.get("is_oa"),
            pdf=best.get("url_for_pdf") or best.get("url"),
            full_text=best.get("url_for_landing_page"),
            extra={"locations": len(row.get("oa_locations") or [])},
        )
    ]


SEARCHERS: dict[str, Callable[..., list[Hit]]] = {
    "europepmc": search_europepmc,
    "crossref": search_crossref,
    "openalex": search_openalex,
    "doaj": search_doaj,
    "arxiv": search_arxiv,
    "biorxiv": search_biorxiv,
    "core": search_core,
    "springer": search_springer,
    "elsevier": search_elsevier,
    "unpaywall": resolve_unpaywall,
}


def search_all(
    query: str,
    *,
    sources: Iterable[str] | None = None,
    client: httpx.Client | None = None,
    limiter: RateLimiter | None = None,
) -> dict[str, Any]:
    """Fan out over the sources, keeping each source's outcome separate.

    A source that needs a key and has none is reported as `skipped`, not as a failure: the
    caller gets the set of answers it could have, plus the reasons for the ones it could not.
    """
    names = list(sources) if sources else [n for n, src in SOURCES.items() if src.kind == "search"]
    own_client = client is None
    client = client or httpx.Client(
        headers={"User-Agent": USER_AGENT, "Accept": "application/json"}
    )
    limiter = limiter or RateLimiter()
    results: dict[str, Any] = {"query": query, "hits": [], "sources": {}, "skipped": {}}
    try:
        for name in names:
            source = SOURCES.get(name)
            if source is None:
                results["skipped"][name] = "unknown source"
                continue
            if not source.available():
                results["skipped"][name] = f"no {source.key_env}"
                continue
            limiter.wait(name, source.min_interval)
            started = time.monotonic()
            try:
                hits = SEARCHERS[name](client, query)
            except Exception as error:  # a source out is not a run failure
                results["sources"][name] = {
                    "ok": False,
                    "error": f"{type(error).__name__}: {error}",
                    "seconds": round(time.monotonic() - started, 1),
                }
                continue
            for hit in hits:
                results["hits"].append(hit.as_dict())
            results["sources"][name] = {
                "ok": True,
                "hits": len(hits),
                "seconds": round(time.monotonic() - started, 1),
            }
    finally:
        if own_client:
            client.close()
    return results


def summary() -> list[dict[str, Any]]:
    """The source table for a CLI: what each one is, and whether it can run here."""
    rows = []
    for name, source in SOURCES.items():
        rows.append(
            {
                "name": name,
                "kind": source.kind,
                "key_env": source.key_env,
                "available": source.available(),
                "min_interval": source.min_interval,
                "summary": source.summary,
                "url": source.url,
            }
        )
    return rows
