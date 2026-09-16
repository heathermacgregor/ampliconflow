"""Fetch what a page or paper actually says, not what a search snippet says.

A search result is a title and a snippet. The two facts that decide whether a paper is a
study's paper, its accession and its title, are routinely in the body instead: a
data-availability paragraph, a methods line, a supplementary note. So a candidate is fetched
and read, and a match has to be in the text that was read. What was read is recorded,
including the case where only an abstract was reachable, so "could not read it" is never
mistaken for "it does not mention this study".

The edge cases, each of them met in this project or in the store:

- **HTML**, tags stripped and script/style dropped, entities unescaped (stdlib parser only).
- **PDFs**, direct or one hop from a landing page (`doi.org` and publisher pages link one).
- **Content-type lies**: the bytes are sniffed for the PDF magic rather than trusted headers.
- **Redirects**, followed, with the final URL recorded (the DOI resolves to the publisher).
- **Non-UTF8 pages**, decoded defensively rather than lost.
- **Huge pages**, capped while reading, so one bad URL cannot fill memory.
- **Paywalls and bot walls** (403, 429, Cloudflare), recorded as unread with the status,
  never as "no mention".
- **A PDF with no text layer** (scanned, or a JS-only viewer), recorded as unread.
"""

from __future__ import annotations

import re
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from html import unescape
from html.parser import HTMLParser
from typing import Any

USER_AGENT = "ampliconflow/0.1 (research; +https://github.com/heathermacgregor/ampliconflow)"
DEFAULT_MAX_BYTES = 3_000_000
DEFAULT_TIMEOUT = 30.0
# Below this many characters a page is a shell (a JS viewer, a cookie wall), not an article.
MIN_USEFUL_TEXT = 400
PDF_MAGIC = b"%PDF"
PDF_LINK = re.compile(r'href=["\']([^"\']+\.pdf(?:\?[^"\']*)?)["\']', re.IGNORECASE)
# Drop everything that is markup or code rather than prose.
SKIP_TAGS = frozenset({"script", "style", "noscript", "svg", "head", "template"})


class _Text(HTMLParser):
    """Prose from an HTML page: no tags, no scripts, no entities."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.chunks: list[str] = []
        self._skip = 0
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag in SKIP_TAGS:
            self._skip += 1
        if tag == "a":
            href = dict(attrs).get("href")
            if href:
                self.links.append(href)

    def handle_endtag(self, tag: str) -> None:
        if tag in SKIP_TAGS and self._skip:
            self._skip -= 1

    def handle_data(self, data: str) -> None:
        if not self._skip and data.strip():
            self.chunks.append(data)

    def text(self) -> str:
        return re.sub(r"\s+", " ", unescape(" ".join(self.chunks))).strip()


def html_to_text(data: bytes, *, encoding: str | None = None) -> tuple[str, list[str]]:
    """The prose of an HTML page, and the links it carried (for a one-hop PDF)."""
    parser = _Text()
    parser.feed(_decode(data, encoding))
    return parser.text(), parser.links


def _decode(data: bytes, encoding: str | None = None) -> str:
    """Text from bytes, without losing a page to a wrong or missing charset."""
    for candidate in filter(None, (encoding, "utf-8", "latin-1")):
        try:
            return data.decode(candidate, errors="strict")
        except (UnicodeDecodeError, LookupError):
            continue
    return data.decode("utf-8", errors="replace")


@dataclass
class FetchResult:
    """What was fetched, what it turned out to be, and what it said."""

    url: str
    final_url: str = ""
    kind: str = "unread"  # html | pdf | text | unread
    status: int | None = None
    text: str = ""
    note: str = ""
    evidence: dict[str, Any] = field(default_factory=dict)

    @property
    def readable(self) -> bool:
        return bool(self.text.strip())

    def as_dict(self) -> dict[str, Any]:
        return {
            "url": self.url,
            "final_url": self.final_url or self.url,
            "kind": self.kind,
            "status": self.status,
            "characters": len(self.text),
            "note": self.note,
            "evidence": self.evidence,
        }


def _get(url: str, *, timeout: float, cap: int) -> tuple[bytes, int, str, str | None]:
    """Raw bytes, status, final URL and content type; capped, and never raising on 4xx/5xx."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "*/*"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return (
            response.read(cap),
            int(getattr(response, "status", 200) or 200),
            response.geturl(),
            response.headers.get("Content-Type"),
        )


def fetch_text(
    url: str,
    *,
    timeout: float = DEFAULT_TIMEOUT,
    max_bytes: int = DEFAULT_MAX_BYTES,
    follow_pdf: bool = True,
) -> FetchResult:
    """Read a URL as prose, whatever it actually is, and say honestly when it is not readable."""
    from .pdf import extract_text

    result = FetchResult(url=url)
    try:
        data, status, final, content_type = _get(url, timeout=timeout, cap=max_bytes)
    except urllib.error.HTTPError as error:
        result.status = error.code
        result.note = (
            "paywall or bot wall" if error.code in (401, 402, 403, 429) else f"HTTP {error.code}"
        )
        return result
    except Exception as error:  # noqa: BLE001 - one bad URL is not worth a traceback
        result.note = f"{type(error).__name__}: {error}"
        return result

    result.status = status
    result.final_url = final
    if data.startswith(PDF_MAGIC) or "pdf" in (content_type or "").lower():
        text, how = extract_text(data)
        if text and text.strip():
            result.kind, result.text = "pdf", text
        else:
            result.note = f"PDF not read ({how or 'no reader'})"
            result.kind = "pdf"
        return result

    text, links = html_to_text(data, encoding=_charset(content_type))
    if len(text) < MIN_USEFUL_TEXT and follow_pdf:
        # A landing page usually links its PDF relatively ("/article.pdf"), so the link is
        # resolved against the page it was found on, or the request goes nowhere.
        linked = _pdf_link(links, final or url)
        if linked:
            reached = fetch_text(linked, timeout=timeout, max_bytes=max_bytes, follow_pdf=False)
            if reached.readable:
                reached.note = f"{reached.note} (via {url})".strip()
                return reached
    result.kind = "html" if "<" in _decode(data[:400]) else "text"
    result.text = text
    if not text.strip():
        result.note = result.note or "empty page"
    elif len(text) < MIN_USEFUL_TEXT:
        result.note = "short page: a viewer, a wall, or the abstract only"
    return result


def _pdf_link(links: list[str], base: str) -> str | None:
    """The first link on a page that points at a PDF, resolved against that page."""
    for link in links:
        candidate = urllib.parse.urljoin(base, link.strip())
        path = urllib.parse.urlparse(candidate).path.lower()
        if path.endswith(".pdf") or "/pdf" in path:
            return candidate
    return None


def _charset(content_type: str | None) -> str | None:
    match = re.search(r"charset=([\w\-]+)", content_type or "", re.IGNORECASE)
    return match.group(1) if match else None


# A keyless web index, for the case the scholarly APIs cannot see: a paywalled paper that
# names its accession only in its data-availability statement. No API key, no contract, so it
# is a last resort: one query per study, and the result is read (see `fetch_text`), never
# trusted from its snippet.
DUCKDUCKGO_HTML = "https://html.duckduckgo.com/html/"
DUCKDUCKGO_LITE = "https://lite.duckduckgo.com/lite/"
_RESULT_LINK = re.compile(r'href="(?:/l/\?uddg=)?(?P<url>[^"&]+)', re.IGNORECASE)


class _DuckResults(HTMLParser):
    """The result links and titles from a DuckDuckGo HTML page."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.rows: list[dict[str, str]] = []
        self._in_title = False
        self._pending: dict[str, str] | None = None

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attributes = dict(attrs)
        if tag == "a":
            href = attributes.get("href") or ""
            classes = attributes.get("class") or ""
            if "result__a" in classes or (href.startswith("http") and "uddg" in href):
                url = href.split("uddg=")[-1] if "uddg=" in href else href
                self._pending = {"url": unescape(url), "title": ""}
                self._in_title = True

    def handle_endtag(self, tag: str) -> None:
        if tag == "a" and self._pending is not None:
            self.rows.append(self._pending)
            self._pending = None
            self._in_title = False

    def handle_data(self, data: str) -> None:
        if self._in_title and self._pending is not None:
            self._pending["title"] += data


class SearchUnavailable(RuntimeError):
    """The search could not run (blocked, offline, markup changed). Not "no results"."""


def duckduckgo(
    query: str, *, limit: int = 5, timeout: float = DEFAULT_TIMEOUT
) -> list[dict[str, str]]:
    """Result URLs and titles for a query, from DuckDuckGo's keyless HTML endpoint.

    A search that could not run raises `SearchUnavailable`; an empty list means the search
    ran and the index held nothing. The two must not be conflated: one is a study without a
    paper, the other is a study we have not looked for yet.
    """
    body = urllib.parse.urlencode({"q": query}).encode()
    request = urllib.request.Request(
        DUCKDUCKGO_HTML,
        data=body,
        headers={
            "User-Agent": USER_AGENT,
            "Content-Type": "application/x-www-form-urlencoded",
            "Accept": "text/html",
        },
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            page = _decode(response.read(DEFAULT_MAX_BYTES))
    except Exception as error:  # noqa: BLE001 - the caller records it as a source failure
        raise SearchUnavailable(f"{type(error).__name__}: {error}") from error
    parser = _DuckResults()
    parser.feed(page)
    seen: set[str] = set()
    out: list[dict[str, str]] = []
    for row in parser.rows:
        url = row.get("url", "")
        if not url.startswith("http") or url in seen:
            continue
        seen.add(url)
        out.append({"url": url, "title": row.get("title", "").strip()})
        if len(out) >= limit:
            break
    return out


def evidence_in(text: str, *, accession: str, title: str | None = None) -> dict[str, Any]:
    """Whether the accession, and how much of the title, is in the text that was read."""
    haystack = re.sub(r"\s+", " ", text or "")
    said_accession = bool(re.search(rf"\b{re.escape(accession)}\b", haystack, re.IGNORECASE))
    said_title = None
    snippet = None
    if accession and said_accession:
        match = re.search(rf".{{0,80}}\b{re.escape(accession)}\b.{{0,80}}", haystack, re.IGNORECASE)
        snippet = match.group(0).strip() if match else None
    if title:
        terms = [term for term in re.split(r"[^0-9a-zA-Z]+", title.lower()) if len(term) > 3]
        if terms:
            seen = sum(1 for term in terms if term in haystack.lower())
            said_title = round(seen / len(terms), 3)
    return {"accession": said_accession, "title_share": said_title, "snippet": snippet}
