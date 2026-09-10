"""probeBase fetcher: CSV list export + detail pages, with provenance.

Origin and adaptation rationale: see PROVENANCE.md. The legacy scraper
(`workflow_16s/upstream/sequences/primers/probebase.py`) fetched the list page,
then ran a search and scraped one detail page per primer. This implementation
uses the site's own CSV export for the list (one request for thousands of rows),
resolves filter values from the site's own <select> options instead of trusting
hardcoded strings, and fetches detail pages only for sequences, throttled, with
retry/backoff and a polite user agent.

Citation: Greuter et al. 2016 NAR; Loy et al. 2007 NAR; Loy et al. 2003 NAR.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
import time
from datetime import date
from html.parser import HTMLParser
from importlib import resources
from pathlib import Path
from typing import Any

import httpx
from pydantic import BaseModel
from tenacity import retry, stop_after_attempt, wait_exponential

BASE_URL = "https://probebase.net"
LIST_PATH = "/lists/probes/"
DETAIL_PATH = "/results/{probe_id}/"
EXPORT_PARAM = "_export"
BUNDLED_SNAPSHOT = "data/primer_snapshot.json"
DEFAULT_USER_AGENT = "ampliconflow/0.0.1 (research use; probebase.net credits apply)"
CITATION = "Greuter et al. 2016 NAR; Loy et al. 2007 NAR; Loy et al. 2003 NAR"


class _SelectParser(HTMLParser):
    """Collect {select name: {option label: option value}} from HTML."""

    def __init__(self) -> None:
        super().__init__()
        self.selects: dict[str, dict[str, str]] = {}
        self._name: str | None = None
        self._value: str | None = None
        self._text: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attributes = dict(attrs)
        if tag == "select":
            self._name = attributes.get("name")
            if self._name:
                self.selects.setdefault(self._name, {})
        elif tag == "option" and self._name:
            self._value = attributes.get("value") or ""
            self._text = []

    def handle_data(self, data: str) -> None:
        if self._value is not None:
            self._text.append(data)

    def handle_endtag(self, tag: str) -> None:
        if tag == "option" and self._name and self._value is not None:
            label = " ".join("".join(self._text).split())
            if label:
                self.selects[self._name][label] = self._value
            self._value = None
        elif tag == "select":
            self._name = None


class _TableParser(HTMLParser):
    """Collect table rows as lists of trimmed cell strings."""

    def __init__(self) -> None:
        super().__init__()
        self.rows: list[list[str]] = []
        self._row: list[str] | None = None
        self._cell: list[str] | None = None

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag == "tr":
            self._row = []
        elif tag in ("td", "th") and self._row is not None:
            self._cell = []

    def handle_data(self, data: str) -> None:
        if self._cell is not None:
            self._cell.append(data)

    def handle_endtag(self, tag: str) -> None:
        if tag in ("td", "th") and self._cell is not None and self._row is not None:
            self._row.append(" ".join("".join(self._cell).split()))
            self._cell = None
        elif tag == "tr" and self._row is not None:
            if any(self._row):
                self.rows.append(self._row)
            self._row = None


class _ProbeLinkParser(HTMLParser):
    """Collect {probe name: probe id} from list-page links /results/<id>/."""

    def __init__(self) -> None:
        super().__init__()
        self.links: dict[str, str] = {}
        self._probe_id: str | None = None
        self._text: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag != "a":
            return
        href = dict(attrs).get("href") or ""
        match = re.search(r"/results/(\d+)/?$", href)
        if match:
            self._probe_id = match.group(1)
            self._text = []

    def handle_data(self, data: str) -> None:
        if self._probe_id is not None:
            self._text.append(data)

    def handle_endtag(self, tag: str) -> None:
        if tag == "a" and self._probe_id is not None:
            name = " ".join("".join(self._text).split())
            if name:
                self.links.setdefault(name, self._probe_id)
            self._probe_id = None


class ProbeMeta(BaseModel):
    """One row of the probeBase list export."""

    name: str
    alm_name: str | None = None
    category: str | None = None
    target_rrna: str | None = None
    specificity: str | None = None
    is_fish: bool | None = None
    is_primer: bool | None = None


class ProbeDetail(BaseModel):
    """Fields from a probeBase detail page."""

    accession: str | None = None
    alm_name: str | None = None
    categories: str | None = None
    specificity: str | None = None
    taxonomy: str | None = None
    sequence: str | None = None
    length_nt: int | None = None
    gc_percent: float | None = None
    target_rrna: str | None = None
    position: str | None = None
    formamide: str | None = None
    references: str | None = None
    remarks: str | None = None


def client(user_agent: str = DEFAULT_USER_AGENT, *, timeout: float = 30.0) -> httpx.Client:
    """An httpx client with a polite user agent and redirect following."""
    return httpx.Client(headers={"User-Agent": user_agent}, timeout=timeout, follow_redirects=True)


def _clean(value: str | None) -> str | None:
    if value is None:
        return None
    text = value.strip()
    return text or None


def _bool(value: str | None) -> bool | None:
    text = (value or "").strip().lower()
    if text in ("true", "yes", "1"):
        return True
    if text in ("false", "no", "0"):
        return False
    return None


def _int(value: str | None) -> int | None:
    text = (value or "").strip()
    try:
        return int(text)
    except ValueError:
        return None


def _float(value: str | None) -> float | None:
    text = (value or "").strip()
    try:
        return float(text)
    except ValueError:
        return None


@retry(stop=stop_after_attempt(3), wait=wait_exponential(multiplier=0.5, max=8), reraise=True)
def _get(client: httpx.Client, url: str, params: dict[str, Any] | None = None) -> httpx.Response:
    response = client.get(url, params=params)
    response.raise_for_status()
    return response


def fetch_list_html(client: httpx.Client) -> str:
    """Fetch the probe list page (filters live here; links carry probe ids)."""
    return _get(client, BASE_URL + LIST_PATH).text


def parse_filter_options(html: str) -> dict[str, dict[str, str]]:
    """Extract filter name -> {label: value} from the list page."""
    parser = _SelectParser()
    parser.feed(html)
    return parser.selects


def parse_probe_ids(html: str) -> dict[str, str]:
    """Extract probe name -> probe id from the list-page detail links."""
    parser = _ProbeLinkParser()
    parser.feed(html)
    return parser.links


def resolve_filters(options: dict[str, dict[str, str]], **wanted: Any) -> dict[str, str]:
    """Map human filter values (e.g. target_rrna='16S', is_primer=True) to params."""
    resolved: dict[str, str] = {}
    for key, value in wanted.items():
        if value is None:
            continue
        choices = options.get(key)
        if not choices:
            raise ValueError(f"unknown filter {key!r}; available: {sorted(options)}")
        label = "Yes" if value is True else "No" if value is False else str(value)
        matches = {v for k, v in choices.items() if k.lower() == label.lower()}
        if not matches:
            raise ValueError(f"{key}={value!r} not offered; choices: {sorted(choices)}")
        resolved[key] = matches.pop()
    return resolved


def fetch_export_csv(client: httpx.Client, filters: dict[str, str] | None = None) -> str:
    """Fetch the full list as CSV (one request for all rows)."""
    params = dict(filters or {})
    params[EXPORT_PARAM] = "csv"
    return _get(client, BASE_URL + LIST_PATH, params=params).text


def parse_export(text: str) -> list[ProbeMeta]:
    """Parse the exported CSV into ProbeMeta rows."""
    rows: list[ProbeMeta] = []
    for raw in csv.DictReader(io.StringIO(text)):
        name = (raw.get("Probe name") or "").strip()
        if not name:
            continue
        rows.append(
            ProbeMeta(
                name=name,
                alm_name=_clean(raw.get("Full name (Alm et al.)")),
                category=_clean(raw.get("Category")),
                target_rrna=_clean(raw.get("Target rRNA")),
                specificity=_clean(raw.get("Specificity")),
                is_fish=_bool(raw.get("FISH")),
                is_primer=_bool(raw.get("Primer")),
            )
        )
    return rows


def fetch_detail(client: httpx.Client, probe_id: int | str) -> ProbeDetail:
    """Fetch and parse one probe detail page."""
    html = _get(client, BASE_URL + DETAIL_PATH.format(probe_id=probe_id)).text
    return parse_detail(html)


def parse_detail(html: str) -> ProbeDetail:
    """Parse a detail page into ProbeDetail (label/value table + sequence)."""
    parser = _TableParser()
    parser.feed(html)
    fields: dict[str, str] = {}
    for row in parser.rows:
        if len(row) >= 2 and row[0] and row[0] not in fields:
            fields[row[0]] = row[1]
    sequence = fields.get("Sequence")
    if sequence:
        sequence = re.sub(r"^5'?\s*-?", "", sequence)
        sequence = re.sub(r"-?\s*3'?$", "", sequence)
        sequence = re.sub(r"[^A-Za-z]", "", sequence).upper()
    return ProbeDetail(
        accession=fields.get("Accession no."),
        alm_name=fields.get("Full name (Alm et al.)"),
        categories=fields.get("Categories"),
        specificity=fields.get("Specificity"),
        taxonomy=fields.get("Taxonomy"),
        sequence=sequence or None,
        length_nt=_int(fields.get("Length [nt]")),
        gc_percent=_float(fields.get("G+C content [%]")),
        target_rrna=fields.get("Target rRNA"),
        position=fields.get("Position"),
        formamide=fields.get("Formamide"),
        references=fields.get("References"),
        remarks=fields.get("Remarks"),
    )


def update_snapshot(
    out_path: Path,
    *,
    target_rrna: str | None = "16S",
    primers_only: bool = True,
    insitu: bool | None = None,
    category: str | None = None,
    with_sequences: bool = False,
    limit: int | None = None,
    detail_delay_s: float = 0.2,
    user_agent: str = DEFAULT_USER_AGENT,
) -> dict[str, Any]:
    """Fetch probeBase and write a dated snapshot JSON with provenance."""
    with client(user_agent) as http:
        list_html = fetch_list_html(http)
        options = parse_filter_options(list_html)
        probe_ids = parse_probe_ids(list_html) if with_sequences else {}
        filters = resolve_filters(
            options,
            target_rna=target_rrna,
            is_primer=True if primers_only else None,
            insitu=insitu,
            category=category,
        )
        rows = parse_export(fetch_export_csv(http, filters))
        if limit is not None:
            rows = rows[:limit]

        entries: list[dict[str, Any]] = []
        missing: list[str] = []
        for row in rows:
            detail = None
            if with_sequences:
                probe_id = probe_ids.get(row.name)
                if probe_id is None:
                    missing.append(row.name)
                else:
                    try:
                        detail = fetch_detail(http, probe_id).model_dump()
                    except httpx.HTTPError:
                        missing.append(row.name)
                    time.sleep(detail_delay_s)
            entries.append({**row.model_dump(), "detail": detail})

    payload: dict[str, Any] = {
        "source": {
            "url": BASE_URL + LIST_PATH,
            "retrieved_at": date.today().isoformat(),
            "filters": filters,
            "user_agent": user_agent,
            "citation": CITATION,
            "tool": "ampliconflow refs update",
        },
        "count": len(entries),
        "with_sequences": with_sequences,
        "details_missing": missing,
        "entries": entries,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
    tmp.replace(out_path)
    payload["sha256"] = hashlib.sha256(out_path.read_bytes()).hexdigest()
    return payload


def read_snapshot(path: Path) -> dict[str, Any]:
    """Read a snapshot JSON from disk."""
    return json.loads(Path(path).read_text(encoding="utf-8"))


def bundled_snapshot() -> dict[str, Any]:
    """Read the packaged snapshot shipped with the distribution."""
    return json.loads(
        resources.files("ampliconflow").joinpath(BUNDLED_SNAPSHOT).read_text(encoding="utf-8")
    )
