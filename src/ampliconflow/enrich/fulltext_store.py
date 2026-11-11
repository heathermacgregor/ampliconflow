"""Keep a paper's full text on disk, and hand it out in pieces.

Fetching and parsing are different jobs with different failure modes. Fetching fails on timeouts and
403s; parsing fails on a table read across the wrong column boundary, and it costs minutes on a large
PDF. Doing both inside one call made a study unbounded (measured 2026-11-10: 185 s against a 45 s
cap, and one paper that had returned 23,316 characters came back empty under a budget).

So the fetch writes the payload to disk with its provenance, and parsing becomes a separate step that
can run later, be retried, or be handed to a reader in chunks. A chunk is a piece of text with its
offsets, so an agent can work through a long paper in order without holding it all at once.

Layout::

    <root>/<accession>/<paper-key>.<ext>        the payload: .xml, .pdf, or .txt
    <root>/<accession>/<paper-key>.json         provenance: url, source, sha256, bytes, chars

Nothing here parses. That is deliberate: the store is the boundary, and a parser reads from it.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterator
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

SUFFIXES = {"jats": ".xml", "xml": ".xml", "pdf": ".pdf", "text": ".txt", "html": ".html",
            "zip": ".zip"}


@dataclass(frozen=True)
class StoredText:
    """One stored payload and what is known about where it came from."""

    path: Path
    sidecar: Path
    accession: str
    source: str
    url: str | None
    sha256: str
    bytes: int


def _paper_key(doi: str | None, pmid: str | None, pmcid: str | None) -> str:
    for value in (pmcid, doi, pmid):
        if value:
            return re.sub(r"[^A-Za-z0-9._-]+", "_", str(value))[:80]
    return "paper"


def store_full_text(root: str | Path, *, accession: str, payload: bytes | str, kind: str,
                    source: str, url: str | None = None,
                    doi: str | None = None, pmid: str | None = None,
                    pmcid: str | None = None) -> StoredText:
    """Write the payload and its provenance, returning where they landed.

    The write is atomic: a temporary file is renamed into place, so a crash mid-write cannot leave a
    half file that a later parser would read as truncated text.
    """
    if isinstance(payload, str):
        data = payload.encode("utf-8")
    else:
        data = payload
    suffix = SUFFIXES.get(kind, ".bin")
    folder = Path(root) / accession
    folder.mkdir(parents=True, exist_ok=True)
    key = _paper_key(doi, pmid, pmcid)
    path = folder / f"{key}{suffix}"
    temporary = path.with_suffix(path.suffix + ".part")
    temporary.write_bytes(data)
    temporary.replace(path)
    record = {
        "accession": accession,
        "key": key,
        "kind": kind,
        "source": source,
        "url": url,
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "bytes": len(data),
        "sha256": hashlib.sha256(data).hexdigest(),
        "retrieved_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    sidecar = folder / f"{key}.json"
    sidecar.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return StoredText(path=path, sidecar=sidecar, accession=accession, source=source, url=url,
                      sha256=record["sha256"], bytes=len(data))


def stored_texts(root: str | Path, accession: str) -> list[StoredText]:
    """Every stored payload for a study, newest first, read from the sidecars."""
    folder = Path(root) / accession
    if not folder.is_dir():
        return []
    out: list[StoredText] = []
    for sidecar in sorted(folder.glob("*.json")):
        try:
            record = json.loads(sidecar.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        # The key can contain dots (`10.1_y`), so the payload name is rebuilt from the stem rather
        # than with Path.with_suffix, which would treat the last dot as the suffix.
        stem = sidecar.stem
        suffix = SUFFIXES.get(str(record.get("kind")), ".bin")
        candidate = folder / f"{stem}{suffix}"
        if not candidate.exists():
            matches = [p for p in folder.glob(f"{stem}.*") if p.suffix != ".json"]
            candidate = matches[0] if matches else candidate
        if not candidate.exists():
            continue
        out.append(StoredText(path=candidate, sidecar=sidecar,
                              accession=accession, source=str(record.get("source")),
                              url=record.get("url"), sha256=str(record.get("sha256")),
                              bytes=int(record.get("bytes") or 0)))
    out.sort(key=lambda item: item.sidecar.stat().st_mtime, reverse=True)
    return out


def read_text(path: str | Path) -> str:
    """The payload as text. A PDF is converted; anything else is decoded."""
    path = Path(path)
    data = path.read_bytes()
    if data[:4] == b"%PDF":
        from .pdf import extract_text

        text, _how = extract_text(data)
        return text or ""
    return data.decode("utf-8", errors="replace")


_PARAGRAPH = re.compile(r"\n\s*\n")


def iter_chunks(text: str, *, max_chars: int = 4000) -> Iterator[tuple[int, int, str]]:
    """Split text into chunks of at most `max_chars`, preferring paragraph boundaries.

    Yields (index, start, end, chunk). A single paragraph longer than the limit is cut at the limit,
    so no chunk exceeds the bound and no text is lost.
    """
    if max_chars <= 0:
        raise ValueError("max_chars must be positive")
    position = 0
    index = 0
    while position < len(text):
        end = min(position + max_chars, len(text))
        if end < len(text):
            window = text[position:end]
            breaks = [m.end() for m in _PARAGRAPH.finditer(window)]
            sensible = [b for b in breaks if b > max_chars // 2]
            if sensible:
                end = position + sensible[-1]
        yield index, position, end, text[position:end]
        position = end
        index += 1


def chunks_for(root: str | Path, accession: str, *, max_chars: int = 4000) -> Iterator[tuple[Path, int, str]]:
    """Chunks across every stored payload for a study: (path, index, chunk)."""
    for item in stored_texts(root, accession):
        text = read_text(item.path)
        for index, _start, _end, chunk in iter_chunks(text, max_chars=max_chars):
            yield item.path, index, chunk
