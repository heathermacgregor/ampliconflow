"""Pull the methods section out of every stored payload for a study.

The methods text is where the kit, the primers and the extraction protocol live, and it is the part a
protocol extractor needs. JATS gives it as a section; a PDF gives it only as prose between headings, so
the heading pattern is the whole trick. Nothing is invented: when no methods section is found the
record says so and keeps the length at zero.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

from .fulltext_store import read_text, stored_texts
from .protocols import article_facts

HEADING = re.compile(
    r"(?im)^\s*(?:\d+\.?\s*)?(?:materials?\s+and\s+methods?|methods?|methodology|"
    r"experimental\s+(?:procedures?|section)|study\s+design)\s*$")
NEXT_HEADING = re.compile(
    r"(?im)^\s*(?:\d+\.?\s*)?(?:results?|discussion|conclusions?|acknowledg\w*|"
    r"references|bibliography|supporting\s+information|supplementary)\s*$")
PDF_METHODS_MAX = 60_000


def methods_from_text(text: str, *, max_chars: int = PDF_METHODS_MAX) -> str:
    """The text between a methods heading and the next section heading, or an empty string."""
    match = HEADING.search(text)
    if not match:
        return ""
    start = match.end()
    rest = text[start:start + max_chars]
    end = NEXT_HEADING.search(rest)
    section = rest[: end.start()] if end else rest
    return " ".join(section.split()).strip()


def methods_for(root: str | Path, accession: str) -> dict:
    """Methods for every stored payload of a study, with provenance and what was found."""
    record: dict = {"accession": accession, "files": [], "best_chars": 0, "best_source": None}
    for item in stored_texts(root, accession):
        entry = {"file": item.path.name, "source": item.source, "chars": 0, "note": None}
        if item.path.suffix == ".xml":
            try:
                facts = article_facts(item.path.read_text())
            except Exception as error:  # noqa: BLE001 - one unreadable XML is not the study
                entry["note"] = f"{type(error).__name__}"
                record["files"].append(entry)
                continue
            text = (facts.methods or "").strip()
            entry["chars"] = len(text)
            entry["from"] = "jats"
            if text:
                entry["file_text"] = text
        else:
            text = methods_from_text(read_text(item.path))
            entry["chars"] = len(text)
            entry["from"] = "heading"
            if text:
                entry["file_text"] = text
            elif not text:
                entry["note"] = "no methods heading found"
        if entry["chars"] > record["best_chars"]:
            record["best_chars"] = entry["chars"]
            record["best_source"] = item.path.name
            record["methods"] = entry.get("file_text", "")
        record["files"].append(entry)
    return record


def write_methods(root: str | Path, accession: str) -> Path | None:
    """Write `<store>/<accession>/methods.json` and return its path."""
    record = methods_for(root, accession)
    if not record["files"]:
        return None
    path = Path(root) / accession / "methods.json"
    path.write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
    return path


def main(argv: list[str] | None = None) -> int:
    argv = argv or sys.argv[1:]
    if not argv:
        print("usage: python -m ampliconflow.enrich.methods <store-root> [accession ...]")
        return 2
    root = Path(argv[0])
    accessions = argv[1:] or [d.name for d in sorted(root.iterdir()) if d.is_dir()]
    for accession in accessions:
        path = write_methods(root, accession)
        record = methods_for(root, accession)
        print(f"{accession}: {record['best_chars']} chars from {record['best_source']}"
              f" -> {path.name if path else 'nothing stored'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
