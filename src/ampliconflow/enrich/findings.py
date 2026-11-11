"""Pull numeric claims out of a stored paper so a reproduction test has something to check.

No model, no schema, no second pass: a sentence that carries a statistic and a number becomes one
record. Anything a parser cannot tie to a sentence is left out rather than guessed.
"""

from __future__ import annotations

import html
import json
import re
import sys
from pathlib import Path

from .fulltext_store import read_text, stored_texts

PATTERNS = {
    "r2": re.compile(r"\bR\s*\^?\s*2\s*[=:]\s*(-?\d*\.?\d+)"),
    "p": re.compile(r"\bp\s*[=<>]\s*(\d*\.?\d+(?:[eE][-+]?\d+)?)"),
    "n": re.compile(r"\bn\s*=\s*(\d+)"),
    "rho": re.compile(r"(?:rho|Spearman'?s?\s*r)\s*[=:]\s*(-?\d*\.?\d+)"),
    "percent": re.compile(r"(\d*\.?\d+)\s*(?:%|per\s?cent)"),
}
SENTENCE = re.compile(r"(?<=[.!?])\s+")


def findings(text: str, *, max_chars: int = 300) -> list[dict]:
    """One record per sentence that carries a statistic: the metric, the value, and the sentence."""
    # JATS markup leaks into a sentence ("<italic>C.</italic>"); strip tags before splitting.
    text = html.unescape(re.sub(r"<[^>]+>", " ", text))
    out: list[dict] = []
    for sentence in SENTENCE.split(text):
        sentence = " ".join(sentence.split())
        if not 20 <= len(sentence) <= max_chars:
            continue
        hits = {name: pattern.findall(sentence) for name, pattern in PATTERNS.items()}
        hits = {name: values for name, values in hits.items() if values}
        if not hits:
            continue
        out.append({"sentence": sentence, **{k: v[0] for k, v in hits.items()},
                    "metrics": sorted(hits)})
    return out


def findings_for(root: str | Path, accession: str) -> list[dict]:
    """Every claim found in every stored payload for a study, with the source file."""
    out = []
    for item in stored_texts(root, accession):
        for record in findings(read_text(item.path)):
            out.append({"accession": accession, "file": item.path.name,
                        "source": item.source, **record})
    return out


def write_jsonl(records: list[dict], path: str | Path) -> None:
    Path(path).write_text("\n".join(json.dumps(r, ensure_ascii=False) for r in records) + "\n",
                          encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    argv = argv or sys.argv[1:]
    if len(argv) < 2:
        print("usage: python -m ampliconflow.enrich.findings <store-root> <accession> [out.jsonl]")
        return 2
    root, accession = argv[0], argv[1]
    records = findings_for(root, accession)
    if len(argv) > 2:
        write_jsonl(records, argv[2])
        print(f"{len(records)} findings -> {argv[2]}")
    else:
        for record in records:
            print(json.dumps(record, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
