"""Where methods live, what papers usually report, and which detections are false positives.

A classifier needs a description of the corpus before it can be trained, and this is that
description, measured rather than assumed:

- how papers are sectioned, and which headings actually occur;
- which fields are reported often and which are rare, so a missing value can be read as rare
  rather than as a failure;
- where each field is presented: methods prose, a table, the supplement;
- which rule detections survive their checks and which are rejected, with examples, because
  the rejected set is the negative class a classifier needs.

Run it over a sample of the converted corpus; it writes a JSON table and prints the shape.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

HEADINGS = (
    ("methods", r"(?i)\b(materials?\s+and\s+methods?|methods?\s+and\s+materials?|"
                r"methodology|methods?)\b"),
    ("results", r"(?i)\bresults?\b"),
    ("discussion", r"(?i)\bdiscussion\b"),
    ("conclusion", r"(?i)\bconclusions?\b"),
    ("references", r"(?i)\b(references|bibliography)\b"),
    ("abstract", r"(?i)\babstract\b"),
    ("supplement", r"(?i)\b(supplementary|supporting information)\b"),
)


def sections(text: str) -> list[dict]:
    """Section spans, from headings in order. Overlapping headings resolve to the earliest."""
    marks = []
    for label, pattern in HEADINGS:
        for match in re.finditer(pattern, text):
            marks.append((match.start(), label))
    marks.sort()
    spans, seen = [], set()
    for index, (start, label) in enumerate(marks):
        if label in seen:
            continue
        seen.add(label)
        end = marks[index + 1][0] if index + 1 < len(marks) else len(text)
        spans.append({"label": label, "start": start, "end": end})
    return spans


def section_of(spans: list[dict], position: int) -> str:
    for span in spans:
        if span["start"] <= position < span["end"]:
            return span["label"]
    return "unplaced"


def in_table(text: str, position: int, window: int = 400) -> bool:
    """Crude table proximity: many tabs or pipes near the hit."""
    block = text[max(0, position - window): position + window]
    return block.count("\t") >= 3 or block.count("|") >= 3


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/papers_text"))
    parser.add_argument("--limit", type=int, default=150)
    parser.add_argument("--out", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/tmp/methods_layout.json"))
    args = parser.parse_args()

    from ampliconflow.enrich.paper_rules import rule_fields
    from ampliconflow.enrich.primer_text import primer_hits
    from ampliconflow.enrich.protocols import extract_protocol

    index = args.corpus / "index.tsv"
    rows = []
    if index.exists():
        for line in index.read_text().splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 4 and parts[2] == "ok":
                rows.append(parts[3])
    rows = rows[: args.limit]

    section_counts = Counter()
    field_papers = Counter()
    field_sections: dict[str, Counter] = defaultdict(Counter)
    field_tables: dict[str, int] = defaultdict(int)
    hits_per_field = Counter()
    papers = 0
    rejected_examples: dict[str, list[str]] = defaultdict(list)

    for name in rows:
        path = args.corpus / name
        if not path.exists():
            continue
        text = path.read_text(errors="replace")
        if len(text) < 4000:
            continue
        papers += 1
        spans = sections(text)
        for span in spans:
            section_counts[span["label"]] += 1

        from paper_methods_local import _valid

        found: dict[str, list[tuple[str, int]]] = defaultdict(list)
        for field, (value, _sentence) in rule_fields(text).items():
            found[field].append((str(value), 0))
        try:
            protocol = extract_protocol(text)
        except Exception:
            protocol = {}
        for field, item in protocol.items():
            # extract_protocol returns Field objects; taking str() of one records its repr,
            # which then fails every check and looks like a rejection.
            value = getattr(item, "value", item)
            for single in (value if isinstance(value, list) else [value]):
                found[field].append((str(single), 0))
        for hit in primer_hits(text):
            found["primers"].append((hit.name, 0))

        for field, values in list(found.items()):
            kept = []
            for value, position in values:
                if _valid(field, value):
                    kept.append((value, position))
                elif len(rejected_examples[field]) < 6:
                    rejected_examples[field].append(str(value)[:80])
            found[field] = kept
        for field, values in found.items():
            field_papers[field] += 1
            needle = str(values[0][0])[:40] if values else ""
            hit_position = text.lower().find(needle.lower()) if needle else -1
            label = section_of(spans, hit_position) if hit_position >= 0 else "unplaced"
            field_sections[field][label] += 1
            if hit_position >= 0 and in_table(text, hit_position):
                field_tables[field] += 1
            hits_per_field[field] += len(values)

    prevalence = {field: round(count / papers, 3) for field, count in field_papers.items()}
    placement = {field: {label: round(count / field_papers[field], 3)
                         for label, count in counter.items()}
                 for field, counter in field_sections.items() if field_papers[field]}
    report = {
        "papers": papers,
        "section_prevalence": {label: round(count / papers, 3)
                               for label, count in section_counts.items()},
        "field_prevalence": dict(sorted(prevalence.items(), key=lambda item: -item[1])),
        "field_placement": placement,
        "field_in_table_share": {field: round(count / field_papers[field], 3)
                                 for field, count in field_tables.items() if field_papers[field]},
        "hits_per_paper": {field: round(count / papers, 1)
                           for field, count in hits_per_field.items()},
        "rejected_examples": dict(rejected_examples),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({key: report[key] for key in
                      ("papers", "section_prevalence")}, indent=1))
    print("placement of the fields that matter:")
    for field in ("primers", "platform", "subregion", "subfragment", "read_length",
                  "extraction_kit", "polymerases", "replication"):
        if field in placement:
            print(f"  {field:18s} {placement[field]}")
    print("rejected examples:", json.dumps(dict(rejected_examples), indent=1)[:800])
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
