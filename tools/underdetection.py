"""Are we missing fields that a paper actually reports?

Precision is easy to check: a wrong value can be looked at. Recall is the hard direction,
because there is no list of what a paper should have contained. This estimates it with a
loose cue: a pattern broad enough to catch almost any mention, paired with the strict
extractor. When the cue fires and the extractor found nothing, that is a candidate miss, and
the sentence around the cue is printed so the miss can be judged rather than counted.

It is an upper bound on under-detection, not a measurement of it: a loose cue can fire on a
sentence that reports nothing extractable ("primers were as published elsewhere").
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

CUES: dict[str, tuple[str, ...]] = {
    "extraction_kits": ("extraction kit", "dna extraction", "powersoil", "dneasy", "zymo",
                        "nucleospin", "fastdna", "phenol"),
    "platforms": ("miseq", "miniseq", "nextseq", "novaseq", "hiseq", "iseq", "pacbio",
                  "sequel", "minion", "nanopore", "ion torrent", "454"),
    "primers": ("515f", "806r", "341f", "338f", "27f", "1492r", "its1", "its2", "its4",
                "primer"),
    "read_length": ("bp", "paired-end", "single-end", "pe2", "pe3", "cycle"),
    "pcr_cycles": ("cycles", "denaturation", "annealing"),
    "polymerases": ("polymerase", "taq", "q5", "phusion", "kapa", "hotstart", "master mix"),
    "library_prep_kits": ("library prep", "nextera", "truseq", "kapa hyper", "accel"),
    "region": ("v3-v4", "v4", "v1-v2", "v5-v6", "v6-v8", "its1", "its2", "16s rrna gene"),
    "replication": ("replicate", "n =", "triplicate", "quadruplicate", "biological replicate"),
    "controls": ("blank", "negative control", "positive control", "mock community", "no-template"),
}
SENTENCE = re.compile(r"(?<=[.!?])\s+")


def cue_sentence(text: str, cues: tuple[str, ...]) -> str | None:
    lowered = text.lower()
    for cue in cues:
        index = lowered.find(cue)
        if index < 0:
            continue
        start = max(0, index - 160)
        end = min(len(text), index + 240)
        return " ".join(text[start:end].split())
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/papers_text"))
    parser.add_argument("--limit", type=int, default=120)
    parser.add_argument("--out", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/tmp/underdetection.json"))
    args = parser.parse_args()

    import paper_facts as pf

    index = args.corpus / "index.tsv"
    rows = []
    if index.exists():
        for line in index.read_text().splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 4 and parts[2] == "ok":
                rows.append(parts[3])
    rows = rows[: args.limit]

    papers = 0
    cue_fired: Counter = Counter()
    missed: Counter = Counter()
    examples: dict[str, list[str]] = defaultdict(list)

    for name in rows:
        path = args.corpus / name
        if not path.exists():
            continue
        text = path.read_text(errors="replace")
        if len(text) < 4000:
            continue
        papers += 1
        merged = pf.merge(text, passes=1, use_llm=False)
        found = {field for field, entry in merged["fields"].items() if entry["values"]}
        for field, cues in CUES.items():
            sentence = cue_sentence(text, cues)
            if not sentence:
                continue
            cue_fired[field] += 1
            if field not in found:
                missed[field] += 1
                if len(examples[field]) < 5:
                    examples[field].append(f"{name}: {sentence[:220]}")

    report = {
        "papers": papers,
        "cue_fired": dict(cue_fired),
        "missed": dict(missed),
        "underdetection_rate": {field: round(missed[field] / cue_fired[field], 3)
                                for field in cue_fired},
        "examples": dict(examples),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=1) + "\n")
    print(f"papers {papers}")
    for field in sorted(cue_fired, key=lambda name: -missed[name] / max(cue_fired[name], 1)):
        rate = missed[field] / max(cue_fired[field], 1)
        print(f"  {field:20s} cue {cue_fired[field]:3d} missed {missed[field]:3d} ({rate:.0%})")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
