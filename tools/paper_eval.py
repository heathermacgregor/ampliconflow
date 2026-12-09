"""Score the paper extractor against hand-labelled papers, field by field.

A single accuracy number hides the thing that matters: design classification is a different
problem from finding a kit name, and an average of the two tells you nothing about either.
This reads a gold TSV (paper, field, value), runs the extractor over the same papers, and
reports precision, recall and F1 per field, with the misses listed so they can be read.

The matching is deliberately lenient about form and strict about content: case, trademark
marks, dash style and a trailing "kit" or "region" are ignored, because those are the same
value written twice; a different number in a primer name is a different value.

Gold rows are added by hand. Silver rows from the verified records can seed a larger set,
but a score is only reported on rows a human has confirmed.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def _norm(value: str) -> str:
    text = str(value).lower().strip()
    for dash in ("\u2010", "\u2011", "\u2012", "\u2013", "\u2014", "\u2212"):
        text = text.replace(dash, "-")
    for mark in ("\u00ae", "\u2122"):
        text = text.replace(mark, "")
    text = re.sub(r"\b(kit|region|platform|instrument)\b", " ", text)
    return re.sub(r"[^a-z0-9+]+", " ", text).strip()


def _core(value: str) -> str | None:
    match = re.search(r"\b(\d{2,4})\s*([fr])\b", _norm(value))
    return f"{match.group(1)}{match.group(2)}" if match else None


def _match(predicted: str, gold: str) -> bool:
    left, right = _norm(predicted), _norm(gold)
    if not left or not right:
        return False
    if left == right or left in right or right in left:
        return True
    # U341F and 341F are the same primer written with and without a vendor prefix.
    left_core, right_core = _core(predicted), _core(gold)
    return bool(left_core and right_core and left_core == right_core)


def score(gold: dict[str, dict[str, set[str]]], predicted: dict[str, dict[str, set[str]]]) -> dict:
    report = {}
    fields = sorted({field for rows in gold.values() for field in rows})
    for field in fields:
        tp = fp = fn = 0
        misses, false_positives = [], []
        for paper, rows in gold.items():
            wanted = rows.get(field) or set()
            found = (predicted.get(paper) or {}).get(field) or set()
            for value in found:
                if any(_match(value, expected) for expected in wanted):
                    tp += 1
                else:
                    fp += 1
                    false_positives.append(f"{paper}: {value}")
            for expected in wanted:
                if not any(_match(value, expected) for value in found):
                    fn += 1
                    misses.append(f"{paper}: {expected}")
        precision = tp / (tp + fp) if tp + fp else 0.0
        recall = tp / (tp + fn) if tp + fn else 0.0
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        report[field] = {
            "papers": sum(1 for rows in gold.values() if field in rows),
            "precision": round(precision, 3), "recall": round(recall, 3),
            "f1": round(f1, 3), "misses": misses[:10], "false_positives": false_positives[:10],
        }
    return report


def load_gold(path: Path) -> dict[str, dict[str, set[str]]]:
    gold: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        paper, field, value = parts[0].strip(), parts[1].strip(), parts[2].strip()
        if paper == "paper":
            continue
        gold[paper][field].add(value)
    return {paper: dict(rows) for paper, rows in gold.items()}


def _paper_text(paper: str, corpus: Path) -> tuple[Path | None, Path | None]:
    """The paper's text: the release copy first, then the converted corpus.

    Scoring against the corpus alone made every release-only paper look like a total miss,
    which measured the harness, not the extractor.
    """
    releases = Path("/home/macgregor/.openclaw/workspace/metal16s_releases")
    for release in releases.glob(f"{paper}-*"):
        candidate = release / "metadata" / "raw" / paper / "fulltext_oa.txt"
        if candidate.exists():
            return candidate, release
    return None, None


def run_extractor(papers: list[str], *, use_llm: bool) -> dict[str, dict[str, set[str]]]:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import paper_facts as pf

    out: dict[str, dict[str, set[str]]] = {}
    corpus = Path("/home/macgregor/.openclaw/workspace/papers_text")
    for paper in papers:
        local, release = _paper_text(paper, corpus)
        main = local or pf.find_main_text(paper, corpus)
        if main is None:
            print(f"no text for {paper}", file=sys.stderr)
            continue
        text = pf._strip_front_matter(main.read_text(errors="replace"))
        si_paths = pf.find_si(release, paper, corpus) if release else []
        si_text = pf.read_si(si_paths)
        merged = pf.merge(text, passes=1, use_llm=use_llm, extra_text=si_text)
        rows: dict[str, set[str]] = {}
        for field, entry in merged["fields"].items():
            rows[field] = {str(value) for value in entry["values"]}
        rows["findings"] = {item["claim"] for item in merged.get("findings", [])}
        out[paper] = rows
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gold", type=Path, help="TSV: paper<TAB>field<TAB>value")
    parser.add_argument("--no-llm", action="store_true", help="score the rules alone")
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    gold = load_gold(args.gold)
    predicted = run_extractor(sorted(gold), use_llm=not args.no_llm)
    report = score(gold, predicted)
    for field, row in report.items():
        print(f"{field:22s} P {row['precision']:.2f} R {row['recall']:.2f} "
              f"F1 {row['f1']:.2f}  ({row['papers']} paper(s))")
        for miss in row["misses"][:3]:
            print(f"    missed {miss}")
        for extra in row["false_positives"][:3]:
            print(f"    extra  {extra}")
    if args.out:
        args.out.write_text(json.dumps(report, indent=1) + "\n")
        print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
