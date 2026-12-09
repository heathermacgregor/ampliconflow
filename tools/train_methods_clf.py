"""Train a lightweight sentence classifier for method facts, and measure it honestly.

Why a classifier at all: the rules are precise but blind to phrasing they have not seen, and
the model is flexible but expensive and unverifiable sentence by sentence. A hashed logistic
regression over sentence text plus a few structural features is cheap, deterministic, runs on
a CPU, and can rank sentences for the rules to confirm. It proposes; it does not decide.

Training data is silver: a sentence is positive for a field when a rule-extracted value for
that field appears inside it. That makes the labels reproducible, and it also means the
classifier learns the rules' blind spots only where the rules fired somewhere else. The
evaluation therefore splits by paper, never by sentence, and reports precision and recall at
a fixed threshold alongside the base rate, because a field present in 2 percent of sentences
looks impressive at 98 percent accuracy and is useless.

Usage:
    python tools/train_methods_clf.py --papers 300 --out tools/model/methods_clf.npz
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import zlib
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

FIELDS = ("extraction_kits", "platforms", "primers", "read_length", "polymerases",
          "library_prep_kits", "controls", "pcr_cycles", "region", "replication",
          "barcodes", "adapters")
BUCKETS = 1 << 18
TOKEN = re.compile(r"[A-Za-z][A-Za-z0-9_.+-]{1,}")
SENTENCE = re.compile(r"(?<=[.!?])\s+")


def sentence_spans(text: str) -> list[tuple[str, int]]:
    """Sentences with their offsets. A lookbehind split on its own yields the separators."""
    out, start = [], 0
    for match in SENTENCE.finditer(text):
        piece = text[start:match.start()].strip()
        if piece:
            out.append((piece, start))
        start = match.end()
    tail = text[start:].strip()
    if tail:
        out.append((tail, start))
    return out


def _bucket(token: str) -> int:
    """A stable hash. Python's str hash is salted per process, so a model trained in one
    process could never be used in another; crc32 is deterministic across runs and machines."""
    return zlib.crc32(token.encode("utf-8")) % BUCKETS


def tokens(text: str) -> list[str]:
    words = [word.lower() for word in TOKEN.findall(text)]
    grams = [f"{a}_{b}" for a, b in zip(words, words[1:], strict=False)]
    return words + grams


def features(sentence: str, section: str, position: float, in_table: bool) -> list[int]:
    buckets = [_bucket(token) for token in tokens(sentence)]
    structural = [f"sec={section}", f"pos={int(position * 10)}"]
    if in_table:
        structural.append("table")
    if re.search(r"\d", sentence):
        structural.append("digit")
    if re.search(r"(?i)\b(kit|primer|platform|sequenc|extract|pcr)\b", sentence):
        structural.append("methodword")
    return buckets + [_bucket(item) for item in structural]


def _sentences_with(value: str, sentences: list[tuple[str, int]], text: str) -> str | None:
    """The sentence a value was read from, for label attachment."""
    needle = str(value).strip().lower()
    if not needle:
        return None
    for sentence, _offset in sentences:
        if needle in sentence.lower():
            return sentence
    index = text.lower().find(needle)
    if index < 0:
        return None
    start = max(0, index - 200)
    return " ".join(text[start:index + 250].split())


def build(papers: int, corpus: Path, labels: str = "rules") -> list[dict]:
    from methods_layout import in_table, section_of, sections

    from ampliconflow.enrich.paper_rules import clean, rule_fields
    from ampliconflow.enrich.primer_text import primer_hits
    from ampliconflow.enrich.protocols import extract_protocol

    index = corpus / "index.tsv"
    names = []
    for line in index.read_text().splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) >= 4 and parts[2] == "ok":
            names.append(parts[3])
    names = names[:papers]

    rows = []
    for name in names:
        path = corpus / name
        if not path.exists():
            continue
        text = path.read_text(errors="replace")
        if len(text) < 4000:
            continue
        cleaned = clean(text)
        # Sections must be found in the same string the offsets come from. Computing them on
        # the original text put every cleaned offset inside the last span, which was the
        # reference list, and the filter then discarded every sentence in every paper.
        spans = sections(cleaned)
        # Values found by the rules, with the sentence each one came from.
        found: dict[str, list[str]] = defaultdict(list)
        for field, (value, _sentence) in rule_fields(cleaned).items():
            found[field].append(str(value))
        for field, item in extract_protocol(text).items():
            value = getattr(item, "value", item)
            for single in (value if isinstance(value, list) else [value]):
                found[field].append(str(single))
        for hit in primer_hits(text):
            found["primers"].append(hit.name)

        # Hybrid labels: the model's verified values are added to the rules'. Each value is
        # attached to the sentence that contains it, so the label is still a sentence and the
        # classifier learns to find that sentence, not the model's phrasing.
        if labels == "hybrid":
            import paper_facts as pf

            merged = pf.merge(text, passes=1, use_llm=True)
            for field, entry in merged["fields"].items():
                for value in entry["values"]:
                    found[field].append(str(value))

        sentences = sentence_spans(cleaned)
        for sentence, offset in sentences:
            if len(sentence) < 25:
                continue
            section = section_of(spans, offset)
            if section not in ("methods", "results", "supplement", "unplaced", "abstract"):
                continue
            labels = [field for field in FIELDS
                      if any(value and value.lower() in sentence.lower()
                             for value in found.get(field, []))]
            rows.append({"paper": name, "sentence": sentence, "section": section,
                         "position": offset / max(len(cleaned), 1),
                         "table": in_table(text, offset), "labels": labels})
    return rows


def train(rows: list[dict], field: str, epochs: int = 12, lr: float = 0.2) -> dict:
    positive = [row for row in rows if field in row["labels"]]
    negative = [row for row in rows if field not in row["labels"]]
    if len(positive) < 10:
        return {}
    rng = np.random.default_rng(17)
    negatives = negative if len(negative) < len(positive) * 6 else \
        list(rng.choice(negative, len(positive) * 6, replace=False))
    sample = positive + negatives
    weights = np.zeros(BUCKETS, dtype=np.float32)
    bias = 0.0
    for _ in range(epochs):
        rng.shuffle(sample)
        for row in sample:
            indices = features(row["sentence"], row["section"], row["position"], row["table"])
            score = bias + float(weights[indices].sum())
            prediction = 1.0 / (1.0 + np.exp(-np.clip(score, -30, 30)))
            error = prediction - (1.0 if field in row["labels"] else 0.0)
            # L2 keeps the hashed space from memorising one paper's wording.
            weights[indices] -= lr * (error / len(indices) + 1e-6 * weights[indices])
            bias -= lr * error
    return {"weights": weights, "bias": bias, "positives": len(positive),
            "negatives": len(negatives)}


def evaluate(rows: list[dict], field: str, model: dict) -> dict:
    weights, bias = model["weights"], model["bias"]
    scored = []
    for row in rows:
        indices = features(row["sentence"], row["section"], row["position"], row["table"])
        score = bias + float(weights[indices].sum())
        scored.append((1.0 / (1.0 + np.exp(-np.clip(score, -30, 30))), field in row["labels"]))
    scored.sort(reverse=True)
    tp = sum(1 for score, label in scored if score >= 0.5 and label)
    fp = sum(1 for score, label in scored if score >= 0.5 and not label)
    fn = sum(1 for score, label in scored if score < 0.5 and label)
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    base = sum(1 for _score, label in scored if label) / max(len(scored), 1)
    return {"precision": round(precision, 3), "recall": round(recall, 3),
            "base_rate": round(base, 4), "scored": len(scored)}


def calibrate(rows: list[dict], field: str, model: dict) -> float:
    """The threshold where precision reaches 0.8, or 0.9 if it never does.

    A single threshold for every field is how a rare field gets flooded: replication is a
    common sentence type and its scores sit high, so one cut chosen for kits over-fires there.
    """
    weights, bias = model["weights"], model["bias"]
    scored = []
    for row in rows:
        indices = features(row["sentence"], row["section"], row["position"], row["table"])
        logit = bias + float(weights[indices].sum())
        scored.append((1.0 / (1.0 + np.exp(-np.clip(logit, -30, 30))),
                       1.0 if field in row["labels"] else 0.0))
    best = 0.9
    for threshold in (0.5, 0.6, 0.7, 0.8, 0.9):
        tp = sum(1 for score, label in scored if score >= threshold and label)
        fp = sum(1 for score, label in scored if score >= threshold and not label)
        precision = tp / (tp + fp) if tp + fp else 0.0
        if precision >= 0.8:
            best = threshold
    return best


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--papers", type=int, default=200)
    parser.add_argument("--labels", choices=("rules", "hybrid"), default="rules",
                        help="hybrid adds the model's verified values to the rule labels")
    parser.add_argument("--corpus", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/papers_text"))
    parser.add_argument("--out", type=Path, default=Path("tools/model/methods_clf.npz"))
    parser.add_argument("--report", type=Path, default=Path("tools/model/methods_clf.json"))
    args = parser.parse_args()

    rows = build(args.papers, args.corpus, labels=args.labels)
    names = sorted({row["paper"] for row in rows})
    split = int(len(names) * 0.75)
    train_papers, test_papers = set(names[:split]), set(names[split:])
    train_rows = [row for row in rows if row["paper"] in train_papers]
    test_rows = [row for row in rows if row["paper"] in test_papers]
    print(f"papers {len(names)} (train {len(train_papers)} test {len(test_papers)}), "
          f"sentences {len(rows)}")

    models, report = {}, {}
    for field in FIELDS:
        model = train(train_rows, field)
        if not model:
            continue
        models[field] = model
        report[field] = evaluate(test_rows, field, model)
        print(f"  {field:20s} P {report[field]['precision']:.2f} R {report[field]['recall']:.2f} "
              f"(base {report[field]['base_rate']:.3f})")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    payload = {}
    thresholds = {}
    for field, model in models.items():
        payload[f"w_{field}"] = model["weights"]
        payload[f"b_{field}"] = np.array([model["bias"]])
        thresholds[field] = calibrate(train_rows, field, model)
    payload["thresholds"] = np.array([thresholds[field] for field in models], dtype=float)
    payload["fields"] = np.array(list(models), dtype=object)
    np.savez_compressed(args.out, **payload)
    report["_thresholds"] = thresholds
    report["_meta"] = {"papers": len(names), "sentences": len(rows), "buckets": BUCKETS,
                       "split": "by paper, 75/25", "labels": args.labels}
    args.report.write_text(json.dumps(report, indent=1) + "\n")
    print(f"wrote {args.out} and {args.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
