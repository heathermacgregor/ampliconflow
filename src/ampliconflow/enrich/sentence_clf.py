"""Score method sentences with the trained classifier, as a recall booster.

The classifier learned which sentences in this corpus carry a method fact. It is used here
for one job: find sentences the rules skipped, so the rules can be run over them again. The
classifier never supplies a value. A sentence it ranks highly is re-scanned by the same field
patterns, and the value that comes out still has to sit inside the sentence. If the patterns
find nothing, nothing is added, which is the correct outcome for a sentence that merely looks
like a method sentence.

That keeps the audit trail: every accepted value still has a sentence, and the classifier only
decided where to look.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

MODEL = Path(__file__).resolve().parents[3] / "tools" / "model" / "methods_clf.npz"
BUCKETS = 1 << 18
TOKEN = re.compile(r"[A-Za-z][A-Za-z0-9_.+-]{1,}")
SENTENCE = re.compile(r"(?<=[.!?])\s+")


def _tokens(text: str) -> list[str]:
    words = [word.lower() for word in TOKEN.findall(text)]
    return words + [f"{a}_{b}" for a, b in zip(words, words[1:], strict=False)]


def _features(sentence: str, section: str, position: float, table: bool) -> list[int]:
    buckets = [hash(token) % BUCKETS for token in _tokens(sentence)]
    structural = [f"sec={section}", f"pos={int(position * 10)}"]
    if table:
        structural.append("table")
    if re.search(r"\d", sentence):
        structural.append("digit")
    if re.search(r"(?i)\b(kit|primer|platform|sequenc|extract|pcr)\b", sentence):
        structural.append("methodword")
    return buckets + [hash(item) % BUCKETS for item in structural]


def load(path: Path | None = None) -> dict | None:
    target = path or MODEL
    if not target.exists():
        return None
    data = np.load(target, allow_pickle=True)
    fields = [str(name) for name in data["fields"]]
    return {field: data[f"w_{field}"] for field in fields}


def score_sentences(text: str, sections, *, model: dict | None = None,
                    threshold: float = 0.8) -> list[dict]:
    """Sentences ranked as likely carriers of a field, with their scores."""
    model = model if model is not None else load()
    if not model:
        return []
    from .paper_rules import clean

    cleaned = clean(text)
    found = []
    for match in SENTENCE.finditer(cleaned):
        sentence = cleaned[match.start(): match.end()].strip()
        if len(sentence) < 30:
            continue
        section = "unplaced"
        for span in sections:
            if span["start"] <= match.start() < span["end"]:
                section = span["label"]
                break
        features = _features(sentence, section, match.start() / max(len(cleaned), 1), False)
        for field, weights in model.items():
            logit = float(weights[features].sum())
            probability = 1.0 / (1.0 + np.exp(-np.clip(logit, -30, 30)))
            if probability >= threshold:
                found.append({"field": field, "sentence": sentence,
                              "score": round(probability, 3), "section": section})
                break
    found.sort(key=lambda item: -item["score"])
    return found


def propose(text: str, sections, *, threshold: float = 0.8) -> dict[str, list[str]]:
    """Candidate sentences per field, for the rules to re-scan."""
    out: dict[str, list[str]] = {}
    for item in score_sentences(text, sections, threshold=threshold):
        out.setdefault(item["field"], []).append(item["sentence"])
    return out
