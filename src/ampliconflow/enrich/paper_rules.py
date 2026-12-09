"""Paper facts that can be read without a model.

Everything here is a rule over the text: a vocabulary of study designs, a vocabulary of
manipulations, and a sentence-level reader for results that state a direction. The model is
still useful for what a rule cannot phrase, but it should not be the first resort, because a
rule can be read, tested and re-run, and a model answer cannot.

Each function returns values with the sentence that supports them, in the same shape the
extraction record uses, so the model and the rules can be merged without a special case.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

# Designs, with the words a paper actually uses. The most specific match wins: "mesocosm"
# beats "experiment" because a mesocosm is an experiment with a known scale.
DESIGNS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("mesocosm", ("mesocosm", "mesocosms")),
    ("microcosm", ("microcosm", "microcosms")),
    ("greenhouse", ("greenhouse", "glasshouse", "growth chamber")),
    ("laboratory incubation", ("incubat", "laboratory incubation", "lab incubation")),
    ("field experiment", ("field experiment", "field trial", "plot experiment", "rainout shelter",
                          "manipulative experiment", "transplant experiment", "common garden")),
    ("time series", ("time series", "longitudinal", "repeated sampling", "over time")),
    ("survey", ("survey", "observational study", "observational")),
)
MANIPULATIONS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("drought", ("drought", "rainout shelter", "reduced precipitation", "water limitation")),
    ("warming", ("warming", "heated", "infrared heater", "temperature increase")),
    ("nitrogen addition", ("nitrogen addition", "n addition", "nitrogen fertilization",
                           "n fertilization", "urea")),
    ("phosphorus addition", ("phosphorus addition", "p addition", "phosphate addition")),
    ("metal contamination", ("metal contamination", "heavy metal", "cd spiking", "cu spiking",
                             "zn spiking", "soil spiking")),
    ("salinity", ("salinity", "salt addition", "saline")),
    ("elevated CO2", ("elevated co2", "co2 enrichment", "free-air co2")),
    ("land-use change", ("land use change", "land-use", "conversion to", "deforestation")),
    ("tillage", ("tillage", "no-till", "conventional tillage", "plough")),
)
DIRECTION = (
    ("decrease", ("decreas", "reduc", "lower", "declin", "diminish", "suppress")),
    ("increase", ("increas", "higher", "elevat", "enhanc", "greater", "stimulat")),
    ("no change", ("no significant", "did not differ", "unchanged", "no difference",
                   "not significantly")),
)
EXPERIMENT_VERBS = ("treatment", "plot", "we applied", "was applied", "imposed",
                    "simulated", "amended", "fertilized", "added to", "established",
                    "manipulat")
SENTENCE = re.compile(r"(?<=[.!?])\s+")
RESULTS_HEADING = re.compile(r"(?i)\bresults\b")


@dataclass(frozen=True)
class Sentence:
    text: str
    position: int


def clean(text: str) -> str:
    """Undo the damage a PDF conversion does: hyphen breaks and numbers inside prose."""
    text = re.sub(r"(\w)-\s*\n\s*(\w)", r"\1\2", text)
    text = re.sub(r"\s+", " ", text)
    return re.sub(r"\s\d{1,4}\s", " ", text).strip()


def sentences(text: str) -> list[Sentence]:
    """Sentences with their position, so a value can point at where it came from."""
    out, start = [], 0
    for match in SENTENCE.finditer(text):
        out.append(Sentence(text[start:match.end()].strip(), start))
        start = match.end()
    if start < len(text):
        out.append(Sentence(text[start:].strip(), start))
    return [sentence for sentence in out if len(sentence.text) > 30]


def results_region(text: str) -> tuple[int, int]:
    """The span where findings live: results to discussion, or the middle of the paper."""
    match = RESULTS_HEADING.search(text)
    if not match:
        return len(text) // 3, len(text)
    # Start at the heading itself: a sentence that begins with "Results" is a result.
    start = match.start()
    end = len(text)
    for heading in ("Discussion", "References", "Conclusion"):
        found = re.search(rf"\b{heading}\b", text[start:])
        if found:
            end = start + found.start()
            break
    return start, end


def classify_study(text: str) -> dict:
    """The design the paper describes, chosen by the weight of its own words.

    Counting rather than first-match: a paper that mentions a mesocosm in passing should not
    be classified as one when it describes a field trial twenty times.
    """
    cleaned = clean(text)
    scores: dict[str, int] = {}
    evidence: dict[str, str] = {}
    for label, cues in DESIGNS:
        score = 0
        for sentence in sentences(cleaned):
            lowered = sentence.text.lower()
            if any(cue in lowered for cue in cues):
                score += 1
                evidence.setdefault(label, sentence.text)
        if score:
            scores[label] = score
    if not scores:
        return {}
    best = max(scores, key=lambda label: scores[label])
    return {best: evidence[best]}


def manipulations(text: str) -> dict:
    """What was experimentally changed, from a vocabulary, with the sentence."""
    cleaned = clean(text)
    found = {}
    for label, cues in MANIPULATIONS:
        hits = [sentence.text for sentence in sentences(cleaned)
                if any(cue in sentence.text.lower() for cue in cues)
                and any(verb in sentence.text.lower() for verb in EXPERIMENT_VERBS)]
        # One passing mention in an introduction is not a manipulation this study ran.
        if len(hits) >= 2:
            found[label] = hits[0]
    return found


def findings(text: str, *, limit: int = 25) -> list[dict]:
    """Result sentences that state a direction, kept with the sentence.

    A sentence qualifies when it lies in the results region, names a measured thing and a
    direction word. That is a rule, so the same paper gives the same list every time; whether
    a particular sentence is a finding is still a reading decision, which is why the sentence
    travels with it.
    """
    cleaned = clean(text)
    start, end = results_region(cleaned)
    out = []
    for sentence in sentences(cleaned):
        if not (start <= sentence.position <= end):
            continue
        lowered = sentence.text.lower()
        direction = next((name for name, cues in DIRECTION
                          if any(cue in lowered for cue in cues)), None)
        if not direction:
            continue
        if re.search(r"(?i)https?://|\bdoi\b|^\s*[;,]|figure \d|table \d", lowered):
            continue
        if not re.search(r"(?i)\b(soil|community|diversity|richness|abundance|biomass|"
                         r"respiration|fung|bacter|microb|ph|nitrogen|carbon|enzyme|"
                         r"community|taxa|genus|phylum|otu|asv)", lowered):
            continue
        out.append({"claim": sentence.text.strip(), "sentence": sentence.text.strip(),
                    "direction": direction})
        if len(out) >= limit:
            break
    return out


def facts(text: str) -> dict:
    """Everything the rules can say, in the record shape the extractor uses."""
    study = classify_study(text)
    changes = manipulations(text)
    return {
        "study_type": ({list(study)[0]: study[list(study)[0]]} if study else {}),
        "design_evidence": study,
        "manipulations": changes,
        "findings": findings(text),
    }
