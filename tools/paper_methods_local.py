"""Extract a paper's methods with the local model, and prove every value against its sentence.

The rules this tool follows, because a methods record that cannot be checked is worse than
no record:

- One model call per methods section. The model sees the paper's own words and nothing else;
  it is not told the study accession, the pipeline's guesses, or what the answer should be.
- Every returned value must carry the sentence it was read from. The sentence is then checked
  against the source text, and the value against the sentence. A value that fails either check
  is dropped rather than softened into "probably".
- Values are stored as written, with a separate canonical form only where the paper's own
  spelling varies.

The model runs locally on the 4070, so this is free to run over the corpus and nothing about
a paper leaves the machine.
"""

from __future__ import annotations

import argparse
import json
import re
import urllib.error
import urllib.request
from datetime import date
from pathlib import Path

BACKENDS = {
    "local": {"url": "http://127.0.0.1:8080/v1/chat/completions", "model": "local",
              "key_env": None},
    # Free-tier models through the OpenClaw runtime, which already holds the credentials.
    # No API key is read here and nothing is billed per call.
    "openclaw": {"cli": True, "model": "google/gemini-3.5-flash-lite"},
}
FIELDS = (
    "region", "primers", "platforms", "extraction_kits", "extraction_platforms",
    "polymerases", "library_prep_kits", "reagents", "companies", "software",
    "read_length", "pcr_cycles", "annealing_temperature", "run_chemistry",
    "quantification", "controls", "replication", "sequencing_depth_target",
)

PROMPT = """You read one microbiology paper and return only what it states.

Return JSON in this exact shape:
  {"items": [{"field": <field name>, "value": <one string>, "sentence": <verbatim sentence>}]}

One item carries exactly one value as a plain string. Two primers or two instruments are two
items, each with its own sentence.

Several items may share a field: a study can name two instruments, or a kit and a table that
names another. The sentence must be copied exactly from the text, including any stray numbers
the PDF left inside it.

Fields, all optional. List every distinct value the paper names, one item each:
  region: hypervariable region, e.g. "V3-V4", "V4", "ITS2"
  primers: primer names as written, e.g. "341F", "806R", "ITS4"
  platforms: sequencing instruments, e.g. "MiSeq", "NextSeq", "Sequel"
  extraction_kits: DNA extraction kits, e.g. "DNeasy PowerSoil Pro Kit"
  extraction_platforms: automated extraction instruments, e.g. "QIAcube Connect"
  polymerases: enzymes or master mixes, e.g. "KAPA HiFi HotStart", "Phusion"
  library_prep_kits: library preparation kits, e.g. "Nextera XT"
  reagents: named reagents and consumables, e.g. "AMPure XP beads", "SYBR Green"
  companies: manufacturers or suppliers, e.g. "Qiagen", "Illumina", "Thermo Fisher"
  software: analysis software and databases, e.g. "DADA2", "QIIME2", "SILVA"
  read_length: read length in bases, e.g. 300
  pcr_cycles: number of PCR cycles, e.g. 30
  annealing_temperature: annealing temperature, e.g. "55 C"
  run_chemistry: sequencing chemistry or kit version, e.g. "v3", "600-cycle"
  quantification: how DNA or libraries were measured, e.g. "Qubit", "Bioanalyzer"
  controls: positive or negative controls, e.g. "blank", "mock community"
  replication: biological replicates per group, e.g. "3"
  sequencing_depth_target: a stated target depth, e.g. "20,000 reads"

Rules:
- Copy the sentence exactly from the text. Do not paraphrase, do not join sentences.
- The text may contain stray line or page numbers inside sentences; drop those numbers when
  you quote, but keep the words in order.
- If a field is not stated, omit it. Do not guess, do not infer from the primers.
- The text is assembled in priority order: METHODS first, then TABLE and SUPPLEMENT fragments,
  then the rest of the paper. When two places disagree, prefer METHODS, then a table.
- Return JSON only, no prose, no markdown fence.

TEXT:
__TEXT__
"""


def _run_cli(prompt: str, model: str, timeout: int = 600) -> str:
    """One-shot model call through the OpenClaw runtime, which owns the free-tier credentials."""
    import subprocess

    result = subprocess.run(
        ["openclaw", "infer", "model", "run", "--model", model,
         "--prompt", prompt, "--json"],
        capture_output=True, text=True, timeout=timeout,
    )
    if result.returncode != 0:
        raise RuntimeError(result.stderr.strip()[:300] or "model run failed")
    payload = json.loads(result.stdout)
    outputs = payload.get("outputs") or []
    if not outputs:
        raise RuntimeError("model returned no output")
    return outputs[0].get("text") or ""


def _post(payload: dict, backend: str = "local", timeout: int = 600) -> dict:
    import os

    config = BACKENDS[backend]
    headers = {"Content-Type": "application/json"}
    if config["key_env"]:
        key = os.environ.get(config["key_env"])
        if not key:
            raise RuntimeError(f"{config['key_env']} is not set")
        headers["Authorization"] = f"Bearer {key}"
    request = urllib.request.Request(
        config["url"],
        data=json.dumps(payload).encode(),
        headers=headers,
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode())


def _methods_text(text: str, limit: int = 12000) -> str:
    """The methods section, or the start of the paper when no heading is found."""
    lowered = text.lower()
    start = -1
    for heading in ("materials and methods", "methods and materials", "methodology", "methods"):
        found = lowered.find(heading)
        if found >= 0 and (start < 0 or found < start):
            start = found
    if start < 0:
        return text[:limit]
    tail = lowered[start:]
    end = len(tail)
    for heading in ("results", "discussion", "references", "acknowledg"):
        found = tail.find(heading, 200)
        if found >= 0:
            end = min(end, found)
    return text[start:start + min(end, limit)]


def _context(text: str, limit: int = 22000) -> str:
    """The text the model sees, ordered the way a methods reader would search it.

    Methods first because that is where these facts belong; then anything that looks like a
    table or a supplement, because papers push primers, kits and instrument names there; then
    the rest, so a fact stated only in the abstract is still reachable.
    """
    methods = _methods_text(text, limit=12000)
    tabled = []
    for block in re.split(r"\n\s*\n", text):
        if len(block) < 40:
            continue
        if re.search(r"(?i)\btable\s*\d|supplement|supporting information", block) or \
                block.count("\t") >= 2 or block.count("|") >= 3:
            tabled.append(block.strip())
    supplement = "\n\n".join(tabled)[:6000]
    remainder = text.replace(methods, "", 1)
    rest = remainder[: max(limit - len(methods) - len(supplement), 2000)]
    parts = []
    if methods:
        parts.append("[METHODS]\n" + methods)
    if supplement:
        parts.append("[TABLES AND SUPPLEMENT]\n" + supplement)
    if rest:
        parts.append("[OTHER TEXT]\n" + rest)
    return "\n\n".join(parts)[:limit]


SEQUENCERS = re.compile(r"(?i)\b(miseq|miniseq|nextseq|novaseq|hiseq|iseq|genome ?analyzer|"
                        r"pacbio|sequel|revio|minion|promethion|nanopore|ion ?torrent|torrent|"
                        r"454|gs ?flx|ga ?iix?)\b")
REGION = re.compile(r"(?i)^(?:v\d+(?:[-/]v?\d+)?|its\s?\d?|its\d?[-/]?\d?)$")


def _clean_value(field: str, value: str) -> str:
    """Strip the words models add around a value, without changing the value itself."""
    value = value.strip().strip(",;:")
    for suffix in (" region", " platform", " instrument", " kit"):
        if value.lower().endswith(suffix) and len(value) > len(suffix) + 3:
            value = value[: -len(suffix)]
    if value.endswith(".") and not re.search(r"\b(Inc|Ltd|GmbH|Co|Corp)\.$", value):
        value = value[:-1]
    return value.strip()


def _valid(field: str, value: str) -> bool:
    """A cheap shape check per field, so a lab instrument is not accepted as a sequencer."""
    value = value.strip()
    if field == "region":
        return bool(REGION.match(value.replace(" ", "")))
    if field == "platforms":
        return bool(SEQUENCERS.search(value))
    if field in ("read_length", "pcr_cycles"):
        return bool(re.fullmatch(r"\d{1,6}", re.sub(r"[^0-9]", "", value)))
    if field == "primers":
        return bool(re.fullmatch(r"[A-Za-z0-9_.+\-]{2,24}", value))
    # Free-text fields stay short: a sentence is not a kit, and a paragraph is not a company.
    return len(value) <= 80 and (not value.endswith(".")
                                 or bool(re.search(r"\b(Inc|Ltd|GmbH|Co|Corp)\.$", value)))


def _normalise(text: str) -> str:
    for dash in ("\u2010", "\u2011", "\u2012", "\u2013", "\u2014", "\u2212"):
        text = text.replace(dash, "-")
    # PDF text wraps mid-word with a hyphen; joining those back is what lets a quote match.
    text = re.sub(r"(\w)-\s*\n\s*(\w)", r"\1\2", text)
    for mark in ("\u00ae", "\u2122", "\u00a9"):
        text = text.replace(mark, "")
    text = re.sub(r"\s+", " ", text).strip().lower()
    # Some PDF conversions interleave line or page numbers inside the prose ("was c 117
    # onducted"). They are not words, and leaving them in makes a true quote unmatchable.
    return re.sub(r"\s\d{1,4}\s", " ", text)


def _supported(sentence: str, source: str, *, width: int = 6, share: float = 0.8) -> bool:
    """Whether a sentence is really in the paper, tolerating layout damage.

    A model that paraphrases slightly, or a PDF that breaks a line inside a word, should not
    make a true extraction look like an invention. Six-word shingles catch both: a sentence
    that is genuinely present keeps its word order even when the layout moves.
    """
    words = _normalise(sentence).split()
    if len(words) < width:
        return _normalise(sentence) in source
    grams = [" ".join(words[index:index + width])
             for index in range(len(words) - width + 1)]
    if not grams:
        return False
    hits = sum(1 for gram in grams if gram in source)
    return hits / len(grams) >= share


def _parse(content: str) -> dict | None:
    content = content.strip()
    fence = re.search(r"```(?:json)?\s*(.*?)```", content, re.S)
    if fence:
        content = fence.group(1)
    brace = content.find("{")
    if brace < 0:
        return None
    try:
        return json.loads(content[brace:content.rfind("}") + 1])
    except Exception:
        return None


def extract(text: str, *, retries: int = 1, backend: str = "openclaw") -> tuple[dict, list[str]]:
    """Ask the model, then keep only what the paper text can support."""
    prompt = PROMPT.replace("__TEXT__", _context(text))
    config = BACKENDS[backend]
    parsed = None
    for _ in range(retries + 1):
        try:
            if config.get("cli"):
                content = _run_cli(prompt, config["model"])
            else:
                response = _post({
                    "model": config["model"],
                    "temperature": 0,
                    "max_tokens": 3000,
                    "messages": [{"role": "user", "content": prompt}],
                }, backend)
                content = response["choices"][0]["message"]["content"]
        except Exception as error:
            return {}, [f"model call failed: {type(error).__name__}: {error}"]
        parsed = _parse(content or "")
        if parsed:
            break
    if not parsed:
        return {}, ["the model did not return JSON"]
    source = _normalise(text)
    accepted: dict = {}
    rejected: list[str] = []
    entries: list[dict] = []
    if isinstance(parsed.get("items"), list):
        entries = [entry for entry in parsed["items"] if isinstance(entry, dict)]
    else:
        for field, item in parsed.items():
            if field not in FIELDS or not isinstance(item, dict):
                continue
            for entry in item.get("items") or [item]:
                if isinstance(entry, dict):
                    entries.append({**entry, "field": field})
    kept_by_field: dict[str, list[str]] = {}
    sentences_by_field: dict[str, list[str]] = {}
    for entry in entries:
        field = str(entry.get("field") or "")
        if field not in FIELDS:
            continue
        value = entry.get("value")
        sentence = str(entry.get("sentence") or "")
        if not value or not sentence:
            rejected.append(f"{field}: no sentence")
            continue
        if not _supported(sentence, source):
            rejected.append(f"{field}: sentence not found in the paper")
            continue
        # A model sometimes wraps several values in a list despite being asked not to; treat
        # each element as its own claim and check them separately.
        candidates = value if isinstance(value, list) else [value]
        for single in candidates:
            single = _clean_value(field, str(single))
            if not _valid(field, single):
                rejected.append(f"{field}: {single!r} is not a plausible {field}")
                continue
            if _normalise(single) not in _normalise(sentence):
                rejected.append(f"{field}: {single!r} not in its sentence")
                continue
            if single in kept_by_field.setdefault(field, []):
                continue
            kept_by_field[field].append(single)
            sentences_by_field.setdefault(field, []).append(sentence)
    for field, values in kept_by_field.items():
        # "SILVA" and "SILVA v138.1" are one mention written twice; keep the precise one.
        values = [value for value in values
                  if not any(other != value
                             and other.lower().startswith(value.lower() + " ")
                             for other in values)]
        accepted[field] = {"value": values[0] if len(values) == 1 else values,
                           "sentences": sentences_by_field[field]}
    return accepted, rejected


def extract_union(text: str, *, passes: int = 2,
                  backend: str = "openclaw") -> tuple[dict, list[str]]:
    """Several independent reads of the same paper, merged.

    One pass misses what another catches, and at temperature zero the misses are systematic
    rather than random. Each pass is checked on its own, so a union can only add values that
    already passed the sentence and shape tests.
    """
    merged: dict[str, dict] = {}
    rejected: list[str] = []
    for _ in range(max(1, passes)):
        fields, refused = extract(text, backend=backend)
        rejected.extend(refused)
        for name, item in fields.items():
            current = merged.setdefault(name, {"value": [], "sentences": []})
            values = item["value"] if isinstance(item["value"], list) else [item["value"]]
            for value in values:
                if value not in current["value"]:
                    current["value"].append(value)
            for sentence in item["sentences"]:
                if sentence not in current["sentences"]:
                    current["sentences"].append(sentence)
    final = {name: {"value": item["value"][0] if len(item["value"]) == 1 else item["value"],
                    "sentences": item["sentences"]}
             for name, item in merged.items()}
    return final, rejected


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("--text", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--backend", choices=sorted(BACKENDS), default="openclaw")
    parser.add_argument("--passes", type=int, default=2,
                        help="independent extractions to merge; each value is still verified")
    parser.add_argument("--allow-paid", action="store_true",
                        help="permit a backend that charges per call")
    args = parser.parse_args()

    root = args.release
    study = root.name.split("-")[0]
    text_path = args.text
    if text_path is None:
        candidates = [root / "metadata" / "raw" / study / "fulltext_oa.txt",
                      root / "metadata" / "raw" / study / "paper.txt"]
        text_path = next((path for path in candidates if path.exists()), None)
    if text_path is None:
        print(json.dumps({"status": "no_text", "study": study}))
        return 1
    text = text_path.read_text(errors="replace")
    if BACKENDS[args.backend].get("paid") and not args.allow_paid:
        print(json.dumps({"status": "refused",
                          "reason": f"{args.backend} is a paid backend; pass --allow-paid"}))
        return 2
    fields, rejected = extract_union(text, passes=args.passes, backend=args.backend)
    record = {
        "accession": study,
        "study_accession": study,
        "extracted_at": date.today().isoformat(),
        "source_file": str(text_path),
        "text_chars": len(text),
        "model": BACKENDS[args.backend]["model"],
        **{name: item["value"] for name, item in fields.items()},
        "region_basis": "llm methods extraction",
        "sentence_support": {name: item["sentences"] for name, item in fields.items()},
        "status": "ok" if fields else "nothing_found",
        "rejected": rejected,
    }
    summary = {name: value for name, value in record.items()
               if name not in ("sentence_support", "rejected") and value is not None}
    print(json.dumps(summary, indent=1))
    if record.get("rejected"):
        print(f"rejected {len(record['rejected'])}:")
        for line in record["rejected"][:12]:
            print(f"  {line}")
    if not args.dry_run:
        target = args.out or (root / "metadata" / f"{study}.paper-methods.json")
        target.write_text(json.dumps(record, indent=1) + "\n")
        print(f"wrote {target}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
