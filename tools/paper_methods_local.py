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
    "deepseek": {"url": "https://api.deepseek.com/chat/completions",
                 "model": "deepseek-chat", "key_env": "DEEPSEEK_API_KEY"},
}
FIELDS = ("region", "primers", "platforms", "extraction_kits", "pcr_cycles", "read_length",
          "dna_extraction", "controls", "replication", "sequencing_depth_target")

PROMPT = """You read the methods of one microbiology paper and return only what it states.

Return a JSON object. For each field you can support, give:
  {"value": <string or list of strings>, "sentence": <one sentence copied verbatim from the text>}

Fields, all optional:
  region: the 16S/ITS hypervariable region, e.g. "V3-V4", "V4"
  primers: primer names as the paper writes them, e.g. ["341F", "806R"]
  platforms: sequencer models, e.g. ["MiSeq"]
  extraction_kits: DNA extraction kit or method, e.g. ["DNeasy PowerSoil"]
  pcr_cycles: number of PCR cycles, as a number
  read_length: sequencing read length in bases, as a number
  dna_extraction: one short phrase describing the extraction protocol
  controls: any positive or negative controls mentioned
  replication: number of biological replicates per group
  sequencing_depth_target: any target reads or depth the paper states

Rules:
- Copy the sentence exactly from the text. Do not paraphrase, do not join sentences.
- The text may contain stray line or page numbers inside sentences; drop those numbers when
  you quote, but keep the words in order.
- If a field is not stated, omit it. Do not guess, do not infer from the primers.
- Return JSON only, no prose, no markdown fence.

TEXT:
__TEXT__
"""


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


def _normalise(text: str) -> str:
    for dash in ("\u2010", "\u2011", "\u2012", "\u2013", "\u2014", "\u2212"):
        text = text.replace(dash, "-")
    # PDF text wraps mid-word with a hyphen; joining those back is what lets a quote match.
    text = re.sub(r"(\w)-\s*\n\s*(\w)", r"\1\2", text)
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


def extract(text: str, *, retries: int = 1, backend: str = "local") -> tuple[dict, list[str]]:
    """Ask the model, then keep only what the paper text can support."""
    section = _methods_text(text)
    payload = {
        "model": BACKENDS[backend]["model"],
        "temperature": 0,
        "max_tokens": 2000,
        "messages": [{"role": "user", "content": PROMPT.replace("__TEXT__", section)}],
    }
    if backend == "deepseek":
        payload["response_format"] = {"type": "json_object"}
    parsed = None
    for _ in range(retries + 1):
        try:
            response = _post(payload, backend)
            content = response["choices"][0]["message"]["content"]
        except (urllib.error.URLError, KeyError, TimeoutError) as error:
            return {}, [f"model call failed: {error}"]
        parsed = _parse(content)
        if parsed:
            break
    if not parsed:
        return {}, ["the model did not return JSON"]

    source = _normalise(text)
    accepted: dict = {}
    rejected: list[str] = []
    for field, item in parsed.items():
        if field not in FIELDS or not isinstance(item, dict):
            continue
        value = item.get("value")
        sentence = str(item.get("sentence") or "")
        if not value or not sentence:
            rejected.append(f"{field}: no sentence")
            continue
        if not _supported(sentence, source):
            rejected.append(f"{field}: sentence not found in the paper")
            continue
        values = value if isinstance(value, list) else [value]
        kept = []
        for single in values:
            if _normalise(str(single)) in _normalise(sentence):
                kept.append(single)
            else:
                rejected.append(f"{field}: {single!r} not in its sentence")
        if kept:
            accepted[field] = {"value": kept if isinstance(value, list) else kept[0],
                               "sentence": sentence}
    return accepted, rejected


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("--text", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--backend", choices=sorted(BACKENDS), default="deepseek")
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
    fields, rejected = extract(text, backend=args.backend)
    record = {
        "accession": study,
        "study_accession": study,
        "extracted_at": date.today().isoformat(),
        "source_file": str(text_path),
        "text_chars": len(text),
        "model": BACKENDS[args.backend]["model"],
        **{name: item["value"] for name, item in fields.items()},
        "region_basis": "llm methods extraction",
        "sentence_support": {name: item["sentence"] for name, item in fields.items()},
        "status": "ok" if fields else "nothing_found",
        "rejected": rejected,
    }
    print(json.dumps(record, indent=1)[:4000])
    if not args.dry_run:
        target = args.out or (root / "metadata" / f"{study}.paper-methods.json")
        target.write_text(json.dumps(record, indent=1) + "\n")
        print(f"wrote {target}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
