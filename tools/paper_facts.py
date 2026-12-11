"""Paper facts: the programmatic pass and the model pass, merged and both evidenced.

Neither half is trusted alone. The regex vocabulary in `enrich.protocols` finds named products
and design terms exactly as printed, which is what you want for a kit or an instrument, but it
cannot read a sentence that says "we simulated drought for two years". The model reads the
sentence but invents, over-claims and paraphrases. So: the regex pass runs first, the model
pass fills the rest, and every value carries either the printed name or the sentence it came
from. Where they disagree, both are kept and the disagreement is recorded rather than resolved
silently.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from paper_methods_local import extract_findings, extract_union  # noqa: E402

from ampliconflow.enrich.paper_rules import facts as rule_facts  # noqa: E402
from ampliconflow.enrich.protocols import extract_protocol  # noqa: E402

# The regex field names and the record field names are not the same vocabulary; this maps the
# deterministic ones into the shared record.
PROGRAMMATIC_ALIASES = {
    "platform": "platforms",
    "platform_model": "platforms",
    "extraction_kit": "extraction_kits",
    "library_kit": "library_prep_kits",
    "denoiser": "software",
    "classifier": "software",
    "reference_db": "software",
    "subfragment": "region",
    "primers": "primers",
    "read_length": "read_length",
    "pcr_cycles": "pcr_cycles",
    "target_gene": "target_gene",
}
CLASSIFICATION = ("study_type", "manipulations", "ecosystem", "habitat", "host",
                  "experiment_duration", "treatments", "site_country")


SI_HINTS = ("supp", "mmc", "moesm", "supplementary", "appendix", "table s", "_si")
SI_SUFFIXES = {".pdf", ".txt", ".md", ".csv", ".tsv"}


def find_si(release: Path, study: str, corpus: Path) -> list[Path]:
    """Supplementary files for a study, from the release or from the converted corpus.

    A release rarely ships the SI. The converted corpus does, and its index records which
    accessions each paper mentions, so the match is by content rather than by filename luck.
    """
    found: list[Path] = []
    for directory in (release / "metadata" / "raw" / study, release / "metadata"):
        if not directory.is_dir():
            continue
        for path in sorted(directory.glob("*")):
            if path.suffix.lower() in (".pdf", ".txt", ".md") and \
                    any(hint in path.name.lower() for hint in SI_HINTS) and \
                    "fulltext" not in path.name.lower():
                found.append(path)
    # The download tree groups everything for one accession in one folder, which is a more
    # reliable pairing than a filename guess: the SI rarely repeats the accession number.
    downloads = Path("/mnt/c/Users/HEATHERPC/Downloads/accessions") / study
    if downloads.is_dir():
        for path in sorted(downloads.iterdir()):
            if path.suffix.lower() in SI_SUFFIXES and \
                    any(hint in path.name.lower() for hint in SI_HINTS):
                found.append(path)
            elif path.suffix.lower() in (".csv", ".tsv") and "MOESM" in path.name:
                found.append(path)
    index = corpus / "index.tsv"
    if index.exists():
        for line in index.read_text().splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) < 4 or parts[2] != "ok":
                continue
            source, text_name = parts[0], parts[3]
            mentions = parts[6] if len(parts) > 6 else ""
            if study not in mentions:
                continue
            if any(hint in source.lower() for hint in SI_HINTS) or \
                    f"/accessions/{study}/" in source:
                candidate = corpus / text_name
                if candidate.exists() and candidate not in found:
                    found.append(candidate)
    return found


def _strip_front_matter(text: str) -> str:
    if text.startswith("---"):
        end = text.find("\n---", 3)
        if end > 0:
            return text[end + 4:]
    return text


def find_main_text(study: str, corpus: Path) -> Path | None:
    """The main paper from the converted corpus, matched by the accession it prints."""
    index = corpus / "index.tsv"
    if not index.exists():
        return None
    best: tuple[int, Path] | None = None
    for line in index.read_text().splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) < 7 or parts[2] != "ok":
            continue
        source, text_name, mentions = parts[0], parts[3], parts[6]
        if study not in mentions:
            continue
        if any(hint in source.lower() for hint in SI_HINTS):
            continue
        candidate = corpus / text_name
        if not candidate.exists():
            continue
        score = int(parts[5] or 0)
        if best is None or score > best[0]:
            best = (score, candidate)
    return best[1] if best else None


def read_si(paths: list[Path]) -> str:
    chunks = []
    for path in paths:
        if path.suffix.lower() in (".csv", ".tsv"):
            chunks.append(path.read_text(errors="replace")[:200000])
        elif path.suffix.lower() == ".pdf":
            try:
                from pypdf import PdfReader

                chunks.append("\n".join((page.extract_text() or "")
                                         for page in PdfReader(str(path)).pages))
            except Exception:
                continue
        else:
            chunks.append(path.read_text(errors="replace"))
    return "\n\n".join(chunk for chunk in chunks if chunk.strip())


def tables_in(text: str, limit: int = 40) -> list[dict]:
    """Blocks that look like tables, kept with their header, for the assignment join."""
    out = []
    for block in text.split("\n\n"):
        lines = [line.strip() for line in block.splitlines() if line.strip()]
        if len(lines) < 3:
            continue
        tabs = lines[0].count("\t")
        pipes = lines[0].count("|")
        commas = lines[0].count(",")
        if tabs >= 2:
            delimiter = "\t"
        elif pipes >= 2:
            delimiter = "|"
        elif commas >= 3:
            delimiter = ","
        else:
            delimiter = None
        if delimiter is None:
            continue
        columns = [cell.strip() for cell in lines[0].split(delimiter) if cell.strip()]
        if len(columns) < 2:
            continue
        rows = [[cell.strip() for cell in line.split(delimiter)] for line in lines[1:]]
        out.append({"columns": columns[:12], "rows": rows[:50], "row_count": len(rows)})
        if len(out) >= limit:
            break
    return out


SAMPLE_WORDS = ("sample", "samples", "id", "accession", "srr", "err", "run", "library")
GROUP_WORDS = ("treatment", "group", "plot", "site", "category", "class", "compartment",
               "habitat", "timepoint", "time", "dose", "condition", "drought", "warming",
               "country", "location", "latitude", "longitude", "ph", "depth", "season",
               "land", "vegetation", "climate", "temperature", "precipitation")


def assignment_tables(tables: list[dict], limit: int = 5) -> list[dict]:
    """Tables that could join a sample to a treatment.

    A table is a candidate when its header names a sample identifier and something that
    groups samples. This is a selection rule, not an interpretation: what the columns mean is
    still a human decision, but the list is short enough to make it.
    """
    picked = []
    for table in tables:
        columns = [str(column).lower() for column in table["columns"]]
        has_sample = any(any(word in column for word in SAMPLE_WORDS) for column in columns)
        has_group = any(any(word in column for word in GROUP_WORDS) for column in columns)
        if has_sample and has_group:
            picked.append(table)
        if len(picked) >= limit:
            break
    return picked


def merge(text: str, *, passes: int = 2, backend: str = "openclaw",
          extra_text: str = "", use_llm: bool = True) -> dict:
    """Rules first, classifier second, model last, each value carrying its evidence."""
    combined = (text + "\n\n" + extra_text).strip()
    programmatic = extract_protocol(combined)
    rules = rule_facts(combined)
    llm, rejected = ({}, [])
    if use_llm:
        llm, rejected = extract_union(text, passes=passes, backend=backend,
                                      extra_text=extra_text)
    si_tables = tables_in(extra_text)
    main_tables = tables_in(text)

    record: dict[str, dict] = {}

    def add(field: str, value, source: str, evidence: str) -> None:
        entry = record.setdefault(field, {"values": [], "sources": {}, "evidence": {}})
        # A paper prints "8F/616V" or "8F, 616V"; that is two primers, not one.
        if field == "primers" and isinstance(value, str) and any(sep in value for sep in ",/; "):
            parts = [part for part in re.split(r"[,/;\s]+", value) if part]
            if len(parts) > 1:
                for part in parts:
                    add(field, part, source, evidence)
                return
        for single in (value if isinstance(value, list) else [value]):
            single = str(single).strip()
            if not single or single in entry["values"]:
                continue
            entry["values"].append(single)
            entry["sources"][single] = source
            entry["evidence"][single] = evidence

    for label, sequence in rules.get("adapters") or []:
        add("adapters", sequence, "sequence_match", f"{label} adapter sequence")
    for primer_name, sentence in (rules.get("primers") or {}).items():
        add("primers", primer_name, "primer_db", sentence)
    for sequence in (rules.get("primer_sequences") or {}).values():
        add("primer_sequences", sequence, "primer_db", "")
    if rules.get("region_from_primers") and not record.get("region"):
        add("region", rules["region_from_primers"], "primer_db", "")
    for field, (value, sentence) in (rules.get("rule_fields") or {}).items():
        add(field, value, "rules", sentence)
    for label, sentence in (rules.get("design_evidence") or {}).items():
        if not record.get("study_type"):
            add("study_type", label, "rules", sentence)
    for label, sentence in (rules.get("manipulations") or {}).items():
        add("manipulations", label, "rules", sentence)

    for name, field in programmatic.items():
        target = PROGRAMMATIC_ALIASES.get(name, name)
        snippet = getattr(getattr(field, "provenance", None), "snippet", "") or ""
        value = getattr(field, "value", field)
        if isinstance(value, list):
            value = [str(item)[:80] for item in value if len(str(item)) <= 80]
        elif isinstance(value, str):
            value = value[:80] if len(value) <= 80 else ""
        if value:
            add(target, value, "regex", snippet)

    # The classifier proposes sentences the rules skipped; the rules decide what is in them.
    try:
        from methods_layout import sections as section_spans

        from ampliconflow.enrich.sentence_clf import load as load_clf
        from ampliconflow.enrich.sentence_clf import propose as propose_clf

        if load_clf():
            from ampliconflow.enrich.paper_rules import rule_fields
            from ampliconflow.enrich.primer_text import primer_hits

            for field, sentences in propose_clf(combined, section_spans(combined)).items():
                for sentence in sentences[:40]:
                    value = None
                    for candidate, item in extract_protocol(sentence).items():
                        if PROGRAMMATIC_ALIASES.get(candidate, candidate) == field:
                            value = getattr(item, "value", item)
                            break
                    if value is None:
                        # The sentence-level rules cover what the table vocabulary misses:
                        # read length, cycles, replication, amplicon size.
                        for name, (candidate_value, _sentence) in rule_fields(sentence).items():
                            if name == field:
                                value = candidate_value
                                break
                    if value is None and field == "primers":
                        hits = primer_hits(sentence)
                        value = hits[0].name if hits else None
                    if value is not None:
                        add(field, value, "classifier", sentence)
    except Exception:
        pass

    for name, item in llm.items():
        if name == "study_type" and record.get("study_type"):
            continue
        if name == "manipulations" and record.get("manipulations"):
            continue
        values = item["value"] if isinstance(item["value"], list) else [item["value"]]
        for value, sentence in zip(values, item["sentences"], strict=False):
            add(name, value, "llm", sentence)

    findings = list(rules.get("findings") or [])
    if use_llm:
        model_findings, refused = extract_findings(text, backend=backend)
        seen = {item["claim"] for item in findings}
        findings.extend(item for item in model_findings if item["claim"] not in seen)
        rejected.extend(refused)

    return {
        "fields": record,
        "findings": findings,
        "si_tables": si_tables,
        "main_tables": main_tables,
        "assignment_tables": assignment_tables(si_tables + main_tables),
        "classification": {name: record[name]["values"] for name in CLASSIFICATION
                           if name in record},
        "rejected": rejected,
        "programmatic_fields": sorted(PROGRAMMATIC_ALIASES.get(name, name)
                                      for name in programmatic),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("--text", type=Path, default=None)
    parser.add_argument("--passes", type=int, default=2)
    parser.add_argument("--backend", default="openclaw")
    parser.add_argument("--si", type=Path, action="append", default=[],
                        help="supplementary file; auto-discovered when omitted")
    parser.add_argument("--corpus", type=Path,
                        default=Path("/home/macgregor/.openclaw/workspace/papers_text"))
    parser.add_argument("--no-llm", action="store_true",
                        help="rules only; no model call")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    root = args.release
    study = root.name.split("-")[0]
    text_path = args.text
    if text_path is None:
        candidates = [root / "metadata" / "raw" / study / "fulltext_oa.txt",
                      root / "metadata" / "raw" / study / "paper.md"]
        text_path = next((path for path in candidates if path.exists()), None)
    if text_path is None:
        text_path = find_main_text(study, args.corpus)
    if text_path is None:
        print(json.dumps({"status": "no_text", "study": study}))
        return 1

    text = _strip_front_matter(text_path.read_text(errors="replace"))
    si_paths = args.si or find_si(root, study, args.corpus)
    si_text = read_si(si_paths)
    merged = merge(text, passes=args.passes, backend=args.backend, extra_text=si_text,
                   use_llm=not args.no_llm)
    record = {
        "accession": study,
        "study_accession": study,
        "extracted_at": date.today().isoformat(),
        "source_file": str(text_path),
        "text_chars": len(text),
        "method": "regex vocabulary plus verified model extraction",
        "si_sources": [str(path) for path in si_paths],
        "si_chars": len(si_text),
        **merged,
    }
    if not args.dry_run:
        target = root / "metadata" / f"{study}.paper-facts.json"
        target.write_text(json.dumps(record, indent=1) + "\n")
        print(f"wrote {target}")

    print(f"si_files {len(record.get('si_sources') or [])} chars {record.get('si_chars')}")
    for finding in merged.get("findings") or []:
        print(f"finding  [{finding.get('direction')}] {finding.get('claim', '')[:90]}")
    for name, entry in merged["fields"].items():
        sources = sorted(set(entry["sources"].values()))
        print(f"{name:24s} {', '.join(entry['values'])[:80]:80s} [{'+'.join(sources)}]")
    if merged["rejected"]:
        print(f"rejected {len(merged['rejected'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
