"""Metadata QC: whether a release's metadata can carry the analyses built on it.

The count table can be perfect and the study still unusable, because the sample metadata is
what every grouping, every gradient and every covariate depends on. These checks ask the
questions a reader would ask before trusting a grouping: are the identifiers unique, is the
date parseable, do the coordinates land somewhere, do two columns claiming the same concept
agree, and does the method paragraph in the paper match what the sequencer actually recorded.

They return plain dictionaries; `postqc` wraps them so every check shares one status
vocabulary. A `not_recorded` status is deliberate: a release that carries no paper extraction
has not demonstrated anything about its methods.
"""

from __future__ import annotations

import gzip
import json
import re
from datetime import date
from pathlib import Path

import pandas as pd

# Fields a study needs for the analyses this pipeline runs. Absence is a warning, not an
# error: a study with no coordinates can still have a valid composition analysis.
REQUIRED_FIELDS = ("collection_date", "environment_term")
PLACEHOLDER_STRINGS = ("", "nan", "none", "null", "na", "n/a", "unknown", "not collected",
                       "missing", "not applicable")

# Columns that claim to describe the same concept. Two of them disagreeing means the release
# carries two answers to one question, and a grouping built on either is a coin toss.
CONCEPT_GROUPS = (
    ("environment_term", "env_broad_scale", "env_medium", "environmental_medium",
     "env_local_scale"),
    ("collection_date", "date", "sampling_date"),
    ("latitude", "geographic_location_latitude"),
    ("longitude", "geographic_location_longitude"),
)


def _values(samples: pd.DataFrame, name: str) -> list[str] | None:
    if name not in samples.columns:
        return None
    return [str(value).strip() for value in samples[name].tolist()]


def _present(values: list[str]) -> list[str]:
    return [value for value in values if value.lower() not in PLACEHOLDER_STRINGS]


def _partition(values: list[str]) -> tuple[int, ...]:
    order: dict[str, int] = {}
    return tuple(order.setdefault(value, len(order)) for value in values)


def _paper_methods(root: Path, accession: str) -> tuple[dict | None, Path | None]:
    candidates = [root / "metadata" / f"{accession}.paper-methods.json",
                  root / "metadata" / f"{accession}.paper-methods.json.gz"]
    for path in candidates:
        if not path.exists():
            continue
        try:
            if path.suffix == ".gz":
                return json.loads(gzip.open(path, "rt").read()), path
            return json.loads(path.read_text()), path
        except Exception:
            return None, path
    return None, None


def _text_for(record: dict, root: Path) -> str | None:
    """The paper text the extraction was taken from, if it travelled with the release."""
    source = record.get("source_file")
    if not source:
        return None
    candidates = [Path(source), root.parent.parent / source, root / source]
    for path in candidates:
        if path.exists() and path.is_file():
            try:
                return path.read_text(errors="replace")
            except Exception:
                return None
    return None


DASHES = {"\u2010": "-", "\u2011": "-", "\u2012": "-", "\u2013": "-", "\u2014": "-",
          "\u2212": "-"}


def _normalise(text: str) -> str:
    for source, target in DASHES.items():
        text = text.replace(source, target)
    return re.sub(r"\s+", " ", text).strip().lower()


def _value_in_text(value: str, text: str) -> bool:
    """Is this extracted value actually written in the paper?

    Formatting is not an error: a paper writes V3–V4 with an en dash, and a primer is often
    named once and then referred to by an alias. The check ignores case, dash style and
    spacing, and accepts a primer whose core number appears with any vendor prefix.
    """
    needle = _normalise(str(value))
    haystack = _normalise(text)
    if not needle:
        return True
    if needle in haystack:
        return True
    if re.fullmatch(r"[a-z0-9_ ./()-]+", needle):
        core = re.sub(r"[^0-9]", "", needle)
        if core and core in haystack and len(core) >= 2:
            return True
    compact = needle.replace(" ", "")
    return compact in haystack.replace(" ", "")


# A cue is a mention broad enough to say "this paper talks about a kit" without claiming
# what the kit was. It is the paper-level signal the sentence extractor cannot give.
PAPER_CUES = {
    "extraction_kits": ("extraction kit", "dna extraction", "powersoil", "dneasy", "zymo",
                        "nucleospin", "fastdna", "qiaamp"),
    "platforms": ("miseq", "miniseq", "nextseq", "novaseq", "hiseq", "iseq", "pacbio",
                  "sequel", "minion", "nanopore"),
    "primers": ("515f", "806r", "341f", "338f", "27f", "1492r", "its1", "its2", "its4"),
    "polymerases": ("polymerase", "taq", "q5", "phusion", "kapa", "hotstart", "master mix"),
    "read_length": ("bp",),
    "controls": ("blank", "negative control", "positive control", "mock community"),
}


def paper_field_gaps(context) -> list[dict]:
    """Fields the paper appears to report but the facts record does not carry.

    This is the paper-level question a classifier can answer honestly: not "where is the
    value" but "should there be one here at all". A miss becomes a named gap in the release
    instead of a silent absence.
    """
    root = Path(context.release)
    study = (str(context.samples["study_accession"].iloc[0])
             if "study_accession" in context.samples.columns else root.name.split("-")[0])
    facts_path = root / "metadata" / f"{study}.paper-facts.json"
    text_path = root / "metadata" / "raw" / study / "fulltext_oa.txt"
    if not facts_path.exists() or not text_path.exists():
        return []
    try:
        record = json.loads(facts_path.read_text())
    except Exception:
        return []
    text = text_path.read_text(errors="replace").lower()
    fields = record.get("fields") or {}
    gaps = []
    for field, cues in PAPER_CUES.items():
        if field == "read_length":
            # "bp" alone appears in every paper; a length needs a number in front of it.
            match = re.search(r"\b\d{2,4}\s*bp\b", text)
            mentioned = match is not None
            cue = match.group(0) if match else "bp"
        else:
            mentioned = any(cue in text for cue in cues)
            cue = next((cue for cue in cues if cue in text), cues[0])
        present = bool((fields.get(field) or {}).get("values"))
        if mentioned and not present:
            gaps.append({"field": field, "cue": cue})
    return gaps


def metadata_checks(context) -> list[dict]:
    """Every metadata check, as plain dicts for the post-release QC."""
    root = Path(context.release)
    samples = context.samples
    out: list[dict] = []

    def add(name: str, status: str, detail: str) -> None:
        out.append({"check": name, "status": status, "detail": detail})

    # Identifiers. A duplicated sample accession means two rows claim one sample, and every
    # per-sample statement in the release becomes ambiguous.
    accessions = _values(samples, "sample_accession") or []
    # The analysis context drops samples below the depth floor; the release still contains
    # them, and a run pointing at one of those is not an error about the release.
    released = set(accessions)
    try:
        release_samples = pd.read_parquet(root / "samples.parquet")
    except Exception:
        release_samples = None
    if release_samples is not None and "sample_accession" in release_samples.columns:
        released = {str(value) for value in release_samples["sample_accession"].tolist()}
    duplicates = len(accessions) - len(set(accessions))
    add("sample_identifiers", "fail" if duplicates else "pass",
        f"{len(accessions)} rows, {len(set(accessions))} distinct sample accessions"
        + (f", {duplicates} duplicated" if duplicates else ""))

    runs = None
    runs_path = root / "runs.parquet"
    if runs_path.exists():
        try:
            runs = pd.read_parquet(runs_path)
        except Exception:
            runs = None
    if runs is not None:
        run_duplicates = (len(runs) - runs["run_accession"].nunique()
                          if "run_accession" in runs else 0)
        unknown = sorted(set(runs.get("sample_accession", pd.Series(dtype=str)).astype(str))
                         - released)
        share = len(unknown) / len(runs) if len(runs) else 0.0
        # Some runs belong to samples the release excluded on purpose (depth floor, not-16S);
        # a handful is a note, most of the table pointing at nothing is a failure.
        status = "fail" if run_duplicates or share > 0.25 else ("warn" if unknown else "pass")
        add("run_identifiers", status,
            f"{len(runs)} runs, {run_duplicates} duplicated accession(s), "
            f"{len(unknown)} ({share:.1%}) pointing at a sample not in the release"
            + (f" (e.g. {', '.join(unknown[:3])})" if unknown else ""))
    else:
        add("run_identifiers", "not_recorded", "no runs.parquet")

    # Required metadata, by coverage.
    for field in REQUIRED_FIELDS:
        values = _values(samples, field)
        if values is None:
            add(f"metadata_{field}", "not_recorded", f"{field} is not a column")
            continue
        present = _present(values)
        share = len(present) / len(values) if values else 0.0
        distinct = len(set(present))
        status = "pass" if share >= 0.95 and distinct > 1 else ("warn" if share >= 0.5 else "fail")
        add(f"metadata_{field}", status,
            f"{share:.1%} of samples carry a value, {distinct} distinct value(s)")

    # Coordinates: numeric, in range, and not the null island.
    latitude = next((name for name in ("latitude", "geographic_location_latitude")
                     if name in samples.columns), None)
    longitude = next((name for name in ("longitude", "geographic_location_longitude")
                      if name in samples.columns), None)
    if latitude and longitude:
        lat = pd.to_numeric(samples[latitude], errors="coerce")
        lon = pd.to_numeric(samples[longitude], errors="coerce")
        present = lat.notna() & lon.notna()
        out_of_range = int(((lat.abs() > 90) | (lon.abs() > 180)).sum())
        null_island = int(((lat.abs() < 1e-6) & (lon.abs() < 1e-6)).sum())
        status = "fail" if out_of_range else ("warn" if null_island else "pass")
        add("coordinates", status,
            f"{int(present.sum())} of {len(samples)} sample(s) with coordinates, "
            f"{out_of_range} out of range, {null_island} at the null island")
    else:
        add("coordinates", "not_recorded", "no latitude/longitude columns")

    # Dates: parseable, and inside the plausible range for amplicon studies.
    date_column = next((name for name in ("collection_date", "date", "sampling_date")
                        if name in samples.columns), None)
    if date_column:
        raw = samples[date_column].astype(str)
        parsed = pd.to_datetime(raw, errors="coerce", utc=True)
        invalid = int(parsed.isna().sum() - (raw.str.lower().isin(PLACEHOLDER_STRINGS)).sum())
        valid = parsed.dropna()
        future = int((valid.dt.year > date.today().year).sum())
        too_old = int((valid.dt.year < 1990).sum())
        status = "fail" if future else ("warn" if invalid or too_old else "pass")
        span = (f"{valid.min().date()} to {valid.max().date()}" if len(valid) else "none")
        add("dates", status,
            f"{len(valid)} parseable, {max(invalid, 0)} unparseable, span {span}, "
            f"{future} in the future, {too_old} before 1990")
    else:
        add("dates", "not_recorded", "no date column")

    # Controls: labelled, and never used as a grouping level.
    if "is_control" in samples.columns:
        controls = int(samples["is_control"].fillna(False).astype(bool).sum())
        add("control_labels", "pass" if controls else "warn",
            f"{controls} control sample(s) labelled"
            if controls else "no sample carries the control label")
    else:
        add("control_labels", "not_recorded", "no is_control column")

    # Columns that claim the same concept: identical is redundant, different is a conflict.
    for group in CONCEPT_GROUPS:
        present = [name for name in group if name in samples.columns]
        if len(present) < 2:
            continue
        partitions = {name: _partition([str(value) for value in samples[name].tolist()])
                      for name in present}
        reference = present[0]
        identical = [name for name in present[1:] if partitions[name] == partitions[reference]]
        differing = [name for name in present[1:] if partitions[name] != partitions[reference]]
        detail = (f"{len(present)} columns describe this concept; "
                  f"{len(identical)} duplicate {reference}"
                  + (f", {len(differing)} disagree ({', '.join(differing)})" if differing else ""))
        add(f"metadata_conflicts_{reference}", "warn" if differing else "pass", detail)

    # Metadata breadth: how many columns can actually group the data.
    usable = 0
    for name in samples.columns:
        values = [str(value) for value in samples[name].tolist()
                  if str(value).lower() not in PLACEHOLDER_STRINGS]
        if len(values) != len(samples):
            continue
        levels = len(set(values))
        if 2 <= levels <= 12 and min(values.count(level) for level in set(values)) >= 5:
            usable += 1
    add("metadata_breadth", "pass" if usable >= 2 else "warn",
        f"{usable} column(s) usable as a grouping factor")

    for gap in paper_field_gaps(context):
        add(f"paper_gap_{gap['field']}", "warn",
            f"the paper mentions {gap['cue']!r} but the facts record has no "
            f"{gap['field']}; either the value is in a table or the extractor missed it")

    # Paper methods: does the extraction exist, and does it agree with the machine record.
    accession = str(samples["study_accession"].iloc[0]) if "study_accession" in samples.columns \
        else root.name.split("-")[0]
    record, record_path = _paper_methods(root, accession)
    if record is None:
        add("paper_methods", "not_recorded",
            f"no {accession}.paper-methods.json; the methods cannot be checked against a paper")
        return out
    status = str(record.get("status") or "unknown")
    fields = [name for name in ("region", "primers", "platforms", "read_length", "pcr_cycles")
              if record.get(name)]
    add("paper_methods", "pass" if status == "ok" and fields else "warn",
        f"status {status}; extracted {', '.join(fields) if fields else 'nothing'} "
        f"from {record.get('text_chars', 0)} characters")

    text = _text_for(record, root)
    if text is None:
        add("paper_methods_verification", "not_recorded",
            "the extracted paper text did not travel with the release, so no value can be "
            "checked against its sentence")
    else:
        checked = failed = 0
        misses = []
        for field in ("region", "primers", "platforms", "extraction_kits"):
            values = record.get(field)
            if isinstance(values, str):
                values = [values]
            for value in values or []:
                checked += 1
                if not _value_in_text(str(value), text):
                    failed += 1
                    misses.append(f"{field}={value}")
        add("paper_methods_verification",
            "pass" if checked and not failed else ("warn" if checked else "not_recorded"),
            f"{checked} value(s) checked against the paper text, "
            f"{failed} not found" + (f" ({', '.join(misses[:4])})" if misses else ""))

    # Paper region against the region the pipeline measured. A disagreement is common when a
    # study mixes markers, and it is exactly what a reader must be told.
    paper_region = str(record.get("region") or "").replace(" ", "").upper()
    if paper_region and runs is not None and "region" in runs.columns:
        measured = sorted({str(value) for value in runs["region"].dropna().unique()})
        normalised = [value.upper().replace("ITS-", "").replace("16S-", "") for value in measured]
        agrees = any(paper_region in value or value in paper_region for value in normalised)
        add("paper_region_agreement", "pass" if agrees else "warn",
            f"paper says {paper_region}; runs record {', '.join(measured) or 'nothing'}")
    return out
