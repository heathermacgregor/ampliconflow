"""Publish a pipeline run directory into the release layout the web portal consumes.

The layout is defined by ampliconflow-web `docs/DATA-CONTRACT.md` (v0.1). This is the
pipeline-side half of the contract: tables as parquet+zstd, sequences gzipped, small JSON
manifests, mandatory checksums.

The input is a run output directory (the `--out` of `ampflow run`): its `manifest.json`,
the feature table under `table/`, and, when the study was ingested from ENA, the raw run
and sample tables under `metadata/`. h5ad was the old input; the contract forbids h5ad in
public releases and the pipeline has not written one for a long time. Nothing here invents
metadata: a field with no source is left null, and `geo_source` says `none`.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import shutil
import statistics
from collections.abc import Mapping
from dataclasses import replace
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any

from .. import __version__, vocab
from ..errors import ConfigError
from ..sources.local import study_accession_from
from ..models import QcVerdict, RunManifest
from ..qc import cohorts
from ..qc.stats import QC_STAT_COLUMNS, qc_stats_from
from ..storage import formats
from ..table import FeatureTable, read_count_table, split_taxonomy
from .exchange import write_biom, write_ro_crate
from ..enrich.design import derive as derive_design
from .validate import quality_gate, require_valid_release

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
MATE_SUFFIX = re.compile(r"_[12]$")
MANIFEST_NAME = "manifest.json"
TABLE_DIR = "table"
METADATA_DIR = "metadata"
COUNTS_SUFFIXES = (".parquet", ".csv.gz", ".tsv.gz")
# How many features the rank-abundance series carries; the curve is drawn from these.
RANK_ABUNDANCE_CAP = 200
LOCATION_RE = re.compile(r"([0-9.]+)\s*([NS])\s+([0-9.]+)\s*([EW])")
# QC-2: the archive states a control in free text, so the test is a narrow word match.
CONTROL_RE = re.compile(r"\b(blank|negative control|kit ?blank|ntc|no[-_ ]?template)\b", re.I)


def _write_parquet(path: Path, columns: dict[str, list[Any]]) -> None:
    formats.write_table(path, columns)


MANUAL_METADATA_KEYS = (
    "sample_accession",
    "biosample_accession",
    "run_accession",
    "sample_alias",
)


def merge_manual_metadata(
    columns: dict[str, list[Any]], sheet_path: str | Path, *, key: str | None = None
) -> tuple[dict[str, list[Any]], dict[str, Any]]:
    """Merge a hand-collected table into the sample rows, keyed on the accession it carries.

    Field metadata often lives only in a paper's supplement or a lab notebook. The sheet is
    matched by the first key it shares with the release, its columns are added where the release
    has no value, and the merge is recorded so a reader can see where each new column came from.
    """
    path = Path(sheet_path)
    if not path.is_file():
        raise ConfigError(f"metadata sheet not found: {path}")
    text = path.read_text(encoding="utf-8", errors="replace")
    first = text.splitlines()[0] if text.strip() else ""
    separator = "\t" if ("\t" in first or path.suffix.lower() in (".tsv", ".tab")) else ","
    import csv
    import io

    rows = list(csv.DictReader(io.StringIO(text), delimiter=separator))
    if not rows:
        raise ConfigError(f"metadata sheet has no rows: {path}")
    frame = {name: list(values) for name, values in columns.items()}
    if key is not None:
        if key not in rows[0]:
            raise ConfigError(f"metadata sheet has no column {key!r}: {path}")
        if key not in frame:
            raise ConfigError(
                f"the release has no column {key!r} to match on; choose one of "
                + ", ".join(name for name in MANUAL_METADATA_KEYS if name in frame)
            )
    else:
        key = next((candidate for candidate in MANUAL_METADATA_KEYS if candidate in frame
                    and candidate in rows[0]), None)
    if key is None:
        raise ConfigError(
            "metadata sheet needs one of these key columns present in the release: "
            + ", ".join(MANUAL_METADATA_KEYS)
        )
    index = {str(value): position for position, value in enumerate(frame[key])}
    added = [name for name in rows[0] if name not in frame]
    matched = 0
    for row in rows:
        position = index.get(str(row.get(key, "")).strip())
        if position is None:
            continue
        matched += 1
        for name, value in row.items():
            if name == key:
                continue
            if name not in frame:
                continue
            text_value = (value or "").strip()
            if not text_value:
                continue
            current = frame[name][position]
            if current is None or str(current) in ("", "None", "nan"):
                frame[name][position] = text_value
    for name in added:
        frame[name] = [None] * len(frame[key])
        for row in rows:
            position = index.get(str(row.get(key, "")).strip())
            if position is not None:
                frame[name][position] = (row.get(name) or "").strip() or None
    report = {
        "path": path.name,
        "key": key,
        "rows": len(rows),
        "matched": matched,
        "unmatched": len(rows) - matched,
        "columns_added": added,
        "columns_filled": [name for name in rows[0] if name in columns and name != key],
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }
    return frame, report


ORGANELLE_WORDS = {"mitochondria": "mitochondria", "mitochondrion": "mitochondria",
                   "chloroplast": "chloroplast", "chloroplasts": "chloroplast"}


def organelle_of(record: dict[str, Any]) -> str:
    """Which organelle a feature belongs to, from any rank that names one.

    SILVA puts chloroplast at class and mitochondria at family; UNITE records them as the
    assignment text. Matching any rank covers both without hardcoding a rank per reference.
    """
    for value in list(record.values()) + [record.get("assignment")]:
        text = str(value or "").strip().lower()
        if not text:
            continue
        for word, name in ORGANELLE_WORDS.items():
            if word in text:
                return name
    return ""


def _read_source_of(path: str) -> str:
    """The kind of file the engine read, from its name."""
    for kind in ("merged", "filtered", "trimmed"):
        if f".{kind}.fastq" in path:
            return kind
    return "raw" if "fastq" in path else path


def _text(value: Any) -> str | None:
    """A field value as text, or None when it is empty or a literal null."""
    if value is None:
        return None
    text = str(value).strip()
    return None if text.lower() in ("", "nan", "none", "na", "null") else text


def _number(value: Any) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _point(row: dict[str, Any]) -> tuple[float | None, float | None]:
    """Latitude and longitude from a portal row: numeric `lat`/`lon`, else DMS `location`."""
    lat, lon = _number(row.get("lat")), _number(row.get("lon"))
    if lat is not None and lon is not None:
        return lat, lon
    match = LOCATION_RE.search(str(row.get("location") or ""))
    if match is None:
        return None, None
    return (
        float(match.group(1)) * (-1 if match.group(2) == "S" else 1),
        float(match.group(3)) * (-1 if match.group(4) == "W" else 1),
    )


# A feature present in at least this share of the controls, and more prevalent there than in
# the samples, carries the classic contaminant signature (the decontam prevalence rule).
CONTAMINANT_PREVALENCE = 0.5


def _is_control(row: dict[str, Any]) -> bool:
    """Whether a sample row reads as a negative/blank control.

    The archive carries this in free text (sample title, description, isolation source), so
    the test is a word match over the row's text values. The pattern stays narrow: labelling
    a real sample a control would drop data.
    """
    for key, value in (row or {}).items():
        if key.lower().endswith("accession"):
            continue
        text = _text(value)
        if text and CONTROL_RE.search(text):
            return True
    return False


def _environment(row: dict[str, Any]) -> str | None:
    for key in ("environment_biome", "environmental_medium", "environment_material"):
        value = _text(row.get(key))
        if value is not None:
            return value
    return None


def _first(row: dict[str, Any], names: tuple[str, ...]) -> str | None:
    """The first non-empty value among `names`; the MIxS-lite pass-through mapping."""
    for name in names:
        value = _text(row.get(name))
        if value is not None:
            return value
    return None


_SLUG_RE = re.compile(r"[^a-z0-9]+")


def _slug(text: str) -> str:
    """A filesystem-safe slug for a method-group label (used in file names)."""
    return _SLUG_RE.sub("-", text.lower()).strip("-")[:80] or "group"


def _counts_path(run_dir: Path, manifest: RunManifest) -> Path:
    """The count table the run recorded, else the conventional path under `table/`."""
    feature = manifest.feature_table
    if feature is not None:
        recorded = feature.artifacts.get("counts")
        if recorded:
            candidate = Path(recorded)
            if not candidate.is_absolute():
                candidate = run_dir / candidate
            if candidate.exists():
                return candidate
    for suffix in COUNTS_SUFFIXES:
        candidate = run_dir / TABLE_DIR / f"counts{suffix}"
        if candidate.exists():
            return candidate
    raise ConfigError(f"no count table under {run_dir / TABLE_DIR}; run the table stage first")


def _metadata_rows(run_dir: Path, study: str) -> tuple[dict[str, dict], dict[str, dict]]:
    """The raw ingest tables the run kept: run and sample accession -> column row."""

    def load(name: str) -> dict[str, dict[str, Any]]:
        path = run_dir / METADATA_DIR / name
        return formats.read_json(path) if path.exists() else {}

    return load(f"{study}.runs.json"), load(f"{study}.samples.json")


def _enrichment(run_dir: Path, study: str) -> dict[str, Any]:
    """The publication-derived fields for a study, when the enrich step wrote them.

    `ampflow enrich publications --run-dir DIR` leaves this next to the run's metadata.
    """
    # Resolved, not assumed plain: the enrichment artifact now carries the archive record and the
    # paper's linked row for every sample, so it passes the size threshold and is written gzipped,
    # exactly as a large manifest was (2026-09-19: publish read the stale plain file beside it).
    path = formats.resolve_json(run_dir / METADATA_DIR / f"{study}.enrichment.json")
    return formats.read_json(path) if path.exists() else {}


def _published_point(enrichment: dict[str, Any]) -> tuple[float, float] | None:
    """The first coordinate pair a paper printed, when the archive carries none."""
    for coordinate in enrichment.get("coordinates") or []:
        try:
            return float(coordinate["latitude"]), float(coordinate["longitude"])
        except (KeyError, TypeError, ValueError):
            continue
    return None


CONTRACT_SAMPLE_FIELDS = frozenset(
    {
        "sample_accession",
        "study_accession",
        "latitude",
        "longitude",
        "geo_source",
        "environment_term",
        "collection_date",
        "source",
    }
)
LATITUDE_KEY = re.compile(r"^(lat|latitude)", re.IGNORECASE)
LONGITUDE_KEY = re.compile(r"^(lon|lng|long|longitude)", re.IGNORECASE)
DATE_KEY = re.compile(r"(collection|sampl|collect).*date|^date$", re.IGNORECASE)


def _column_name(key: str) -> str:
    """The parquet-safe name of a paper column: ``Depth (cm)`` -> ``depth_cm``."""
    text = re.sub(r"[^0-9a-z]+", "_", str(key).strip().lower())
    return text.strip("_")[:60]


def _paper_columns(paper: dict[str, Any]) -> dict[str, str]:
    """A linked row's values as columns, minus the ones the contract already names."""
    columns: dict[str, str] = {}
    for key, value in (paper or {}).items():
        name = _column_name(key)
        clean = _text(value)
        if not name or clean is None or name in CONTRACT_SAMPLE_FIELDS:
            continue
        columns[name] = clean
    return columns


def _paper_point(paper: dict[str, Any]) -> tuple[float, float] | None:
    """The coordinates a linked row states, when it states both."""
    latitude = longitude = None
    for key, value in (paper or {}).items():
        number = _number(value)
        if number is None:
            continue
        if latitude is None and LATITUDE_KEY.match(key):
            latitude = number
        elif longitude is None and LONGITUDE_KEY.match(key):
            longitude = number
    if latitude is None or longitude is None:
        return None
    if not (-90 <= latitude <= 90) or not (-180 <= longitude <= 180):
        return None
    return latitude, longitude


def _paper_date(paper: dict[str, Any]) -> str | None:
    """The collection date a linked row states (an Excel serial is converted)."""
    for key, value in (paper or {}).items():
        if not DATE_KEY.search(key):
            continue
        text = _text(value)
        if text is None:
            continue
        if text.isdigit():
            from ..enrich.linking import excel_serial_to_date

            converted = excel_serial_to_date(text)
            if converted:
                return converted
        return text
    return None


def _published_value(enrichment: dict[str, Any], field: str) -> Any:
    """A protocol value the paper states, unwrapped from its provenance record."""
    entry = (enrichment.get("protocol") or {}).get(field)
    if isinstance(entry, dict):
        return entry.get("value")
    return entry


def _aggregate(
    feature_table: FeatureTable, sample_of: dict[str, str]
) -> tuple[list[str], list[dict[str, int]]]:
    """Counts per sample, summed over the runs that carry that sample.

    The pipeline tables runs; the contract tables samples, so runs of one sample merge.
    """
    labels = {
        label: sample_of.get(label, MATE_SUFFIX.sub("", label)) for label in feature_table.samples
    }
    samples = sorted(set(labels.values()))
    index = {sample: position for position, sample in enumerate(samples)}
    per_sample: list[dict[str, int]] = [{} for _ in samples]
    for label in feature_table.samples:
        target = per_sample[index[labels[label]]]
        for fid, value in feature_table.counts[label].items():
            target[fid] = target.get(fid, 0) + int(value)
    return samples, per_sample


def _single_value(values: list[str | None]) -> str | None:
    """The one distinct non-empty value in a list, or None when there is not exactly one."""
    present = {value for value in values if value}
    return present.pop() if len(present) == 1 else None


def _modal_value(values: list[str | None]) -> str | None:
    """The most common non-empty value, ties broken by the value itself.

    A per-run region is an inference, and a study whose runs disagree is still one study: the
    modal call is what the study is, while the per-run calls stay on the runs.
    """
    counts: dict[str, int] = {}
    for value in values:
        if value:
            counts[value] = counts.get(value, 0) + 1
    if not counts:
        return None
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))[0][0]


def _target_gene(verdict: QcVerdict | None) -> str | None:
    if verdict is None or verdict.target_gene is None:
        return None
    return getattr(verdict.target_gene, "value", None) or str(verdict.target_gene)


def _top_taxa(
    feature_ids: list[str],
    taxonomy: dict[str, dict[str, str | None]],
    rank: str,
    totals: list[int],
    top: int,
) -> list[dict[str, Any]]:
    sums: dict[str, int] = {}
    for fid, value in zip(feature_ids, totals, strict=True):
        label = taxonomy[fid][rank]
        if label:
            sums[label] = sums.get(label, 0) + int(value)
    ranked = sorted(sums.items(), key=lambda kv: (-kv[1], kv[0]))[:top]
    return [{"name": name, "reads": reads} for name, reads in ranked]


def _sequence_hash(sequence: str | None) -> str | None:
    text = (sequence or "").strip()
    return hashlib.sha256(text.encode("ascii", "replace")).hexdigest() if text else None


def install_release(
    release_dir: str | Path, site_dir: str | Path, *, directory: str | None = None
) -> Path:
    """Copy the two site-consumed files into a web repo's release folder.

    The site reads `summary.json` + `manifest.json` at build time; the tables, sequences
    and checksums stay in the release directory, to be uploaded to the data store. The
    folder name is `<dataset>-<date>` unless one is given.
    """
    release_dir = Path(release_dir)
    manifest_path = formats.resolve_json(release_dir / MANIFEST_NAME)
    if not manifest_path.exists():
        raise ConfigError(f"no {MANIFEST_NAME} in {release_dir}; run publish first")
    manifest = formats.read_json(manifest_path)
    created = str(manifest.get("created_at") or date.today().isoformat())
    name = directory or f"{manifest['dataset_id']}-{created.replace('-', '')}"
    dest = Path(site_dir) / "src" / "data" / "releases" / name
    dest.mkdir(parents=True, exist_ok=True)
    for filename in (MANIFEST_NAME, "summary.json"):
        source = release_dir / filename
        if not source.exists():
            raise ConfigError(f"no {filename} in {release_dir}")
        (dest / filename).write_text(source.read_text(encoding="utf-8"), encoding="utf-8")
    return dest


def _tree_newick(run_dir: Path) -> str | None:
    """The run's tree as text, when one exists, so phylogenetic metrics can be computed."""
    for candidate in (run_dir / "tree" / "tree.nwk", run_dir / "tree" / "tree.nwk.gz"):
        if not candidate.is_file():
            continue
        try:
            if candidate.suffix == ".gz":
                import gzip

                with gzip.open(candidate, "rt", encoding="utf-8") as handle:
                    return handle.read()
            return candidate.read_text(encoding="utf-8")
        except OSError:
            return None
    return None


def _qc_reports_by_run(
    run_dir: str | Path, per_run: dict[str, str]
) -> dict[str, dict[str, Any]]:
    """QC payloads keyed by run accession, falling back to the file stem for old runs.

    A run whose reads came from a stage-suffixed file is `SRR1.trimmed.json` on disk and `SRR1`
    in the table. Keyed by stem, every lookup missed and a whole study reported 0 of 6 runs
    passed, which refuses the release.
    """
    reports: dict[str, dict[str, Any]] = {}
    known = set()
    for run, path in per_run.items():
        report_path = Path(path)
        if report_path.is_file():
            reports[run] = formats.read_json(report_path)
            known.add(report_path.stem)
    qc_dir = Path(run_dir) / "qc"
    if qc_dir.is_dir():
        for report_path in sorted(qc_dir.glob("*.json")):
            if report_path.stem not in known:
                reports.setdefault(report_path.stem, formats.read_json(report_path))
    return reports


def write_release(
    run_dir: Path,
    out_dir: Path,
    *,
    dataset_id: str | None = None,
    title: str | None = None,
    description: str = "",
    license_id: str = "CC-BY-4.0",
    license_url: str = "https://creativecommons.org/licenses/by/4.0/",
    citation: str = "",
    schema_version: str = "0.1",
    pipeline_version: str | None = None,
    raw_root: Path | None = None,
    top_taxa: int = 20,
    publication_min_reads: int = 1000,
    min_qc_pass_rate: float = 0.9,
    max_unclassified: float = 1.0,
    fail_on_warnings: tuple[str, ...] = (),
    metadata_path: str | Path | None = None,
    metadata_key: str | None = None,
) -> dict[str, Any]:
    """Convert one pipeline run directory into the contract layout. Returns the manifest."""
    run_dir = Path(run_dir)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    manifest_path = formats.resolve_json(run_dir / MANIFEST_NAME)
    if not manifest_path.exists():
        raise ConfigError(f"no run manifest at {manifest_path}")
    run_manifest = RunManifest.model_validate(formats.read_json(manifest_path))
    # One ENA study can be processed as several independent sets (different regions or
    # batches), each its own file and release. The dataset id names the release; the study
    # accession stays a separate field so the site can group the variants later.
    dataset = study_accession_from(
        dataset_id or run_manifest.dataset_id or run_manifest.study_accession
    )
    study_accession = study_accession_from(run_manifest.study_accession or dataset)
    release_title = title or dataset

    # A mixed-method study produced one table per method group (`group_tables`); there is no
    # combined table on disk. Read the groups and merge them for the sample and run views,
    # keeping each count matrix its own table with group-prefixed feature ids.
    grouped: dict[str, FeatureTable] = {}
    group_prefix: dict[str, str] = {}
    for label, recorded in run_manifest.group_tables.items():
        path = Path(recorded)
        if not path.is_absolute():
            path = run_dir / path
        if path.exists():
            grouped[label] = read_count_table(path)
            group_prefix[label] = f"{_slug(label)}:"
    if grouped:
        merged_features = []
        merged_taxonomy: dict[str, str] = {}
        merged_counts: dict[str, dict[str, int]] = {}
        for label, table in grouped.items():
            prefix = group_prefix[label]
            for feature in table.features:
                fid = prefix + feature.id
                merged_features.append(replace(feature, id=fid))
                if feature.id in table.taxonomy:
                    merged_taxonomy[fid] = table.taxonomy[feature.id]
            for sample, counts in table.counts.items():
                merged_counts[sample] = {prefix + fid: value for fid, value in counts.items()}
        feature_table = FeatureTable(
            features=merged_features,
            samples=sorted(merged_counts),
            counts=merged_counts,
            taxonomy=merged_taxonomy,
        )
    else:
        feature_table = read_count_table(_counts_path(run_dir, run_manifest))
    run_rows, sample_rows = _metadata_rows(run_dir, run_manifest.study_accession)
    enrichment = _enrichment(run_dir, run_manifest.study_accession)
    published_point = _published_point(enrichment)
    linked_samples = enrichment.get("samples") or {}
    published_primers = _published_value(enrichment, "primers") or []
    published_region = _published_value(enrichment, "subfragment")

    # The count table is keyed by run accession; the contract wants samples. Resolve each
    # run through the ingest table, then aggregate, so two runs of one sample merge.
    sample_of = {run: _text(row.get("sample_accession")) or run for run, row in run_rows.items()}
    samples, per_sample = _aggregate(feature_table, sample_of)

    # QC-2: negative/blank controls are evidence, not data. Detect them, label them in
    # samples.parquet, exclude their reads from the count table and the totals, and estimate
    # contamination from what the controls carry (kept in the release as evidence).
    control_samples = [sample for sample in samples if _is_control(sample_rows.get(sample, {}))]
    control_set = set(control_samples)
    control_features: set[str] = set()
    kept_features: set[str] = set()
    control_reads = 0
    for sample, counts in zip(samples, per_sample, strict=True):
        if sample in control_set:
            control_reads += sum(counts.values())
            control_features |= set(counts)
        else:
            kept_features |= set(counts)

    feature_ids = [feature.id for feature in feature_table.features]
    position = {fid: index for index, fid in enumerate(feature_ids)}
    taxonomy = {fid: split_taxonomy(feature_table.taxonomy.get(fid, "")) for fid in feature_ids}

    totals = [0] * len(feature_ids)
    sample_totals: list[int] = []
    for sample, counts in zip(samples, per_sample, strict=True):
        if sample in control_set:
            continue
        sample_totals.append(sum(counts.values()))
        for fid, value in counts.items():
            totals[position[fid]] += int(value)
    reads = sum(sample_totals)
    non_control_samples = [sample for sample in samples if sample not in control_set]

    runs = sorted(feature_table.samples)
    verdicts = run_manifest.verdicts
    # Method cohorts: a study may mix primer sets and regions, and averaging across them
    # compares unlike things. One table is still written (splitting would fragment a study),
    # but every run carries its method group and the summary states the mixture.
    cohort = cohorts.cohort_report(verdicts.values())
    method_group_of = {run: key.label for key, runs_ in cohort.groups.items() for run in runs_}
    qc_reports = _qc_reports_by_run(run_dir, run_manifest.per_run or {})

    # Which samples this release carries, and which it drops. A sample below the publication
    # depth floor, or one whose every run failed its own quality gate, is excluded and named
    # with the reason; the rest of the study still releases. Refusing the whole study over one
    # stub run kept studies out of the release set entirely: PRJEB102573 has runs with 2, 3 and
    # 5 reads, and PRJEB100783 tossed 40 runs and was still refused at the gate.
    failed_runs = {
        run
        for run, report in qc_reports.items()
        if (report.get("gate") or {}).get("passed") is False
    }
    runs_of_sample: dict[str, list[str]] = {}
    for run in sorted(feature_table.samples):
        runs_of_sample.setdefault(sample_of.get(run, run), []).append(run)
    kept_samples: list[str] = []
    kept_totals: list[int] = []
    excluded_samples: list[dict[str, Any]] = []
    for sample, total in zip(non_control_samples, sample_totals, strict=True):
        if total < publication_min_reads:
            excluded_samples.append(
                {
                    "sample_accession": sample,
                    "reads": total,
                    "reason": f"below the {publication_min_reads}-read depth floor",
                }
            )
            continue
        runs_here = runs_of_sample.get(sample, [])
        if runs_here and all(run in failed_runs for run in runs_here):
            excluded_samples.append(
                {
                    "sample_accession": sample,
                    "reads": total,
                    "reason": "every run of this sample failed its own quality gate",
                }
            )
            continue
        kept_samples.append(sample)
        kept_totals.append(total)
    released_set = set(kept_samples)
    released_runs = [
        run for run in sorted(feature_table.samples) if sample_of.get(run, run) in released_set
    ]
    # samples.parquet carries the released samples and the controls (they are evidence, labelled),
    # and the contract compares summary counts against those rows, so the count is the rows.
    release_sample_rows = [
        sample for sample in samples if sample in released_set or sample in control_set
    ]
    # The summary's totals are compared against the tables by the contract, so they are rebuilt
    # over the released samples: a sample the depth floor excluded is not in the tables.
    totals = [0] * len(feature_ids)
    for sample in kept_samples:
        for fid, value in per_sample[samples.index(sample)].items():
            totals[position[fid]] += int(value)
    reads = sum(kept_totals)

    def run_field(run: str, field: str) -> str | None:
        return _text(run_rows.get(run, {}).get(field))

    # Verdicts carry the gene and region for pipeline runs; an imported table carries them
    # as columns instead. Either way a table value fills a gap, it does not override a call.
    gene = (
        _single_value([_target_gene(verdicts.get(run)) for run in runs])
        or _single_value([run_field(run, "target_gene") for run in runs])
        or "16S"
    )
    run_regions = [
        verdicts[run].subfragment if run in verdicts else run_field(run, "region") for run in runs
    ]
    # A unanimous measured call wins; the paper's declared region fills a gap (it states the
    # design, so it is evidence for the study rather than one run); the modal call covers a
    # study whose runs disagree on an inferred region.
    region = _single_value(run_regions) or published_region or _modal_value(run_regions)

    # features.parquet: one row per feature, taxonomy split into ranks.
    feature_columns: dict[str, list[Any]] = {
        "feature_id": feature_ids,
        "sequence_hash": [_sequence_hash(feature.sequence) for feature in feature_table.features],
    }
    for rank in RANKS:
        feature_columns[rank] = [taxonomy[fid][rank] for fid in feature_ids]
    # The SINTAX bootstrap per rank, when the run kept it: a consumer can then filter a weak
    # assignment with its own cutoff rather than ours.
    if feature_table.taxonomy_confidence:
        for rank in RANKS:
            feature_columns[f"{rank}_confidence"] = [
                (feature_table.taxonomy_confidence.get(fid) or {}).get(rank) for fid in feature_ids
            ]
    feature_columns["assignment"] = [_text(feature_table.taxonomy.get(fid)) for fid in feature_ids]
    # Mitochondria and chloroplast reads are bacterial and eukaryotic organelle DNA, not the
    # community under study, and on 16S they can dominate a soil or plant-associated library.
    # They are marked, never removed, for the same reason contaminants are: a release that
    # silently deletes reads cannot be audited, and organelle abundance is itself a finding.
    feature_columns["organelle"] = [
        organelle_of(taxonomy[fid]) for fid in feature_ids
    ]
    feature_columns["target_gene"] = [gene] * len(feature_ids)
    feature_columns["region"] = [region] * len(feature_ids)
    # Attribute every feature to its method group (its primer set and region), because the
    # primer set is a batch effect: features from different groups are not comparable.
    if grouped:
        feature_columns["method_group"] = [
            next(
                (label for label in grouped if fid.startswith(group_prefix[label])),
                None,
            )
            for fid in feature_ids
        ]
    else:
        single = cohort.dominant.label if cohort.dominant else None
        feature_columns["method_group"] = [single] * len(feature_ids)
    # A feature that is more prevalent in the controls than in the samples is the classic
    # contaminant signature (the decontam prevalence rule). It is flagged and counted, never
    # removed: the counts stay exactly as the pipeline produced them, and the release says
    # which features a consumer may want to reconsider. A study with no controls gets two
    # zero columns and no flags, rather than a claim either way.
    control_positions = [index for index, sample in enumerate(samples) if sample in control_set]
    sample_positions = [index for index, sample in enumerate(samples) if sample not in control_set]
    control_prevalence = [
        round(
            sum(1 for index in control_positions if per_sample[index].get(fid))
            / len(control_positions),
            4,
        )
        if control_positions
        else 0.0
        for fid in feature_ids
    ]
    sample_prevalence = [
        round(
            sum(1 for index in sample_positions if per_sample[index].get(fid))
            / len(sample_positions),
            4,
        )
        if sample_positions
        else 0.0
        for fid in feature_ids
    ]
    contaminant_flags = [
        position
        for position in range(len(feature_ids))
        if control_positions
        and control_prevalence[position] >= CONTAMINANT_PREVALENCE
        and control_prevalence[position] > sample_prevalence[position]
    ]
    contaminant_set = set(contaminant_flags)
    feature_columns["control_prevalence"] = control_prevalence
    feature_columns["sample_prevalence"] = sample_prevalence
    feature_columns["flagged_contaminant"] = [
        position in contaminant_set for position in range(len(feature_ids))
    ]
    _write_parquet(out / "features.parquet", feature_columns)

    # C.9 data exchange: the same taxonomy as a plain, gzipped TSV. BIOM carries the counts,
    # and the tools a collection is combined in (QIIME 2's taxonomy import, mothur, a
    # spreadsheet) read a TSV and not parquet, so the labels ship beside the matrix.
    taxonomy_header = ["feature_id", "sequence_hash", *RANKS, "assignment"]
    # Release files keep the default level: this is a file a consumer downloads, unlike the
    # intermediates whose speed was costing minutes per run.
    with gzip.open(out / "taxonomy.tsv.gz", "wt", encoding="utf-8", compresslevel=6) as handle:
        handle.write("\t".join(taxonomy_header) + "\n")
        for feature_index in range(len(feature_ids)):
            handle.write(
                "\t".join(
                    ""
                    if feature_columns[name][feature_index] is None
                    else str(feature_columns[name][feature_index])
                    for name in taxonomy_header
                )
                + "\n"
            )

    # runs.parquet: one row per run. read_count is the mapped reads the table carries.
    run_columns: dict[str, list[Any]] = {
        "run_accession": [],
        "sample_accession": [],
        "instrument_model": [],
        "library_layout": [],
        "read_count": [],
        "target_gene": [],
        "region": [],
        "primers": [],
        "source": [],
        "identity": [],
        "identity_method": [],
        "primer_state": [],
        "read_source": [],
        "trim_status": [],
        "trim_reason": [],
        "trim_reads_changed": [],
        "trim_residual_rate": [],
        "orientation_flipped": [],
        "orientation_unoriented": [],
        "qc_passed": [],
        "qc_warned": [],
        "qc_failed": [],
        "method_group": [],
    }
    # Every column the ingest mapping kept (its drop list already removed the fields we
    # decided were not useful), especially the custom ones. Nothing else is discarded.
    run_metadata_names = sorted(
        {name for row in run_rows.values() for name in row} - set(run_columns)
    )
    run_metadata_values: dict[str, list[Any]] = {name: [] for name in run_metadata_names}
    for run in runs:
        row = run_rows.get(run, {})
        verdict = verdicts.get(run)
        report = qc_reports.get(run, {})
        identity = report.get("identity") or {}
        if sample_of.get(run, MATE_SUFFIX.sub("", run)) not in released_set:
            continue
        run_columns["run_accession"].append(run)
        run_columns["source"].append(_text(row.get("source")))
        run_columns["sample_accession"].append(sample_of.get(run, MATE_SUFFIX.sub("", run)))
        run_columns["instrument_model"].append(_text(row.get("instrument_model")))
        run_columns["library_layout"].append(_text(row.get("library_layout")))
        run_columns["read_count"].append(sum(feature_table.counts.get(run, {}).values()))
        run_columns["target_gene"].append(
            _target_gene(verdict) or run_field(run, "target_gene") or gene
        )
        run_columns["region"].append(
            (verdict.subfragment if verdict else run_field(run, "region")) or published_region
        )
        from_verdict = list(verdict.primers) if verdict and verdict.primers else []
        run_columns["primers"].append(from_verdict or list(published_primers))
        run_columns["identity"].append(_text(identity.get("call")))
        run_columns["identity_method"].append(_text(identity.get("method")))
        run_columns["primer_state"].append(_text(report.get("primer_state")))
        # Which file this run's reads came from, and what the trim stage did with them. Empty
        # only for runs processed before these fields existed, so a reader can tell old from
        # skipped instead of guessing.
        input_path = run_manifest.read_inputs.get(run, "")
        run_columns["read_source"].append(_read_source_of(input_path) if input_path else None)
        decision = report.get("trim_decision") or {}
        run_columns["trim_status"].append(_text(decision.get("status")))
        run_columns["trim_reason"].append(_text(decision.get("reason")))
        run_columns["trim_reads_changed"].append(decision.get("reads_changed"))
        run_columns["trim_residual_rate"].append(decision.get("residual_primer_rate"))
        orientation = report.get("orientation_normalisation") or {}
        run_columns["orientation_flipped"].append(orientation.get("flipped"))
        run_columns["orientation_unoriented"].append(orientation.get("unoriented"))
        gate_checks = (report.get("gate") or {}).get("checks") or []
        run_columns["qc_passed"].append((report.get("gate") or {}).get("passed"))
        # Warnings do not fail a run, but a consumer has to be able to see them.
        run_columns["qc_warned"].append(
            sum(1 for check in gate_checks if check.get("status") == "warn")
        )
        run_columns["qc_failed"].append(
            sum(1 for check in gate_checks if check.get("status") == "fail")
        )
        run_columns["method_group"].append(method_group_of.get(run))
        for name in run_metadata_names:
            run_metadata_values[name].append(_text(row.get(name)))
    _write_parquet(out / "runs.parquet", {**run_columns, **run_metadata_values})

    # samples.parquet: one row per sample. Coordinates come from the ingest table only.
    sample_columns: dict[str, list[Any]] = {
        "sample_accession": [],
        "study_accession": [],
        "latitude": [],
        "longitude": [],
        "geo_source": [],
        "environment_term": [],
        "collection_date": [],
        "source": [],
        "is_control": [],
        "env_broad_scale": [],
        "env_local_scale": [],
        "env_medium": [],
        # The controlled MIxS-lite term and its ENVO id, filled only when the text is
        # recognisable; the raw value stays in environment_term.
        "env_term": [],
        "env_term_id": [],
        "geo_loc_name": [],
        "depth": [],
    }
    # Columns the paper adds per sample (depth, altitude, its own location string...), unioned
    # over the linked rows so every sample gets the same shape.
    sample_metadata_names = sorted(
        {name for row in sample_rows.values() for name in row} - set(sample_columns)
    )
    sample_metadata_values: dict[str, list[Any]] = {name: [] for name in sample_metadata_names}
    # The statistics behind each sample's verdict travel with the sample, so a consumer can
    # re-apply their own thresholds instead of trusting a boolean (2026-09-23).
    qc_stat_columns: dict[str, list[Any]] = {name: [] for name in QC_STAT_COLUMNS}
    paper_columns = {sample: _paper_columns(linked_samples.get(sample, {})) for sample in samples}
    extra_names = sorted({name for columns in paper_columns.values() for name in columns})
    extra_values: dict[str, list[Any]] = {name: [] for name in extra_names}

    for sample in samples:
        # Controls stay (they are evidence, labelled), released samples stay, and a sample the
        # depth floor or a failed run excluded is not in the release at all.
        if sample not in released_set and sample not in control_set:
            continue
        row = sample_rows.get(sample, {})
        paper = linked_samples.get(sample, {})
        lat, lon = _point(row)
        geo_source = "metadata" if lat is not None and lon is not None else "none"
        if lat is None or lon is None:
            # The archive carried no coordinates; the paper's own row did, or the study's
            # single paper coordinate does. Either way the release says which.
            paper_point = _paper_point(paper) or published_point
            if paper_point is not None:
                lat, lon = paper_point
                geo_source = "publication"
        sample_columns["sample_accession"].append(sample)
        sample_columns["study_accession"].append(study_accession)
        sample_columns["is_control"].append(sample in control_set)
        sample_columns["source"].append(_text(row.get("source")))
        sample_columns["latitude"].append(lat)
        sample_columns["longitude"].append(lon)
        sample_columns["geo_source"].append(geo_source if lat is not None else "none")
        sample_columns["environment_term"].append(_environment(row))
        sample_columns["env_broad_scale"].append(
            _first(row, ("environment_biome", "environmental_medium", "environment_material"))
        )
        sample_columns["env_local_scale"].append(
            _first(
                row,
                (
                    "local_environmental_context",
                    "environment_feature",
                    "environment_material",
                    "environment_biome",
                ),
            )
        )
        sample_columns["env_medium"].append(
            _first(
                row,
                (
                    "environmental_medium",
                    "environment_material",
                    "isolation_source",
                    "environment_biome",
                ),
            )
        )
        # C.9: the controlled term for the environment, from the same candidates the
        # standard fields use. `vocab` matches exactly or on a whole-word phrase and
        # returns None otherwise, so an unrecognised sample keeps null columns rather
        # than a guess (the raw text stays in environment_term either way).
        controlled = vocab.match(
            sample_columns["environment_term"][-1],
            sample_columns["env_broad_scale"][-1],
            sample_columns["env_local_scale"][-1],
            sample_columns["env_medium"][-1],
        )
        sample_columns["env_term"].append(controlled.label if controlled else None)
        sample_columns["env_term_id"].append(controlled.curie if controlled else None)
        sample_columns["geo_loc_name"].append(_text(row.get("country")))
        sample_columns["depth"].append(_text(row.get("depth")))
        sample_columns["collection_date"].append(
            _text(row.get("collection_date")) or _paper_date(paper)
        )
        for name in extra_names:
            extra_values[name].append(paper_columns[sample].get(name))
        for name in sample_metadata_names:
            sample_metadata_values[name].append(_text(row.get(name)))
        # One run per sample is enough for the statistics: they describe the sample's reads,
        # and a sample whose runs disagree is already surfaced by the per-run table.
        qc_run = (runs_of_sample.get(sample) or [None])[0]
        if qc_run is None:
            stats = dict.fromkeys(QC_STAT_COLUMNS)
        else:
            report_for_stats = dict(qc_reports.get(qc_run, {}))
            if qc_run in run_manifest.read_inputs:
                report_for_stats["engine_input"] = run_manifest.read_inputs[qc_run]
            stats = qc_stats_from(report_for_stats, verdicts.get(qc_run))
        for name in QC_STAT_COLUMNS:
            qc_stat_columns[name].append(stats.get(name))
    # Design variables come from the submitter's own labels, which otherwise survive only as
    # free text in one column and get re-parsed by every downstream analysis. Derive them once
    # here so a grouping is a column with evidence, not a regex in three different scripts.
    label_of = {
        sample: (
            _text(sample_rows.get(sample, {}).get("sample_label"))
            or _text(sample_rows.get(sample, {}).get("title"))
            or sample
        )
        for sample in samples
    }
    design = derive_design(label_of)
    # One value per row of samples.parquet, which is release_sample_rows: the loop above
    # skips excluded samples, so deriving these over the full `samples` list made the column
    # longer than the frame and pyarrow refused the table.
    design_columns = {
        "design_group": [design["designs"][s]["group"] for s in release_sample_rows],
        "design_amendment": [design["designs"][s]["amendment"] for s in release_sample_rows],
        "design_rate": [design["designs"][s]["rate"] for s in release_sample_rows],
        "design_replicate": [design["designs"][s]["replicate"] for s in release_sample_rows],
    }
    sample_frame = {
        **sample_columns,
        **extra_values,
        **sample_metadata_values,
        **qc_stat_columns,
        **design_columns,
    }
    manual_record: dict[str, Any] | None = None
    if metadata_path is not None:
        sample_frame, manual_record = merge_manual_metadata(
            sample_frame, metadata_path, key=metadata_key
        )
        kept = out / "metadata" / "manual" / Path(metadata_path).name
        kept.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(metadata_path, kept)
        manual_record["kept_as"] = str(kept.relative_to(out))
    _write_parquet(out / "samples.parquet", sample_frame)

    # Keep the evidence with the release: the raw ingest tables and the per-run QC reports.
    # Copied before the file list is built, so the manifest lists and hashes them, and a
    # consumer can go sample -> run -> every measured statistic without the run directory.
    for name in ("metadata", "qc"):
        source_dir = run_dir / name
        if source_dir.is_dir():
            target_dir = out / name
            target_dir.mkdir(parents=True, exist_ok=True)
            for item in sorted(source_dir.glob("*.json")):
                shutil.copy2(item, target_dir / item.name)

    # The raw records (every level as fetched), so the release is self-contained and the
    # original is recoverable where the pipeline no longer exists.
    if raw_root is not None and raw_root.is_dir():
        if (raw_root / "index.json").is_file():
            # The metadata directory exists only when the run directory had metadata to copy
            # above, and a run built from local reads has none: the index copy then failed with
            # FileNotFoundError and took the whole release with it (found on thar, 2026-09-15).
            (out / "metadata").mkdir(parents=True, exist_ok=True)
            shutil.copy2(raw_root / "index.json", out / "metadata" / "raw-index.json")
        for accession in [study_accession, *runs]:
            source_dir = raw_root / accession
            if not source_dir.is_dir():
                continue
            target_dir = out / "metadata" / "raw" / accession
            target_dir.mkdir(parents=True, exist_ok=True)
            for item in sorted(source_dir.iterdir()):
                if item.is_file():
                    shutil.copy2(item, target_dir / item.name)

    _write_parquet(
        out / "studies.parquet",
        {
            "study_accession": [study_accession],
            "dataset_id": [dataset],
            "title": [release_title],
            "sample_count": [len(samples)],
            "run_count": [len(runs)],
            "target_gene": [gene],
            "region": [region],
        },
    )

    # tables/<study>.parquet: the count matrix as non-zero (sample_index, feature_index, count).
    # The row index must be the row in samples.parquet, which is the filtered
    # `release_sample_rows` list, not the position in the unfiltered `samples` list. Writing
    # the unfiltered position shifted every row whenever a sample was excluded and made the
    # table silently disagree with the metadata: on PRJEB21351 the shift was 104 rows,
    # controls and depth failures, and soil pH correlated with nothing as a result.
    row_of = {sample: row for row, sample in enumerate(release_sample_rows)}
    rows_index: list[int] = []
    cols_index: list[int] = []
    values: list[int] = []
    for sample in release_sample_rows:
        counts = per_sample[samples.index(sample)]
        if sample not in released_set:
            continue
        for fid, value in counts.items():
            if not value:
                continue
            rows_index.append(row_of[sample])
            cols_index.append(position[fid])
            values.append(int(value))
    table_paths: list[str] = []
    if grouped:
        # One table per method group, over the same sample index as samples.parquet.
        for label, table in grouped.items():
            prefix = group_prefix[label]
            group_rows: list[int] = []
            group_cols: list[int] = []
            group_values: list[int] = []
            for run_position, sample in enumerate(feature_table.samples):
                resolved = sample_of.get(sample, MATE_SUFFIX.sub("", sample))
                if resolved not in released_set or resolved not in row_of:
                    continue
                for fid, value in table.counts.get(sample, {}).items():
                    if not value:
                        continue
                    group_rows.append(row_of[resolved])
                    group_cols.append(position[prefix + fid])
                    group_values.append(int(value))
            relative = f"tables/{dataset}.{_slug(label)}.parquet"
            _write_parquet(
                out / relative,
                {"sample_index": group_rows, "feature_index": group_cols, "count": group_values},
            )
            table_paths.append(relative)
    else:
        _write_parquet(
            out / "tables" / f"{dataset}.parquet",
            {"sample_index": rows_index, "feature_index": cols_index, "count": values},
        )
        table_paths.append(f"tables/{dataset}.parquet")

    # A reader should never have to infer which sample a row is. This mapping is written next
    # to the tables and checked by the validator.
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "tables" / "sample_index.tsv").write_text(
        "sample_index\tsample_accession\n"
        + "".join(f"{index}\t{sample}\n"
                  for index, sample in enumerate(release_sample_rows))
    )

    # BIOM v2.1: the same matrices in the exchange format QIIME 2, phyloseq and mothur read.
    # Rows are features with the ranked taxonomy, columns the samples (controls excluded).
    biom_taxonomy = {fid: [taxonomy[fid][rank] for rank in RANKS] for fid in feature_ids}
    biom_paths: list[tuple[str, str]] = []
    if grouped:
        for label, table in grouped.items():
            prefix = group_prefix[label]
            group_features = [f"{prefix}{feature.id}" for feature in table.features]
            local = {fid: index for index, fid in enumerate(group_features)}
            biom_data = [
                (local[prefix + fid], run_position, int(value))
                for run_position, run in enumerate(table.samples)
                for fid, value in table.counts.get(run, {}).items()
                if value and prefix + fid in local
            ]
            name = f"tables/{dataset}.{_slug(label)}.biom.gz"
            write_biom(
                out / name,
                dataset_id=dataset,
                feature_ids=group_features,
                taxonomy=biom_taxonomy,
                column_ids=list(table.samples),
                data=biom_data,
                generated_by=f"ampliconflow {__version__}",
            )
            biom_paths.append((label, name))
    else:
        kept_index = {sample: index for index, sample in enumerate(kept_samples)}
        biom_data = [
            (position[fid], kept_index[samples[sample_position]], int(value))
            for sample_position, counts in enumerate(per_sample)
            if samples[sample_position] in kept_index
            for fid, value in counts.items()
            if value
        ]
        name = f"tables/{dataset}.biom.gz"
        write_biom(
            out / name,
            dataset_id=dataset,
            feature_ids=feature_ids,
            taxonomy=biom_taxonomy,
            column_ids=kept_samples,
            data=biom_data,
            generated_by=f"ampliconflow {__version__}",
        )
        biom_paths.append(("", name))

    # sequences/<study>.fasta.gz: the representative sequences, one feature per record.
    sequences_written = any(feature.sequence for feature in feature_table.features)
    sequence_paths: list[str] = []
    if sequences_written:
        (out / "sequences").mkdir(parents=True, exist_ok=True)
        for label, table in (grouped if grouped else {"": feature_table}).items():
            name = f"{dataset}.{_slug(label)}.fasta.gz" if label else f"{dataset}.fasta.gz"
            path = out / "sequences" / name
            prefix = group_prefix.get(label, "")
            with gzip.open(path, "wt", encoding="utf-8") as handle:
                for feature in table.features:
                    if feature.sequence:
                        handle.write(f">{prefix}{feature.id}\n{feature.sequence}\n")
            sequence_paths.append(f"sequences/{name}")

    # Chart-ready series, so the first page view needs no table query (webapp-plan).
    ranked = sorted(
        ((fid, value) for fid, value in zip(feature_ids, totals, strict=True) if value),
        key=lambda kv: (-kv[1], kv[0]),
    )
    # A method group whose features are almost all unassignable is not community data. The
    # rows stay in the release as evidence, and they are marked unusable and kept out of the
    # download list so a consumer does not pick them up by accident.
    group_totals: dict[str, list[int]] = {}
    for group, phylum in zip(feature_columns["method_group"], feature_columns["phylum"],
                             strict=False):
        if not group:
            continue
        bucket = group_totals.setdefault(str(group), [0, 0])
        bucket[0] += 1
        if phylum and str(phylum) not in ("nan", "None"):
            bucket[1] += 1
    unusable = {name: {"features": total, "with_phylum": known,
                       "share": round(known / total, 4) if total else 0.0}
                for name, (total, known) in group_totals.items()
                if total and known / total < 0.2}
    feature_columns["usable"] = [
        str(group) not in unusable if group else True
        for group in feature_columns["method_group"]
    ]
    summary: dict[str, Any] = {
        "dataset_id": dataset,
        "title": release_title,
        "study_accession": study_accession,
        "created_at": run_manifest.created_at.date().isoformat()
        if run_manifest.created_at
        else date.today().isoformat(),
        "counts": {
            "studies": 1,
            "samples": len(release_sample_rows),
            "runs": len(released_runs),
            "features": len(feature_ids),
            "reads": reads,
        },
        "features_nonzero": sum(1 for value in totals if value > 0),
        # The depth floor that QC-6 judges (`min_reads_per_sample`) is read off the samples
        # that are actually in this matrix. A sample whose run went into another method group
        # has no column here at all, and counting it as a zero-read sample refused the whole
        # study (PRJEB2206, 2026-10-06: one 454 run of 17 sat in a group below 10 percent and
        # the release was refused for a sample that was never shallow). The samples absent
        # from this matrix are named, so the fact is recorded rather than hidden.
        "reads_per_sample": {
            "min": min(kept_totals) if kept_totals else 0,
            "median": int(statistics.median(kept_totals)) if kept_totals else 0,
            "max": max(kept_totals) if kept_totals else 0,
        },
        # Named beside the depth, not inside it: these samples have no column in this matrix
        # (their runs sit in another method group), so they are not shallow, they are absent.
        "samples_absent_from_matrix": sorted(set(samples) - set(kept_samples)),
        "sample_reads": [
            {"sample_accession": sample, "reads": total}
            for sample, total in sorted(
                zip(kept_samples, kept_totals, strict=True), key=lambda kv: (-kv[1], kv[0])
            )
        ],
        "rank_abundance": [
            {"feature_id": fid, "reads": value, "genus": taxonomy[fid]["genus"]}
            for fid, value in ranked[:RANK_ABUNDANCE_CAP]
        ],
        "rank_abundance_features": len(ranked),
        "top_phylum": _top_taxa(feature_ids, taxonomy, "phylum", totals, top_taxa),
        "top_genus": _top_taxa(feature_ids, taxonomy, "genus", totals, top_taxa),
        "downloads": [
            *(
                [
                    {"label": f"Count table ({label})", "path": path}
                    for label, path in zip(grouped, table_paths, strict=False)
                    if label not in unusable
                ]
                if grouped
                else [{"label": "Count table", "path": f"tables/{dataset}.parquet"}]
            ),
            *[
                {
                    "label": f"Count table, BIOM ({label})" if label else "Count table, BIOM",
                    "path": path,
                }
                for label, path in biom_paths
                if label not in unusable
            ],
            {"label": "Taxonomy", "path": "features.parquet"},
            {"label": "Taxonomy (TSV)", "path": "taxonomy.tsv.gz"},
            {"label": "Sample metadata", "path": "samples.parquet"},
            {"label": "Run metadata", "path": "runs.parquet"},
            *(
                [
                    {"label": f"Sequences ({path.rsplit(chr(46), 2)[-2]})", "path": path}
                    for path in sequence_paths
                ]
                if sequence_paths
                else []
            ),
            {"label": "Manifest", "path": "manifest.json"},
        ],
    }

    if unusable:
        summary["unusable_method_groups"] = [
            {"method_group": name, **row,
             "reason": "fewer than 20 percent of its features carry a phylum; kept in the "
                       "release as evidence and excluded from the downloads"}
            for name, row in sorted(unusable.items())
        ]
    # QC-5: how much went unclassified per rank, and the cutoff that decided it, so a
    # consumer can judge the labels rather than trust them.
    taxonomy_block: dict[str, Any] = {}
    if feature_ids:
        unclassified: dict[str, Any] = {}
        for rank in RANKS:
            missing_features = sum(1 for fid in feature_ids if not taxonomy[fid][rank])
            missing_reads = sum(
                int(value)
                for fid, value in zip(feature_ids, totals, strict=True)
                if not taxonomy[fid][rank]
            )
            unclassified[rank] = {
                "features": missing_features,
                "features_share": round(missing_features / len(feature_ids), 4),
                "reads": missing_reads,
                "reads_share": round(missing_reads / reads, 4) if reads else 0.0,
            }
        taxonomy_block = {
            "sintax_cutoff": (run_manifest.processing or {}).get("sintax_cutoff"),
            "unclassified": unclassified,
            "flagged": unclassified["domain"]["features_share"] > 0.5,
        }
    summary["taxonomy"] = taxonomy_block

    # Per-sample diversity, so a consumer does not have to recompute the usual community
    # summary from the table before asking anything of it. Richness is the features with a
    # nonzero count in that sample; Shannon uses the sample's own proportions; evenness is
    # Shannon over its maximum, so a sample with one feature scores 0 and a perfectly even one
    # scores 1. Computed over the released samples only, from the same counts the tables carry.
    diversity: dict[str, dict[str, float]] = {}
    for sample_position, counts in enumerate(per_sample):
        sample = samples[sample_position]
        if sample not in released_set:
            continue
        observed = [value for value in counts.values() if value]
        reads_here = sum(observed)
        richness = len(observed)
        if not reads_here:
            diversity[sample] = {"richness": 0, "shannon": 0.0, "evenness": 0.0}
            continue
        entropy = -sum((value / reads_here) * math.log(value / reads_here) for value in observed)
        diversity[sample] = {
            "richness": richness,
            "shannon": round(entropy, 4),
            "evenness": round(entropy / math.log(richness), 4) if richness > 1 else 0.0,
        }
    # Faith's phylogenetic diversity, from the tree that ships with this release, for the same
    # samples. The table cannot say how much of the tree a sample spans, and that is what a
    # phylogenetic comparison needs; the tree is already here, so the number goes with it.
    tree_text = None
    tree_path = run_dir / "tree" / "tree.nwk"
    if tree_path.is_file():
        try:
            tree_text = tree_path.read_text(encoding="utf-8")
        except OSError:
            tree_text = None
    if tree_text:
        from ..tree import faith_pd, tree_length

        try:
            total_tree = tree_length(tree_text)
        except ValueError:
            total_tree = 0.0
        for sample_position, counts in enumerate(per_sample):
            sample = samples[sample_position]
            if sample not in released_set or sample not in diversity:
                continue
            present = {fid: value for fid, value in counts.items() if value}
            try:
                pd = faith_pd(tree_text, present)
            except ValueError:
                continue
            entry = diversity[sample]
            entry["faith_pd"] = pd
            if total_tree:
                entry["faith_pd_share"] = round(pd / total_tree, 4)

    if diversity:
        method = "richness (features with a nonzero count), Shannon (natural log), Pielou evenness"
        if any("faith_pd" in entry for entry in diversity.values()):
            method += (
                ", Faith's phylogenetic diversity (from tree/tree.nwk, "
                "as a share of the whole tree)"
            )
        summary["diversity"] = {"method": method, "samples": diversity}

    # How far each sample's curve has run, so a consumer can see which samples are too shallow
    # to compare. Chao1 estimates the richness the sample implies, and Good's coverage says how
    # much of that richness the sample actually saw. The suggested depth is the read count a
    # rarefaction should stop at: the 10th percentile of the released samples, never below the
    # depth floor.
    adequacy: dict[str, dict[str, Any]] = {}
    released_totals: list[int] = []
    for sample_position, counts in enumerate(per_sample):
        sample = samples[sample_position]
        if sample not in released_set:
            continue
        observed = [value for value in counts.values() if value]
        total_here = sum(observed)
        if not total_here:
            continue
        released_totals.append(total_here)
        singletons = sum(1 for value in observed if value == 1)
        doubletons = sum(1 for value in observed if value == 2)
        richness = len(observed)
        if doubletons:
            chao1 = richness + (singletons * singletons) / (2 * doubletons)
        else:
            chao1 = richness + (singletons * (singletons - 1)) / 2
        adequacy[sample] = {
            "reads": total_here,
            "richness": richness,
            "singletons": singletons,
            "chao1": round(chao1, 2),
            "chao1_share": round(richness / chao1, 4) if chao1 else 1.0,
            "good_coverage": round(1 - (singletons / total_here), 4),
        }
    if adequacy:
        ordered = sorted(released_totals)
        suggested = ordered[max(0, int(len(ordered) * 0.1) - 1)] if ordered else 0
        suggested = max(suggested, int(publication_min_reads or 0))
        summary["rarefaction"] = {
            "method": "Chao1 richness estimate and Good's coverage per sample; the suggested "
            "depth is the 10th-percentile read count, never below the depth floor",
            "suggested_depth": suggested,
            "shallowest_sample": min(released_totals) if released_totals else 0,
            "samples": adequacy,
        }

    # QC-6: a publication depth floor, separate from the QC floor, with the samples below
    # it named, so a consumer can drop shallow samples by a rule instead of a guess.
    summary["depth_floor"] = publication_min_reads
    # MIxS-lite: the environment, date and coordinate fields named the way the standards name
    # them, so a consumer can join without guessing which archive column means what. The terms
    # are passed through as the source carries them, NOT remapped to ENVO identifiers.
    summary["mixs"] = {
        "profile": "MIxS-lite",
        "fields": {
            "env_broad_scale": "environment_biome | environmental_medium | environment_material",
            "env_local_scale": (
                "local_environmental_context | environment_feature | environment_material"
            ),
            "env_medium": "environmental_medium | environment_material | isolation_source",
            "geo_loc_name": "country",
            "depth": "depth",
            "collection_date": "collection_date (archive or paper)",
            "latitude": "latitude (archive or paper)",
            "longitude": "longitude (archive or paper)",
        },
        "note": (
            "environment_term is the source text; env_term/env_term_id carry the ENVO term "
            "when the text is recognised, and stay null when it is not"
        ),
    }
    # The controlled vocabulary applied: how many samples it recognised and how many it
    # left unknown. The unknown count is the point of the block: it says how far the
    # vocabulary reaches, rather than hiding the gap behind a guess.
    recognised = sum(1 for value in sample_columns["env_term"] if value)
    summary["mixs"]["vocabulary"] = {
        "source": "ENVO, by exact label resolved against EBI OLS on 2026-09-16",
        "terms": len(vocab.TERMS),
        "samples": len(sample_columns["env_term"]),
        "mapped": recognised,
        "share": round(recognised / len(sample_columns["env_term"]), 4)
        if sample_columns["env_term"]
        else 0.0,
        "note": "recognised text only; anything else is left unknown, never guessed",
    }
    shared_features = len(control_features & kept_features)
    summary["controls"] = {
        "samples": control_samples,
        "reads": control_reads,
        "features": len(control_features),
        "shared_features": shared_features,
        "contamination_estimate": round(control_reads / (control_reads + reads), 4)
        if (control_reads + reads)
        else 0.0,
    }
    if control_positions:
        summary["contamination_by_feature"] = {
            "rule": f"prevalence in the controls >= {CONTAMINANT_PREVALENCE} and greater than "
            "in the samples (the decontam prevalence rule); flagged, never removed",
            "controls": len(control_positions),
            "features": len(feature_ids),
            "features_flagged": len(contaminant_flags),
            "features_flagged_share": round(len(contaminant_flags) / len(feature_ids), 4)
            if feature_ids
            else 0.0,
            "reads_in_flagged": sum(totals[position] for position in contaminant_flags),
            "top": [
                {
                    "feature_id": feature_ids[position],
                    "control_prevalence": control_prevalence[position],
                    "sample_prevalence": sample_prevalence[position],
                    "reads": totals[position],
                    "genus": (taxonomy.get(feature_ids[position]) or {}).get("genus"),
                }
                for position in sorted(
                    contaminant_flags,
                    key=lambda position: (-control_prevalence[position], -totals[position]),
                )[:20]
            ],
        }

    organelle_counts: dict[str, int] = {}
    organelle_reads: dict[str, int] = {}
    for position, name in enumerate(feature_columns["organelle"]):
        if not name:
            continue
        organelle_counts[name] = organelle_counts.get(name, 0) + 1
        organelle_reads[name] = organelle_reads.get(name, 0) + totals[position]
    summary["organelles"] = {
        "rule": "any taxonomic rank naming mitochondria or chloroplast; marked, never removed",
        "features": organelle_counts,
        "reads": organelle_reads,
        "features_share": round(sum(organelle_counts.values()) / len(feature_ids), 4)
        if feature_ids
        else 0.0,
        "reads_share": round(sum(organelle_reads.values()) / reads, 4) if reads else 0.0,
    }

    summary["excluded_samples"] = excluded_samples
    # Runs the identity check called not 16S, dropped before the feature stages, so a reader
    # can see why a study ships fewer runs than the archive holds.
    if run_manifest.excluded_runs:
        summary["excluded_runs"] = dict(run_manifest.excluded_runs)

    if run_manifest.producer:
        summary["producer"] = run_manifest.producer
    published = enrichment.get("publications") or []
    # Only a paper whose own text names the study accession is linked. Everything else is kept as
    # a candidate: a lead for a reader, not an assertion that this paper describes this study.
    # Title similarity alone passed links the paper itself never supported (2026-09-28).
    from ..enrich.publications import link_confidence

    def _pub_fields(record: Mapping[str, Any]) -> dict[str, Any]:
        return {key: record.get(key) for key in ("source", "id", "doi", "title", "year") if record.get(key)}

    linked = next(
        (record for record in published if link_confidence(record, study_accession)[0] == "demonstrated"),
        None,
    )
    publication_block = _pub_fields(linked) if linked else None
    if publication_block:
        summary["publication"] = publication_block
        summary["publication_link_evidence"] = link_confidence(linked, study_accession)[1]
    elif published:
        block = _pub_fields(published[0])
        evidence, reason = link_confidence(published[0], study_accession)
        if block:
            summary["publication_candidate"] = {**block, "evidence": evidence, "reason": reason}

    # What the linked paper contributed, when one is linked.
    if publication_block:
        used = sorted(
            name for name in ("primers", "subfragment") if _published_value(enrichment, name)
        )
        enrichment_block: dict[str, Any] = {
            "source": "publication",
            "coordinates": bool(published_point),
            "fields": used,
        }
        linked_count = sum(1 for sample in samples if sample in linked_samples)
        if linked_count:
            enrichment_block["samples_linked"] = linked_count
            enrichment_block["sample_fields"] = extra_names
            enrichment_block["sample_geo_source"] = sum(
                1 for value in sample_columns["geo_source"] if value == "publication"
            )
        summary["enrichment"] = enrichment_block
    # Per-run gate warnings, so a release cannot hide a run that barely passed: how many
    # runs warned and which checks warned, across the study.
    warned_runs: list[str] = []
    warned_checks: dict[str, int] = {}
    for run in runs:
        checks = (qc_reports.get(run, {}).get("gate") or {}).get("checks") or []
        # The per-run QC gate writes checks as {name, status, detail}; the release-level
        # quality checks use a different shape, so read this one by its own key.
        names = [check.get("name") for check in checks if check.get("status") == "warn"]
        if names:
            warned_runs.append(run)
            for name in names:
                warned_checks[name] = warned_checks.get(name, 0) + 1
    summary["qc_warnings"] = {
        "runs": len(warned_runs),
        "share": round(len(warned_runs) / len(runs), 4) if runs else 0.0,
        "checks": warned_checks,
    }

    # The same QC verdict, grouped by method. A study whose runs fail together is one story;
    # a study with one weak group and one clean group is another, and the release-level pass
    # rate averages them into one number. Reported here so the difference is visible. The gate
    # itself stays release-level: a release is refused or not as a whole.
    group_of_run = list(run_columns.get("method_group") or [])
    identities = [str(value) for value in (run_columns.get("identity") or [])]
    passed = [bool(value) for value in (run_columns.get("qc_passed") or [])]
    by_group: dict[str, dict[str, Any]] = {}
    for index, label in enumerate(group_of_run):
        key = str(label or "unlabelled")
        entry = by_group.setdefault(key, {"runs": 0, "not_16S": 0, "passed": 0})
        entry["runs"] += 1
        entry["not_16S"] += 1 if index < len(identities) and identities[index] == "not_16S" else 0
        entry["passed"] += 1 if index < len(passed) and passed[index] else 0
    for _key, entry in by_group.items():
        entry["qc_pass_rate"] = round(entry["passed"] / entry["runs"], 4) if entry["runs"] else 0.0
    if by_group:
        summary["qc_by_group"] = by_group

    summary["methods"] = _methods_text(run_manifest, summary, cohort)

    summary["cohorts"] = {
        "mixed": cohort.mixed,
        "groups": [
            {
                "label": key.label,
                "runs": len(group_runs),
                "share": round(len(group_runs) / cohort.total_runs, 4)
                if cohort.total_runs
                else 0.0,
            }
            for key, group_runs in cohort.groups.items()
        ],
        "uncomparable_runs": list(cohort.uncomparable_runs()),
        # Chemistry read off the bases, when the archive declared none. Recorded here so the
        # reader sees it; it never splits a group (qc/cohorts.py).
        "fingerprint_chemistry": [
            {"label": label, "runs": count} for label, count in cohort.fingerprint_chemistry
        ],
        # The region mixture, so a study that runs several regions says so in its own summary
        # rather than only in its file names.
        "region_shares": cohort.region_shares(),
    }

    # A study whose runs do not share one primer set and region is not internally comparable.
    # One table is still written, because splitting fragments a study, but the release states the
    # mixture as a warning rather than leaving a reader to find it (2026-09-28).
    study_warnings: list[dict[str, Any]] = []
    if cohort.mixed:
        mixtures = sorted(cohort.groups.items(), key=lambda item: -len(item[1]))
        study_warnings.append(
            {
                "check": "mixed amplicon",
                "detail": "the runs do not all use the same primer set and region: "
                + ", ".join(f"{key.label} ({len(runs_)})" for key, runs_ in mixtures),
                "effect": "cross-sample comparison is limited by the marker as well as by the community",
            }
        )
    summary["study_warnings"] = study_warnings

    # Where the reads went. The archive's read count is higher than the count table's, and the
    # difference is reads that never formed a feature (unmerged, below a gate, chimeric, or not
    # 16S). An audit found the two numbers side by side with nothing bridging them
    # (PRJNA399163: 4,073,306 in the archive against 2,970,757 in the table), so the release now
    # states the bridge itself (2026-09-28).
    accounting: dict[str, Any] = {
        "released_samples": len(kept_samples),
        "released_reads": reads,
        "excluded_samples": len(excluded_samples),
        "excluded_reads": sum(int(row["reads"]) for row in excluded_samples),
        "control_reads": control_reads,
        "note": (
            "released_reads is the count table's total over the released samples. Reads that never "
            "formed a feature (unmerged, below the quality or identity gate, chimeric, or not 16S) "
            "and reads belonging to excluded samples are in neither total, so an archive read count "
            "is higher than both."
        ),
    }
    if excluded_samples:
        by_reason: dict[str, dict[str, int]] = {}
        for row in excluded_samples:
            entry = by_reason.setdefault(str(row["reason"]), {"samples": 0, "reads": 0})
            entry["samples"] += 1
            entry["reads"] += int(row["reads"])
        accounting["excluded_by_reason"] = by_reason
    summary["read_accounting"] = accounting

    formats.write_json(out / "summary.json", summary)

    tree_dir = run_dir / "tree"
    if tree_dir.is_dir():
        for name in ("features.aligned.fa", "tree.nwk"):
            source = tree_dir / name
            if source.is_file():
                (out / "tree").mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source, out / "tree" / name)
        if (out / "tree" / "tree.nwk").is_file():
            summary["tree"] = {
                "tree": "tree/tree.nwk",
                "alignment": "tree/features.aligned.fa",
                "method": (run_manifest.processing or {}).get("tree", {}).get("method")
                if isinstance((run_manifest.processing or {}).get("tree"), dict)
                else None,
            }
            formats.write_json(out / "summary.json", summary)

    # The release-level quality verdict (QG-0). Computed only for a run our pipeline
    # produced; an imported legacy study has no `processing` block and is not judged.
    quality: dict[str, Any] | None = None
    if (run_manifest.processing or {}).get("engine"):
        quality = quality_gate(
            out,
            counts=summary["counts"],
            processing=run_manifest.processing,
            min_reads_per_sample=publication_min_reads,
            min_qc_pass_rate=min_qc_pass_rate,
            max_unclassified_features=max_unclassified,
            fail_on_warning_checks=fail_on_warnings,
        )
        if not quality["passed"]:
            failed = [
                {"check": check["check"], "detail": check["detail"]}
                for check in quality["checks"]
                if not check["passed"]
            ]
            # Record the refusal in the release directory before raising. The manifest is
            # written last, so a refused study leaves a directory holding the tables, the
            # sequences and the summary with nothing to say why: it reads as "still
            # publishing" forever, and every resubmit repeats the whole run to refuse again.
            # The read-only reports read this file, and the batch worker skips a study that
            # has one, so a refusal is legible and costs one run, not one per submission
            # (2026-09-17: 159 studies sat in exactly this state on Lawrencium).
            formats.write_json(
                out / "refused.json",
                {
                    "study_accession": study_accession,
                    "refused_at": datetime.now(timezone.utc).isoformat(),
                    "reason": "release fails the quality gate",
                    "failed": failed,
                    "checks": quality.get("checks", []),
                },
            )
            raise ConfigError(
                "release fails the quality gate: "
                + "; ".join(f"{item['check']} ({item['detail']})" for item in failed)
            )

    # Downstream statistics are part of the release, not something the web builder adds.
    # The stage writes analysis/ and records its own chain; a missing numpy or R produces a
    # summary that says "skipped" and the release still builds.
    analysis_summary: dict[str, Any] | None = None
    try:
        from ..analysis_stage import write_analysis

        # The count table is keyed by run accession; the analyses need samples, so the
        # aggregated per-sample vectors are rebuilt here and controls are left out.
        # `_aggregate` returns per-sample dicts, but the type is not part of its contract, so
        # both a mapping and a vector are accepted rather than assuming one.
        analysis_counts: dict[str, dict[str, int]] = {}
        for sample, vector in zip(samples, per_sample):
            if sample in control_set:
                continue
            if isinstance(vector, dict):
                analysis_counts[sample] = {fid: int(value) for fid, value in vector.items()
                                           if value}
            else:
                analysis_counts[sample] = {fid: int(value)
                                           for fid, value in zip(feature_ids, vector) if value}
        analysis_summary = write_analysis(
            out,
            analysis_counts,
            sample_rows,
            tree_newick=_tree_newick(run_dir),
        )
    except Exception as error:  # noqa: BLE001 - an annex must not lose the release
        analysis_summary = {"status": "failed", "reason": f"{type(error).__name__}: {error}"}

    # The alignment and the tree travel with the table. UniFrac and Faith's PD need a tree,
    # and a consumer should not have to rebuild an alignment this pipeline already made with
    # tools it recorded. Absent when the tools were not installed; the note says so.
    # Republishing into a directory that already holds a release must not hash the
    # previous run's generated files: they are rewritten below, so their recorded hash
    # would describe bytes that no longer exist. Deleting them before the scan is the
    # deterministic fix; the name filter on the scan alone was not enough.
    for stale in ("checksums.txt", "ro-crate-metadata.json", "provenance.jsonl"):
        (out / stale).unlink(missing_ok=True)

    files = [
        {
            "path": str(item.relative_to(out)),
            "bytes": item.stat().st_size,
            "sha256": formats.sha256_file(item),
        }
        for item in sorted(out.rglob("*"))
        # Files this function writes after the list is built must not be hashed here:
        # republishing into an existing release directory picked up the previous
        # checksums.txt and ro-crate-metadata.json, hashed the stale versions, then rewrote
        # them, and validation failed with a size and sha mismatch against its own manifest.
        if item.is_file()
        and item.name not in {
            "manifest.json",
            "checksums.txt",
            "ro-crate-metadata.json",
            "provenance.jsonl",
        }
    ]

    # RO-Crate 1.1: the release wrapped as a citable research object (every file hashed, the
    # processing recorded). Written after the file list so it can reference it; listed in the
    # manifest, so a consumer verifies it like any other file.
    write_ro_crate(
        out / "ro-crate-metadata.json",
        dataset_id=dataset,
        title=release_title,
        description=description,
        created_at=summary["created_at"],
        license_id=license_id,
        license_url=license_url,
        citation=citation,
        files=files,
        processing=run_manifest.processing,
        publication=summary.get("publication"),
    )
    crate = out / "ro-crate-metadata.json"
    files.append(
        {"path": crate.name, "bytes": crate.stat().st_size, "sha256": formats.sha256_file(crate)}
    )

    # An imported legacy study was not processed by this pipeline, so the pipeline version
    # is the producer's; `published_with` records what actually wrote the release.
    ampliconflow_version = (
        pipeline_version or run_manifest.tool_versions.get("ampliconflow") or __version__
    )
    # Provenance: every step the run recorded, carried into the release as its own file and
    # named in the manifest. A reader can then trace a number to the tool, its version, the
    # parameters, the input hashes and the time it ran, without trusting the release.
    from ..provenance import RECORD_NAME as _PROVENANCE_NAME
    from ..provenance import load as _load_provenance

    provenance_steps = _load_provenance(run_dir)
    provenance_entry = None
    if provenance_steps:
        provenance_path = out / _PROVENANCE_NAME
        provenance_path.write_text(
            "\n".join(json.dumps(step) for step in provenance_steps) + "\n", encoding="utf-8"
        )
        provenance_entry = {
            "path": _PROVENANCE_NAME,
            "bytes": provenance_path.stat().st_size,
            "sha256": formats.sha256_file(provenance_path),
            "steps": len(provenance_steps),
        }
        files.append(provenance_entry)

    manifest = {
        "dataset_id": dataset,
        "study_accession": study_accession,
        "title": release_title,
        "description": description,
        "producer": run_manifest.producer,
        "publication": summary.get("publication"),
        "enrichment": summary.get("enrichment"),
        "pipeline_version": run_manifest.producer or ampliconflow_version,
        "published_with": ampliconflow_version,
        "created_at": summary["created_at"],
        "schema_version": schema_version,
        "counts": summary["counts"],
        "processing": run_manifest.processing,
        "manual_metadata": manual_record,
        "license": {"id": license_id, "url": license_url},
        "citation": citation,
        "files": files,
    }
    if analysis_summary is not None:
        manifest["analysis"] = analysis_summary
    if provenance_entry is not None:
        manifest["provenance"] = {
            "path": provenance_entry["path"],
            "sha256": provenance_entry["sha256"],
            "steps": provenance_entry["steps"],
        }
    if quality is not None:
        manifest["quality"] = quality
    formats.write_json(out / MANIFEST_NAME, manifest, pretty_under_bytes=None)

    checksum_lines = [f"{entry['sha256']}  {entry['path']}" for entry in files]
    (out / "checksums.txt").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")

    require_valid_release(out)
    return manifest


def _methods_text(manifest, summary: Mapping[str, Any], cohort) -> dict[str, Any]:
    """A methods paragraph written from the run's own record, not from memory.

    Every sentence comes from a value the pipeline recorded (`processing`, the summary, the
    cohort), so a reader can check it against the manifest. Nothing here is generated by a
    model: a methods section that cannot be traced is worse than no methods section.
    """
    processing = manifest.processing or {}
    sentences: list[str] = []
    version = processing.get("pipeline_version") or __version__
    engine = processing.get("engine") or "no engine"
    engine_version = processing.get("engine_version")
    mode = processing.get("mode") or "asv"
    sentences.append(
        f"Reads were processed with ampliconflow {version}, denoised with {engine}"
        + (f" {engine_version}" if engine_version else "")
        + f" in {mode} mode"
        + (f", reading {processing.get('read_source')}" if processing.get("read_source") else "")
        + "."
    )

    sentence = truncation_sentence(processing)
    if sentence:
        sentences.append(sentence)

    read_filter = processing.get("read_filter") or None
    if isinstance(read_filter, dict) and read_filter.get("reads"):
        sentences.append(
            f"Only reads aligning to the 16S reference were kept ({read_filter.get('method')}): "
            f"{read_filter.get('kept')} of {read_filter.get('reads')} reads "
            f"({float(read_filter.get('share') or 0) * 100:.1f}%)."
        )

    if processing.get("chimera_method"):
        sentences.append(f"Chimeras were removed with {processing['chimera_method']}.")
    if processing.get("reference"):
        sentence = f"Taxonomy was assigned against {processing['reference']}"
        if processing.get("sintax_cutoff") is not None:
            sentence += f" at a {processing['sintax_cutoff']} cutoff"
        sentences.append(sentence + ".")
    tree = processing.get("tree")
    if isinstance(tree, dict) and tree.get("method"):
        sentences.append(f"Features were aligned and a phylogeny built with {tree['method']}.")

    if cohort is not None and cohort.total_runs:
        label = "group" if len(cohort.groups) == 1 else "groups"
        sentences.append(
            f"The study comprised {len(cohort.groups)} method {label} over {cohort.total_runs} "
            "run(s); runs in different groups never share a feature table."
        )
    excluded = getattr(manifest, "excluded_runs", {}) or {}
    if excluded:
        sentences.append(
            f"{len(excluded)} run(s) were excluded as not 16S and are not in the tables."
        )
    controls = summary.get("controls") or {}
    if controls.get("samples"):
        sentences.append(
            f"{len(controls['samples'])} control sample(s) were labelled and excluded from the "
            f"tables; the contamination estimate is {controls.get('contamination_estimate')}."
        )
    if summary.get("depth_floor"):
        sentences.append(
            f"Samples with fewer than {summary['depth_floor']} reads were excluded, and each "
            "sample's diversity is stated in the summary."
        )
    flagged = summary.get("contamination_by_feature") or {}
    if flagged.get("features"):
        sentences.append(
            f"{flagged.get('features_flagged')} of {flagged.get('features')} features carry the "
            "control-prevalence contaminant signature. They are flagged, not removed."
        )
    return {
        "text": " ".join(sentences),
        "source": "recorded values only (processing, summary, cohort); no model wrote this",
    }


def truncation_sentence(processing: dict) -> str | None:
    """What the reads were filtered with, and which truncation method produced the table.

    Three outcomes are possible, and the release states which one happened: one shared
    length, no truncation because the runs' quality-limited lengths disagreed, or an older
    record that carries per-run lengths and no decision.
    """
    filters = processing.get("filters") or {}
    example = next((entry for entry in filters.values() if isinstance(entry, dict)), {})
    if not example:
        return None
    tail = (
        f"truncQ {example.get('trunc_q')}, minLen {example.get('min_len')}, and reads with "
        f"more than {example.get('max_ee')} expected errors were discarded."
    )
    decisions = [
        decision
        for decision in ((processing.get("truncation") or {}).get("groups") or {}).values()
        if isinstance(decision, dict)
    ]
    methods = {decision.get("method") for decision in decisions}
    if methods and methods <= {"no_truncation", "no_truncation_variable_quality"}:
        spreads = [
            f"{decision['alternatives']['shared_minimum']} bases would have cost "
            f"{float(decision.get('spread_share') or 0):.0%} of the median length"
            for decision in decisions
            if decision.get("method") == "no_truncation_variable_quality"
            and decision.get("alternatives")
        ]
        return (
            "Reads were not truncated, because the runs' quality-limited lengths disagreed"
            + (f" ({spreads[0]})" if spreads else "")
            + f", so each read's own tail was filtered instead: {tail}"
        )
    if methods:
        lengths = sorted(
            {
                int(decision.get("chosen_trunc_len") or 0)
                for decision in decisions
                if decision.get("chosen_trunc_len")
            }
        )
        shown = f"{lengths[0]}" if len(lengths) == 1 else (
            f"{lengths[0]}-{lengths[-1]}" if lengths else "no"
        )
        return (
            "Each table's reads were truncated to one length, the shortest that its runs' "
            f"per-base quality profiles allowed (truncLen {shown} bases), and each read was "
            f"filtered with {tail}"
        )
    truncations = [
        int(entry.get("trunc_len") or 0)
        for entry in filters.values()
        if isinstance(entry, dict)
    ]
    nonzero = [value for value in truncations if value]
    return (
        "Each table's reads were truncated to one length (truncLen "
        + (
            f"{min(nonzero)}-{max(nonzero)} bases where truncation applied, "
            if nonzero
            else "no truncation where quality held to the end, "
        )
        + f"truncQ {example.get('trunc_q')}, minLen {example.get('min_len')}), and reads "
        f"with more than {example.get('max_ee')} expected errors were discarded."
    )
