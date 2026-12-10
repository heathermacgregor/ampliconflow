"""Contract checks for a release directory (ampliconflow-web DATA-CONTRACT v0.1).

The site trusts a release blindly, so the publisher checks its own output: the required
manifest fields, every listed file present with the recorded size and hash, the checksum
file in agreement, every download path real, the parquet columns the contract names, the
allowed ``geo_source`` values, and the counts matching the tables. A problem is a list of
readable strings, never a silent pass.
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any

from ..errors import ConfigError
from ..storage import formats

MANIFEST_REQUIRED = (
    "dataset_id",
    "title",
    "description",
    "pipeline_version",
    "created_at",
    "schema_version",
    "counts",
    "license",
    "citation",
    "files",
)
COUNT_KEYS = ("studies", "samples", "runs", "features", "reads")
GEO_SOURCES = {"metadata", "publication", "none"}
TABLE_COLUMNS: dict[str, tuple[str, ...]] = {
    "studies.parquet": ("study_accession", "title", "sample_count", "run_count"),
    "samples.parquet": (
        "sample_accession",
        "study_accession",
        "latitude",
        "longitude",
        "geo_source",
        "environment_term",
        "collection_date",
    ),
    "runs.parquet": (
        "run_accession",
        "sample_accession",
        "instrument_model",
        "library_layout",
        "read_count",
        "target_gene",
        "region",
        "identity",
        "identity_method",
        "primer_state",
        "qc_passed",
        "method_group",
    ),
    "features.parquet": ("feature_id", "sequence_hash", "target_gene", "region"),
}
COUNT_COLUMNS = ("sample_index", "feature_index", "count")


QUALITY_DEFAULTS: dict[str, Any] = {
    "min_reads_per_sample": 1000,
    "min_qc_pass_rate": 0.9,
}


def quality_checks(
    *,
    counts: Mapping[str, Any],
    summary: Mapping[str, Any],
    runs: Mapping[str, list],
    processing: Mapping[str, Any] | None = None,
    min_reads_per_sample: int = 1000,
    min_qc_pass_rate: float = 0.9,
    max_chimera_rate: float = 0.10,
    max_unclassified_features: float = 1.0,
    fail_on_warning_checks: tuple[str, ...] = (),
) -> dict[str, Any]:
    """The release-level quality verdict: a pass/fail a consumer can trust at a glance.

    Pure, so the publisher can compute it before the manifest is written and a test can
    call it directly. `passed` is the AND of every check; `checks` carries the number
    behind each one.
    """
    checks: list[dict[str, Any]] = []

    def add(name: str, passed: bool, detail: str) -> None:
        checks.append({"check": name, "passed": bool(passed), "detail": detail})

    features = counts.get("features") or 0
    reads = counts.get("reads") or 0
    add("non_empty", features > 0 and reads > 0, f"features={features}, reads={reads}")

    depth = summary.get("reads_per_sample") or {}
    floor_min = depth.get("min")
    add(
        "min_reads_per_sample",
        floor_min is not None and floor_min >= min_reads_per_sample,
        f"min={floor_min}, floor={min_reads_per_sample}",
    )

    identities = [str(value) for value in (runs.get("identity") or [])]
    not_16s = sum(1 for value in identities if value == "not_16S")
    add(
        "identity_confirmed",
        bool(identities) and not_16s == 0,
        f"{len(identities)} runs, {not_16s} not_16S",
    )

    qc = [bool(value) for value in (runs.get("qc_passed") or [])]
    rate = (sum(qc) / len(qc)) if qc else 0.0
    add(
        "qc_pass_rate",
        bool(qc) and rate >= min_qc_pass_rate,
        f"{sum(qc)}/{len(qc)} passed ({rate:.2f}), floor={min_qc_pass_rate}",
    )

    processing = processing or {}
    engine = processing.get("engine")
    version = processing.get("engine_version")
    add("engine_recorded", bool(engine) and bool(version), f"engine={engine}, version={version}")

    reference = processing.get("reference")
    reference_hash = processing.get("reference_sha256")
    add(
        "reference_recorded",
        bool(reference) and bool(reference_hash),
        f"reference={reference}, sha256={'yes' if reference_hash else 'no'}",
    )

    # RF-1: a release that claims comparability names a full-length comparability reference
    # separately from the region/taxonomy reference, each with a hash. Checked only when the
    # processing block carries the field (a pipeline run always does).
    if processing.get("comparability_reference"):
        comparability = processing.get("comparability_reference")
        comparability_hash = processing.get("comparability_reference_sha256")
        add(
            "comparability_reference",
            bool(comparability) and bool(comparability_hash),
            f"comparability={comparability}, sha256={'yes' if comparability_hash else 'no'}",
        )

    # Chimera removal is a quality lever: a high rate means inflated richness (QC-1). Only
    # checked when the processing block recorded it (a run from an engine that reported it).
    chimera_rate = processing.get("chimera_rate")
    if chimera_rate is not None:
        add(
            "chimera_rate",
            chimera_rate <= max_chimera_rate,
            f"{chimera_rate:.3f} (max {max_chimera_rate})",
        )

    # QC-5 enforced: a release that claims taxonomy cannot be mostly unclassified. Off by
    # default (max 1.0); a publication release passes a real bound.
    domain = ((summary.get("taxonomy") or {}).get("unclassified") or {}).get("domain") or {}
    unclassified_share = domain.get("features_share")
    if unclassified_share is not None:
        add(
            "taxonomy_classified",
            unclassified_share <= max_unclassified_features,
            f"domain unclassified {unclassified_share:.2%} (max {max_unclassified_features:.0%})",
        )

    # QC-4 / adapter read-through enforced: some warnings are correctness, not chemistry.
    # Only the named checks block; the rest stay reported in summary.qc_warnings.
    if fail_on_warning_checks:
        warned = (summary.get("qc_warnings") or {}).get("checks") or {}
        tripped = sorted(name for name in fail_on_warning_checks if name in warned)
        add(
            "gate_warnings",
            not tripped,
            f"blocking warnings: {tripped}" if tripped else "no blocking warnings",
        )

    return {"passed": all(check["passed"] for check in checks), "checks": checks}


def quality_gate(
    root: str | Path,
    *,
    counts: Mapping[str, Any],
    processing: Mapping[str, Any],
    min_reads_per_sample: int = 1000,
    min_qc_pass_rate: float = 0.9,
    max_chimera_rate: float = 0.10,
    max_unclassified_features: float = 1.0,
    fail_on_warning_checks: tuple[str, ...] = (),
) -> dict[str, Any]:
    """`quality_checks` reading the release's own summary and runs table."""
    root = Path(root)
    summary_path = root / "summary.json"
    summary = formats.read_json(summary_path) if summary_path.exists() else {}
    runs_path = root / "runs.parquet"
    runs = formats.read_table(runs_path) if runs_path.exists() else {}
    return quality_checks(
        counts=counts,
        summary=summary,
        runs=runs,
        processing=processing,
        min_reads_per_sample=min_reads_per_sample,
        min_qc_pass_rate=min_qc_pass_rate,
        max_chimera_rate=max_chimera_rate,
        max_unclassified_features=max_unclassified_features,
        fail_on_warning_checks=fail_on_warning_checks,
    )


def validate_release(release_dir: str | Path) -> list[str]:
    """Every contract violation in a release directory; an empty list means it holds."""
    root = Path(release_dir)
    problems: list[str] = []
    if not root.is_dir():
        return [f"{root} is not a directory"]

    manifest_path = formats.resolve_json(root / "manifest.json")
    if not manifest_path.exists():
        return [f"no manifest.json in {root}"]
    manifest = formats.read_json(manifest_path)

    for key in MANIFEST_REQUIRED:
        if key not in manifest:
            problems.append(f"manifest.json: missing {key}")
    if not isinstance(manifest.get("license"), dict) or not manifest.get("license", {}).get("id"):
        problems.append("manifest.json: license needs an id")
    counts = manifest.get("counts") or {}
    for key in COUNT_KEYS:
        if key not in counts:
            problems.append(f"manifest.json: counts.{key} missing")

    listed: dict[str, dict] = {}
    for entry in manifest.get("files") or []:
        for field in ("path", "bytes", "sha256"):
            if field not in entry:
                problems.append(
                    f"manifest.json: file entry {entry.get('path', '?')} has no {field}"
                )
        path = root / str(entry.get("path", ""))
        listed[str(entry.get("path", ""))] = entry
        if not path.is_file():
            problems.append(f"listed file is missing: {entry.get('path')}")
            continue
        size = path.stat().st_size
        if entry.get("bytes") != size:
            problems.append(f"{entry['path']}: size {size} != manifest {entry.get('bytes')}")
        if entry.get("sha256") != formats.sha256_file(path):
            problems.append(f"{entry['path']}: sha256 differs from the manifest")

    checksums = root / "checksums.txt"
    if not checksums.exists():
        problems.append("checksums.txt is missing")
    else:
        recorded = {
            line.split("  ", 1)[1]: line.split("  ", 1)[0]
            for line in checksums.read_text(encoding="utf-8").splitlines()
            if "  " in line
        }
        for name, entry in listed.items():
            if name not in recorded:
                problems.append(f"checksums.txt: no line for {name}")
            elif recorded[name] != entry.get("sha256"):
                problems.append(f"checksums.txt: sha256 for {name} differs from the manifest")
        for name in recorded:
            if name not in listed:
                problems.append(f"checksums.txt: {name} is not in the manifest")

    summary_path = root / "summary.json"
    if not summary_path.exists():
        problems.append("summary.json is missing")
        summary: dict = {}
    else:
        summary = formats.read_json(summary_path)
        for key in ("counts", "features_nonzero", "reads_per_sample", "downloads"):
            if key not in summary:
                problems.append(f"summary.json: missing {key}")
        for item in summary.get("downloads") or []:
            download = str(item.get("path", ""))
            if download == "manifest.json":
                continue  # a real file; it cannot list its own hash
            if download not in listed:
                problems.append(f"summary.json: download {download} is not a release file")

    for name, required in TABLE_COLUMNS.items():
        path = root / name
        if not path.exists():
            problems.append(f"{name} is missing")
            continue
        table_columns = set(formats.read_table(path))
        for column in required:
            if column not in table_columns:
                problems.append(f"{name}: no {column} column")

    # An unknown region is not by itself a fault: a run whose V-region cannot be called is
    # still a run. But a run with no region AND no 16S call has no evidence it is 16S at all,
    # and a mixed-marker study (PRJNA188932: 12 chitinase runs beside 14 16S ones, all
    # AMPLICON) ships its non-16S amplicons exactly that way. The gate refuses them, because
    # a release is a 16S release.
    runs_path = root / "runs.parquet"
    if runs_path.exists():
        runs = formats.read_table(runs_path)
        accessions = runs.get("run_accession", [])
        genes = runs.get("target_gene", [])
        regions = runs.get("region", [])
        unevidenced = [
            str(run)
            for run, gene, region in zip(accessions, genes, regions, strict=False)
            if str(gene or "").strip() != "16S"
            and str(region or "").strip().lower() in ("", "unknown", "none", "nan")
        ]
        if unevidenced:
            shown = ", ".join(unevidenced[:5])
            more = f" (+{len(unevidenced) - 5} more)" if len(unevidenced) > 5 else ""
            problems.append(
                f"runs.parquet: {len(unevidenced)} run(s) have no region and no 16S call, so "
                f"nothing there says they are 16S: {shown}{more}"
            )

    tree_block = summary.get("tree") or {}
    for key in ("tree", "alignment"):
        named = str(tree_block.get(key) or "")
        if named and not (root / named).is_file():
            problems.append(f"tree: {key} names {named}, which is not in the release")

    dataset = str(manifest.get("dataset_id", ""))
    table_path = root / "tables" / f"{dataset}.parquet"
    if table_path.exists():
        count_tables = [table_path]
    else:
        # A mixed-method study ships one table per method group instead of one combined
        # table, so any `tables/<dataset>.<group>.parquet` satisfies the contract.
        count_tables = sorted((root / "tables").glob(f"{dataset}.*.parquet"))
    if not count_tables:
        problems.append(f"tables/{dataset}.parquet is missing")
    else:
        for candidate in count_tables:
            count_columns = formats.read_table(candidate)
            for column in COUNT_COLUMNS:
                if column not in count_columns:
                    problems.append(f"tables/{candidate.name}: no {column} column")

    # Row alignment: a table row index must point into samples.parquet. The writer once used
    # the position in the unfiltered sample list, so any excluded sample shifted every row and
    # the counts silently disagreed with the metadata.
    mapping_path = root / "tables" / "sample_index.tsv"
    samples_present = (root / "samples.parquet").exists()
    if not samples_present or not count_tables:
        pass  # other checks report the missing pieces; nothing to align
    elif not mapping_path.exists():
        problems.append("tables/sample_index.tsv is missing: row alignment cannot be verified")
    else:
        rows = [line.split("\t") for line in mapping_path.read_text().splitlines()[1:]]
        indices = [int(part[0]) for part in rows if part and part[0].isdigit()]
        sample_rows = len(formats.read_table(root / "samples.parquet").get("sample_accession", []))
        if indices and max(indices) >= sample_rows:
            problems.append(f"tables/sample_index.tsv points past the {sample_rows} sample rows")
        for candidate in count_tables:
            values = formats.read_table(candidate).get("sample_index", [])
            highest = max(values) if values else -1
            if highest >= sample_rows:
                problems.append(f"{candidate.name}: sample_index {highest} is outside the "
                                f"{sample_rows} rows of samples.parquet")

    if (root / "samples.parquet").exists():
        samples = formats.read_table(root / "samples.parquet")
        for value in set(samples.get("geo_source", [])):
            if value not in GEO_SOURCES:
                problems.append(f"samples.parquet: geo_source {value!r} is not allowed")

        reads = (
            sum(formats.read_table(table_path).get("count", [])) if table_path.exists() else None
        )
        if reads is not None and counts.get("reads") is not None and reads != counts["reads"]:
            problems.append(f"counts.reads {counts['reads']} != table total {reads}")
        sample_rows = len(samples.get("sample_accession", []))
        if counts.get("samples") is not None and sample_rows != counts["samples"]:
            problems.append(
                f"counts.samples {counts['samples']} != samples.parquet rows {sample_rows}"
            )
    if (root / "features.parquet").exists() and counts.get("features") is not None:
        features = formats.read_table(root / "features.parquet")
        if len(features.get("feature_id", [])) != counts["features"]:
            problems.append(
                f"counts.features {counts['features']} != features.parquet rows "
                f"{len(features.get('feature_id', []))}"
            )
    if (root / "runs.parquet").exists() and counts.get("runs") is not None:
        runs = formats.read_table(root / "runs.parquet")
        if len(runs.get("run_accession", [])) != counts["runs"]:
            problems.append(
                f"counts.runs {counts['runs']} != runs.parquet rows "
                f"{len(runs.get('run_accession', []))}"
            )

    quality = manifest.get("quality")
    if quality is not None:
        if not isinstance(quality, dict) or not isinstance(quality.get("checks"), list):
            problems.append("manifest.json: quality must be {passed: bool, checks: [...]}")
        elif not quality.get("passed"):
            failed = "; ".join(
                f"{check.get('check')} ({check.get('detail')})"
                for check in quality["checks"]
                if not check.get("passed")
            )
            problems.append(f"manifest.json: quality.passed is false: {failed}")
    return problems


def require_valid_release(release_dir: str | Path) -> None:
    """Raise `ConfigError` with every problem when a release breaks the contract."""
    problems = validate_release(release_dir)
    if problems:
        raise ConfigError(
            f"release in {release_dir} breaks the contract:\n  " + "\n  ".join(problems)
        )
