"""Contract checks for a release directory (ampliconflow-web DATA-CONTRACT v0.1).

The site trusts a release blindly, so the publisher checks its own output: the required
manifest fields, every listed file present with the recorded size and hash, the checksum
file in agreement, every download path real, the parquet columns the contract names, the
allowed ``geo_source`` values, and the counts matching the tables. A problem is a list of
readable strings, never a silent pass.
"""

from __future__ import annotations

from pathlib import Path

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


def validate_release(release_dir: str | Path) -> list[str]:
    """Every contract violation in a release directory; an empty list means it holds."""
    root = Path(release_dir)
    problems: list[str] = []
    if not root.is_dir():
        return [f"{root} is not a directory"]

    manifest_path = root / "manifest.json"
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
    return problems


def require_valid_release(release_dir: str | Path) -> None:
    """Raise `ConfigError` with every problem when a release breaks the contract."""
    problems = validate_release(release_dir)
    if problems:
        raise ConfigError(
            f"release in {release_dir} breaks the contract:\n  " + "\n  ".join(problems)
        )
