"""File-format policy helpers (see DESIGN section 19).

Everything ampliconflow writes follows one rule: small text may stay text,
anything sizeable becomes compact or compressed, and nothing is duplicated.
These helpers are the enforcement point so callers do not hand-roll it.

Policy summary: parquet+zstd for tables, sqlite for queryable caches, npz for
arrays, gzip for sizeable text, JSON only for small config/provenance, never
pickle. Intermediate files are deleted unless explicitly kept.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
from pathlib import Path
from typing import Any

from ..errors import ConfigError

TEXT_KEEP_BYTES = 1_000_000  # 1 MB: at or below stays plain, above gets gzipped


def sha256_file(path: str | Path) -> str:
    """The sha256 of a file, hex. One implementation so publisher and validator agree."""
    import hashlib

    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _base_name(path: Path) -> Path:
    """The name a payload is written under.

    A caller that hands a gzipped name means that file: appending a second `.gz` produced
    `artifact.json.gz.gz` during the enrich rebuild, beside the stale plain file it was meant to
    replace (2026-09-19).
    """
    path = Path(path)
    return path.with_suffix("") if path.suffix == ".gz" else path


def _drop_stale_sibling(path: Path) -> None:
    """Writing in one form removes the other, so a reader never finds the older file.

    See `resolve_json`: a plain file and its gzipped companion hold the same artefact at
    different ages, and two of them on disk is how a stale read happens (2026-09-19).
    """
    path = Path(path)
    other = path.with_suffix("") if path.suffix == ".gz" else path.with_suffix(path.suffix + ".gz")
    if other != path and other.exists():
        try:
            other.unlink()
        except OSError:
            pass


def write_json(
    path: Path, payload: Any, *, pretty_under_bytes: int | None = TEXT_KEEP_BYTES
) -> Path:
    """Write JSON pretty when small, otherwise compact and gzipped (.json.gz).

    Returns the path actually written.
    """
    path = _base_name(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    pretty = json.dumps(payload, indent=1) + "\n"
    if pretty_under_bytes is None or len(pretty.encode("utf-8")) <= pretty_under_bytes:
        path.write_text(pretty, encoding="utf-8")
        _drop_stale_sibling(path)
        return path
    gz_path = path.with_suffix(path.suffix + ".gz")
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
    _drop_stale_sibling(gz_path)
    return gz_path


def read_json(path: Path) -> Any:
    """Read JSON, transparently handling gzipped files."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return json.load(handle)
    return json.loads(path.read_text(encoding="utf-8"))


def write_text(path: Path, text: str, *, keep_under_bytes: int | None = TEXT_KEEP_BYTES) -> Path:
    """Write text plainly when small, otherwise gzipped. Returns path written."""
    path = _base_name(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if keep_under_bytes is None or len(text.encode("utf-8")) <= keep_under_bytes:
        path.write_text(text, encoding="utf-8")
        _drop_stale_sibling(path)
        return path
    gz_path = path.with_suffix(path.suffix + ".gz")
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        handle.write(text)
    _drop_stale_sibling(gz_path)
    return gz_path


def read_text(path: Path) -> str:
    """Read text, transparently handling gzipped files."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return handle.read()
    return path.read_text(encoding="utf-8")


def resolve_json(path: Path) -> Path:
    """The path a JSON companion actually has, plain or gzipped.

    write_json/write_text switch to .gz above the size threshold, so a large manifest.json
    lands as manifest.json.gz. A caller that must accept either form asks here rather than
    assuming the plain name (2026-09-19: 42 Lawrencium tasks raised "no run manifest" on
    exactly the studies big enough to be gzipped).
    """
    path = Path(path)
    gzipped = path.with_suffix(path.suffix + ".gz")
    if path.exists() and gzipped.exists():
        # Both names on disk means one is stale: a file written plain when it was small and
        # written gzipped once it grew leaves the older plain name behind, and a reader that
        # asks for the plain name silently reads the old artefact (2026-09-19: the enrich
        # rebuild wrote PRJEB10907 gzipped while publish read the plain file from before it).
        return path if path.stat().st_mtime >= gzipped.stat().st_mtime else gzipped
    if path.exists():
        return path
    return gzipped if gzipped.exists() else path


def write_table(
    path: str | Path, columns: dict[str, list[Any]], *, compression: str = "zstd"
) -> Path:
    """Write a columnar table as parquet (DESIGN section 19). Needs pyarrow.

    pyarrow is an optional dependency (`ampliconflow[publish]`), so it is imported here
    rather than at module import: `core` must work without it.
    """
    try:
        import pyarrow as pa  # type: ignore[import-untyped]
        import pyarrow.parquet as pq  # type: ignore[import-untyped]
    except ImportError as error:  # pragma: no cover - depends on the environment
        raise ConfigError(
            "parquet output needs pyarrow; install ampliconflow[publish] or pyarrow>=15"
        ) from error
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table(columns), path, compression=compression)
    return path


def read_table(path: str | Path) -> dict[str, list[Any]]:
    """Read a parquet table into plain column lists. Needs pyarrow."""
    try:
        import pyarrow.parquet as pq
    except ImportError as error:  # pragma: no cover - depends on the environment
        raise ConfigError(
            "parquet input needs pyarrow; install ampliconflow[publish] or pyarrow>=15"
        ) from error
    return pq.read_table(Path(path)).to_pydict()


def write_delimited(
    path: str | Path, columns: dict[str, list[Any]], *, delimiter: str | None = None
) -> Path:
    """Write columns as delimited text, gzipped when the name ends in ``.gz``.

    An explicit export (CSV/TSV) is the only time a table is not parquet; the delimiter
    follows the name (``.tsv`` is a tab) unless one is given.
    """
    target = Path(path)
    if delimiter is None:
        delimiter = "\t" if ".tsv" in target.name else ","
    keys = list(columns)
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter=delimiter, lineterminator="\n")
    writer.writerow(keys)
    for row in zip(*(columns[key] for key in keys), strict=True):
        writer.writerow(["" if value is None else value for value in row])
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.suffix == ".gz":
        with gzip.open(target, "wt", encoding="utf-8") as handle:
            handle.write(buffer.getvalue())
    else:
        target.write_text(buffer.getvalue(), encoding="utf-8")
    return target


def read_delimited(path: str | Path) -> dict[str, list[Any]]:
    """Read a delimited table (gzipped or not) into plain column lists."""
    source = Path(path)
    delimiter = "\t" if ".tsv" in source.name else ","
    reader = csv.DictReader(io.StringIO(read_text(source)), delimiter=delimiter)
    columns: dict[str, list[Any]] = {name: [] for name in (reader.fieldnames or [])}
    for row in reader:
        for name in columns:
            columns[name].append(row.get(name, ""))
    return columns


def footprint(root: Path) -> dict[str, int]:
    """Total bytes on disk under `root`, grouped by compound suffix.

    Used for the per-run footprint report so storage growth is visible.
    """
    root = Path(root)
    totals: dict[str, int] = {}
    for item in root.rglob("*"):
        if not item.is_file():
            continue
        suffixes = item.suffixes
        suffix = "".join(suffixes[-2:]) if len(suffixes) >= 2 else (suffixes[0] if suffixes else "")
        key = suffix or "(none)"
        totals[key] = totals.get(key, 0) + item.stat().st_size
    return dict(sorted(totals.items(), key=lambda kv: -kv[1]))
