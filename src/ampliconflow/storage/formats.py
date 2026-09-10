"""File-format policy helpers (see DESIGN section 19).

Everything ampliconflow writes follows one rule: small text may stay text,
anything sizeable becomes compact or compressed, and nothing is duplicated.
These helpers are the enforcement point so callers do not hand-roll it.

Policy summary: parquet+zstd for tables, sqlite for queryable caches, npz for
arrays, gzip for sizeable text, JSON only for small config/provenance, never
pickle. Intermediate files are deleted unless explicitly kept.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any

TEXT_KEEP_BYTES = 1_000_000  # 1 MB: at or below stays plain, above gets gzipped


def write_json(path: Path, payload: Any, *, pretty_under_bytes: int = TEXT_KEEP_BYTES) -> Path:
    """Write JSON pretty when small, otherwise compact and gzipped (.json.gz).

    Returns the path actually written.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    pretty = json.dumps(payload, indent=1) + "\n"
    if len(pretty.encode("utf-8")) <= pretty_under_bytes:
        path.write_text(pretty, encoding="utf-8")
        return path
    gz_path = path.with_suffix(path.suffix + ".gz")
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
    return gz_path


def read_json(path: Path) -> Any:
    """Read JSON, transparently handling gzipped files."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return json.load(handle)
    return json.loads(path.read_text(encoding="utf-8"))


def write_text(path: Path, text: str, *, keep_under_bytes: int = TEXT_KEEP_BYTES) -> Path:
    """Write text plainly when small, otherwise gzipped. Returns path written."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if len(text.encode("utf-8")) <= keep_under_bytes:
        path.write_text(text, encoding="utf-8")
        return path
    gz_path = path.with_suffix(path.suffix + ".gz")
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        handle.write(text)
    return gz_path


def read_text(path: Path) -> str:
    """Read text, transparently handling gzipped files."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return handle.read()
    return path.read_text(encoding="utf-8")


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
