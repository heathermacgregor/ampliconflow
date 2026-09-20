"""Re-read a study's archived sample rows, so a paper's own sample id can find them.

The sample table a run dir holds was written by the ingest of the day, and a field the ingest did
not ask for then is absent from it for ever. The sample title and alias are exactly that case, and
they are where a submitter's own sample id usually survives: re-reading the archive fills them in,
which is what lets a paper's `Pi06` find the archived `Pi06d.f` (2026-09-19).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .. import metadata as metadata_module
from ..storage import formats


def refresh_metadata(
    run_dir: str | Path,
    accession: str,
    *,
    source: Any = None,
    backup: bool = True,
) -> dict[str, Any]:
    """Re-read one study's sample rows and merge them into the run dir's sample table.

    A value the archive carries now wins where the stored file has none; a value the stored file
    has and the archive does not is kept, because the stored file holds mapped columns the portal
    rows never carry; and a sample the archive no longer returns is kept rather than dropped.
    Returns how many rows there are, which fields arrived, and how many rows gained a title.
    """
    if source is None:
        from ..sources.ena import ENASource

        source = ENASource()
    path = Path(run_dir) / "metadata" / f"{accession}.samples.json"
    resolved = formats.resolve_json(path)
    stored: dict[str, Any] = formats.read_json(resolved) if resolved.exists() else {}

    fresh: dict[str, Any] = {}
    for key, row in (source.sample_rows(accession) or {}).items():
        row = dict(row or {})
        attributes = row.pop("attributes", None)
        mapped = dict(metadata_module.map_archive_fields(row))
        if attributes:
            mapped["attributes"] = dict(attributes)
        for name, value in (stored.get(key) or {}).items():
            mapped.setdefault(name, value)
        mapped.setdefault("sample_accession", key)
        fresh[key] = mapped
    for key, row in (stored or {}).items():
        fresh.setdefault(key, row)

    fields_added = sorted(
        {name for row in fresh.values() for name in row}
        - {name for row in (stored or {}).values() for name in row}
    )
    titles_added = sum(
        1
        for key, row in fresh.items()
        if row.get("sample_title") and not (stored.get(key) or {}).get("sample_title")
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    if backup and resolved.exists():
        formats.write_text(path.with_name(path.name + ".bak"), resolved.read_text())
    formats.write_json(path, fresh)
    gzipped = path.with_name(path.name + ".gz")
    if path.exists() and gzipped.exists():
        # One artefact, not two: the newer stands.
        if path.stat().st_mtime >= gzipped.stat().st_mtime:
            gzipped.unlink()
        else:
            path.unlink()
    return {
        "accession": accession,
        "samples": len(fresh),
        "fields_added": fields_added,
        "titles_added": titles_added,
    }
