"""Build a tree into an existing release, when the run directory is gone.

Most of the archive was processed before run directories were kept on scratch. Those
releases still carry `sequences/<accession>.fasta.gz`, which is exactly what a tree needs:
the representative sequences are the tips. So the tree can be rebuilt from the release
itself, without the denoise, the taxonomy or the reads.

The release contract has to survive the edit. Writing a file into a release directory and
leaving the manifest alone would produce a release whose recorded hashes no longer describe
its contents, which is the failure that `validate-release` exists to catch. This module
therefore rewrites the file list, the RO-Crate and the checksums, then validates.
"""

from __future__ import annotations

import gzip
import tempfile
from pathlib import Path
from typing import Any

from .storage import formats
from .publish.exchange import write_ro_crate
from .publish.validate import require_valid_release
from .tree import build_tree, TREE_DIR

# Files this module rewrites, and therefore must not hash as if they were inputs.
GENERATED = {"manifest.json", "checksums.txt", "ro-crate-metadata.json", "provenance.jsonl"}

# FastTree fails outright on very large alignments, and a tree over 30,000 tips would take
# longer than the study is worth in a batch. Over the cap the study is reported as skipped
# with the count, rather than silently producing a truncated tree that would understate
# phylogenetic diversity.
MAX_TIPS = 60_000


def _sequence_file(release_dir: Path) -> Path | None:
    directory = release_dir / "sequences"
    if not directory.is_dir():
        return None
    candidates = sorted(directory.glob("*.fasta*")) + sorted(directory.glob("*.fa*"))
    return candidates[0] if candidates else None


# FastTree splits a tip name at the first colon and then complains that the names are not
# unique, which is what a release using "region:ASV_1" headers produces. Rewriting the
# separator keeps the identifier and keeps it unique.
NAME_TRANSLATION = str.maketrans({":": "_", ",": "_", "|": "_", "(": "_", ")": "_", ";": "_"})


def _prepare(source: Path, destination: Path) -> tuple[int, int]:
    """Rewrite the FASTA with FastTree-safe names, counting records and collisions."""
    opener = gzip.open if source.suffix == ".gz" else open
    total = 0
    duplicates = 0
    seen: set[str] = set()
    with opener(source, "rt", encoding="utf-8", errors="replace") as handle, \
            destination.open("w", encoding="utf-8") as out:
        for line in handle:
            if not line.startswith(">"):
                out.write(line)
                continue
            total += 1
            name = line[1:].split()[0].strip().translate(NAME_TRANSLATION)
            if name in seen:
                duplicates += 1
            else:
                seen.add(name)
            out.write(f">{name}\n")
    return total, duplicates


def build_from_release(release_dir: str | Path, *, threads: int = 2, force: bool = False) -> dict[str, Any]:
    """Build the alignment and tree inside `release_dir` and keep the contract valid."""
    out = Path(release_dir)
    manifest_path = formats.resolve_json(out / "manifest.json")
    if not manifest_path.is_file():
        raise FileNotFoundError(f"no manifest at {manifest_path}")
    manifest = formats.read_json(manifest_path)

    source = _sequence_file(out)
    if source is None:
        return {"status": "skipped", "reason": "no representative sequences in the release"}
    with tempfile.TemporaryDirectory() as tmp:
        features = Path(tmp) / "features.fa"
        tips, duplicates = _prepare(source, features)
        if duplicates:
            return {"status": "skipped",
                    "reason": f"{duplicates} duplicate sequence identifiers; the tree could not "
                              "be matched back to the count table"}
        if tips > MAX_TIPS:
            return {"status": "skipped",
                    "reason": f"{tips} representative sequences exceeds the {MAX_TIPS} tip cap"}
        # Force the alignment. A previous attempt leaves features.aligned.fa behind, and
        # that file was built from the original names; reusing it would hand FastTree the
        # very collision this function exists to avoid.
        result = build_tree(features, out / TREE_DIR, threads=threads, force=True)
    if result is None:
        raise RuntimeError("mafft or FastTree is not installed; no tree built")

    refresh_contract(out, manifest, processing)


def refresh_contract(out: Path, manifest: dict[str, Any], processing: dict[str, Any]) -> None:
    """Rewrite the file list, RO-Crate, checksums and manifest, then validate.

    Shared by every stage that adds or replaces a file in an existing release: the tree
    builder, the analysis backfill. Without this the manifest describes the previous
    contents and `validate-release` correctly refuses the release.
    """
    manifest["processing"] = processing
    files = [
        {
            "path": str(item.relative_to(out)),
            "bytes": item.stat().st_size,
            "sha256": formats.sha256_file(item),
        }
        for item in sorted(out.rglob("*"))
        if item.is_file() and item.name not in GENERATED
    ]
    crate = out / "ro-crate-metadata.json"
    write_ro_crate(
        crate,
        dataset_id=manifest.get("dataset_id") or out.name,
        title=manifest.get("title") or out.name,
        description=manifest.get("description") or "",
        created_at=manifest.get("created_at") or "",
        license_id=(manifest.get("license") or {}).get("id", "CC-BY-4.0"),
        license_url=(manifest.get("license") or {}).get(
            "url", "https://creativecommons.org/licenses/by/4.0/"
        ),
        citation=manifest.get("citation") or "",
        files=files,
        processing=processing,
        publication=manifest.get("publication"),
    )
    files.append({"path": crate.name, "bytes": crate.stat().st_size,
                  "sha256": formats.sha256_file(crate)})
    manifest["files"] = files
    formats.write_json(formats.resolve_json(out / "manifest.json"), manifest,
                       pretty_under_bytes=None)
    (out / "checksums.txt").write_text(
        "\n".join(f"{entry['sha256']}  {entry['path']}" for entry in files) + "\n",
        encoding="utf-8",
    )
    require_valid_release(out)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Build a tree into an existing release")
    parser.add_argument("release_dir")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    arguments = parser.parse_args()
    summary = build_from_release(arguments.release_dir, threads=arguments.threads,
                                 force=arguments.force)
    if summary.get("status") == "skipped":
        print(f"SKIPPED {arguments.release_dir}: {summary['reason']}")
    else:
        print(summary)
