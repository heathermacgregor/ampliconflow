"""Taxonomy reference data (P1.4): the sintax reference behind the taxonomy stage.

A reference is a sintax-format FASTA (or a vsearch UDB built from one) that says what each
reference sequence is. It is not bundled: it lives under `<root>/refs/` as one canonical
copy, because these files are large and licence-bound. `fetch` downloads a known reference
and assembles the sintax FASTA; `resolve` turns a name or a path into the file to use; and
`identity` records what a reference is (size and sha256, cached in a sidecar) so every
table can name the reference it was built against.
"""

from __future__ import annotations

import hashlib
import tarfile
import time
from dataclasses import dataclass
from pathlib import Path

import httpx

from ..errors import ConfigError
from ..storage import formats

REFS_SUBDIR = "refs"
CHUNK = 1 << 20

# The QIIME/Greengenes rank letters mapped onto vsearch's sintax ranks (kingdom -> domain).
_RANK = {"k": "d", "d": "d", "p": "p", "c": "c", "o": "o", "f": "f", "g": "g", "s": "s"}


@dataclass(frozen=True)
class Reference:
    name: str
    description: str
    url: str
    archive_seqs: str
    archive_taxa: str
    filename: str
    region: str


KNOWN: dict[str, Reference] = {
    "gsr-v4": Reference(
        name="gsr-v4",
        description="GSR-DB 16S V4 region (sintax)",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_V4_cluster-1.tar.gz",
        archive_seqs="GSR-DB_V4_cluster-1_seqs.fasta",
        archive_taxa="GSR-DB_V4_cluster-1_taxa.txt",
        filename="gsr-v4.sintax.fasta",
        region="V4",
    ),
    "gsr-v3-v4": Reference(
        name="gsr-v3-v4",
        description="GSR-DB 16S V3-V4 region (sintax)",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_V3-V4_cluster-1.tar.gz",
        archive_seqs="GSR-DB_V3-V4_cluster-1_seqs.fasta",
        archive_taxa="GSR-DB_V3-V4_cluster-1_taxa.txt",
        filename="gsr-v3-v4.sintax.fasta",
        region="V3-V4",
    ),
    "gsr-full": Reference(
        name="gsr-full",
        description="GSR-DB full-length 16S (sintax)",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_full-16S.tar.gz",
        archive_seqs="GSR-DB_full-16S_seqs.fasta",
        archive_taxa="GSR-DB_full-16S_taxa.txt",
        filename="gsr-full.sintax.fasta",
        region="full",
    ),
}


def known() -> list[Reference]:
    return list(KNOWN.values())


def refs_dir(root: str | Path) -> Path:
    return Path(root) / REFS_SUBDIR


def path_for(name: str, root: str | Path) -> Path:
    if name not in KNOWN:
        raise ConfigError(f"unknown taxonomy reference: {name!r} (known: {', '.join(KNOWN)})")
    return refs_dir(root) / KNOWN[name].filename


def resolve(value: str | Path, root: str | Path) -> Path:
    """A reference as a usable path, from a file path or a known name under `<root>/refs`."""
    path = Path(value)
    if path.is_file():
        return path
    if str(value) in KNOWN:
        candidate = path_for(str(value), root)
        if candidate.is_file():
            return candidate
        raise ConfigError(
            f"taxonomy reference {value!r} is not present at {candidate}; "
            f"run: ampflow refs taxonomy fetch {value}"
        )
    raise ConfigError(
        f"taxonomy reference not found: {value} (pass a file, or one of: {', '.join(KNOWN)})"
    )


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK), b""):
            digest.update(chunk)
    return digest.hexdigest()


def identity(path: str | Path, *, clock=time.time) -> dict | None:
    """What a reference is: path, size and sha256, with the hash cached in a sidecar.

    Returns None when the file does not exist, so a caller can record "no reference".
    """
    path = Path(path)
    if not path.is_file():
        return None
    sidecar = path.with_name(path.name + ".provenance.json")
    stat = path.stat()
    if sidecar.is_file():
        try:
            cached = formats.read_json(sidecar)
            same_size = cached.get("size_bytes") == stat.st_size
            same_time = cached.get("modified_at") == stat.st_mtime
            if same_size and same_time:
                return cached
        except (OSError, ValueError):
            pass
    payload = {
        "path": str(path),
        "name": path.name,
        "size_bytes": stat.st_size,
        "modified_at": stat.st_mtime,
        "sha256": _sha256(path),
        "identified_at": clock(),
    }
    formats.write_json(sidecar, payload)
    return payload


def build_sintax_fasta(seqs_path: str | Path, taxa_path: str | Path, dest: str | Path) -> int:
    """Combine a GSR `_seqs.fasta` and `_taxa.txt` into one sintax FASTA. Returns the count.

    The taxonomy is rewritten from `k__Bacteria; p__...` into vsearch's `d:...,p:...`, with
    the kingdom rank mapped to domain.
    """
    taxonomy: dict[str, str] = {}
    with open(taxa_path, encoding="utf-8") as handle:
        header = next(handle, "")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            taxonomy[fields[0].strip()] = fields[1].strip()

    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with open(seqs_path, encoding="utf-8") as source, open(dest, "w", encoding="utf-8") as out:
        current: list[str] = []
        for line in source:
            if line.startswith(">"):
                if current:
                    _write_record(out, current, taxonomy)
                    written += 1
                current = [line[1:].strip()]
            else:
                current.append(line.strip())
        if current:
            _write_record(out, current, taxonomy)
            written += 1
    _ = header
    return written


def _write_record(out, current: list[str], taxonomy: dict[str, str]) -> None:
    seq_id = current[0].split()[0]
    sequence = "".join(current[1:])
    rank = taxonomy.get(seq_id, "")
    out.write(f">{seq_id};tax={_to_sintax(rank)}\n{sequence}\n")


def _to_sintax(rank_string: str) -> str:
    parts: list[str] = []
    for piece in rank_string.split(";"):
        piece = piece.strip()
        if len(piece) > 3 and piece[1:3] == "__":
            letter = _RANK.get(piece[0].lower())
            if letter:
                parts.append(f"{letter}:{piece[3:]}")
    return ",".join(parts)


def _download(url: str, dest: Path, *, timeout: float = 120.0) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with httpx.Client(follow_redirects=True, timeout=timeout) as client:
        with client.stream("GET", url) as response:
            response.raise_for_status()
            with open(dest, "wb") as handle:
                for chunk in response.iter_bytes():
                    handle.write(chunk)


def fetch(
    name: str,
    root: str | Path,
    *,
    force: bool = False,
    ttl_days: int | None = None,
    opener=None,
    clock=time.time,
) -> dict | None:
    """Download and assemble a known reference under `<root>/refs`, returning its identity.

    Skips work when the reference exists and is fresh; `force` rebuilds, `ttl_days` bounds
    freshness. `opener` is injectable so tests never touch the network.
    """
    reference = KNOWN.get(name)
    if reference is None:
        raise ConfigError(f"unknown taxonomy reference: {name!r} (known: {', '.join(KNOWN)})")
    dest = path_for(name, root)
    if dest.is_file() and not force:
        current = identity(dest, clock=clock)
        if ttl_days is None or clock() - current["identified_at"] <= ttl_days * 86_400:
            return current

    opener = opener or _download
    scratch = dest.parent / f".{name}.download"
    scratch.mkdir(parents=True, exist_ok=True)
    archive = scratch / "reference.tar.gz"
    try:
        opener(reference.url, archive)
        with tarfile.open(archive) as tar:
            members = {Path(m.name).name: m for m in tar.getmembers()}
            for wanted in (reference.archive_seqs, reference.archive_taxa):
                stream = tar.extractfile(members[wanted])
                if stream is None:  # pragma: no cover - a directory with the right name
                    raise ConfigError(f"{reference.url} has no file named {wanted}")
                (scratch / wanted).write_bytes(stream.read())
        built = scratch / reference.filename
        count = build_sintax_fasta(
            scratch / reference.archive_seqs, scratch / reference.archive_taxa, built
        )
        dest.parent.mkdir(parents=True, exist_ok=True)
        built.replace(dest)
    finally:
        import shutil

        shutil.rmtree(scratch, ignore_errors=True)

    current = identity(dest, clock=clock)
    formats.write_json(
        dest.with_name(dest.name + ".provenance.json"),
        {
            **current,
            "source_url": reference.url,
            "sequences": count,
            "retrieved_at": clock(),
        },
    )
    return current
