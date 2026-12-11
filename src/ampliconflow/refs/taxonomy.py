"""Taxonomy reference data (P1.4): the sintax reference behind the taxonomy stage.

A reference is a sintax-format FASTA (or a vsearch UDB built from one) that says what each
reference sequence is. It is not bundled: these files are large and licence-bound, so one
canonical copy lives under `<root>/refs/`. `fetch` downloads a known reference and
assembles the sintax FASTA; `resolve` turns a name or a path into the file to use; and
`identity` records what a reference is (size and sha256, cached in a sidecar) so every
table can name the reference it was built against.

Two source layouts are handled: GSR ships a tar archive with `_seqs.fasta` and `_taxa.txt`
(two files, `k__`/`p__` ranks), while SILVA and GTDB ship one FASTA with the taxonomy in
the header (SILVA positional ranks, GTDB `d__`/`p__` ranks).
"""

from __future__ import annotations

import fnmatch
import gzip
import hashlib
import re
import shutil
import tarfile
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import httpx

from ..engines import subprocess_runner, which
from ..errors import ConfigError, EngineError, EngineNotAvailable
from ..storage import formats

REFS_SUBDIR = "refs"
CHUNK = 1 << 20

# Rank letters, prefixed (`k__`/`d__`) and the positional order SILVA writes.
_RANK = {"k": "d", "d": "d", "p": "p", "c": "c", "o": "o", "f": "f", "g": "g", "s": "s"}
_RANK_ORDER = ("d", "p", "c", "o", "f", "g", "s")


@dataclass(frozen=True)
class Reference:
    name: str
    description: str
    region: str
    url: str
    filename: str
    udb_filename: str
    layout: str = "tar"  # "tar" (seqs + taxa archive) or "inline" (taxonomy in headers)
    ranked: str = "prefixed"  # "prefixed" (d__/k__) or "positional" (SILVA)
    archive_seqs: str | None = None
    archive_taxa: str | None = None
    # What the reference must carry. "taxonomy" needs sequences *and* a taxonomy file;
    # "sequences" is enough for the identity check (`vsearch --usearch_global`), which asks
    # only whether a read belongs to the gene at all and never reads a label.
    needs: str = "taxonomy"
    # Which marker the reference belongs to, so a caller can pick it from the marker alone
    # (`qc/marker.py` carries each marker's own rules). None where the reference is pasted.
    marker: str | None = None
    # A reference the user downloads by hand, because it has no stable direct URL (UNITE is
    # behind a PlutoF DOI page that is a JS app). `fetch` refuses it and names the step.
    manual: bool = False


# Note: GSR-DB publishes no full-length taxonomy. GSR-DB_full-16S.tar.gz holds
# `*_filt_seqs.fasta` (headers are bare accessions like `>AJ000684`) and a QIIME `.qza`, and
# nothing else. So a full-length SINTAX reference cannot be assembled from it, but the
# sequences are there, which is all the *identity* check needs, and a full-length 16S
# reference is the right one for that check. Hence `needs="sequences"`. For the taxonomy
# stage the full-length reference is SILVA, which carries its lineage in the header.
KNOWN: dict[str, Reference] = {
    "gsr-full": Reference(
        name="gsr-full",
        description="GSR-DB full-length 16S (identity use: no taxonomy is published)",
        region="full",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_full-16S.tar.gz",
        filename="gsr-full.fasta",
        udb_filename="gsr-full.udb",
        layout="tar",
        archive_seqs="*_filt_seqs.fasta",
        needs="sequences",
    ),
    "gsr-v1-v3": Reference(
        name="gsr-v1-v3",
        description="GSR-DB 16S V1-V3 region (sintax)",
        region="V1-V3",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_V1-V3_cluster-1.tar.gz",
        filename="gsr-v1-v3.sintax.fasta",
        udb_filename="gsr-v1-v3.sintax.udb",
        layout="tar",
        archive_seqs="*_seqs.fasta",
        archive_taxa="*_taxa.txt",
    ),
    "gsr-v3-v5": Reference(
        name="gsr-v3-v5",
        description="GSR-DB 16S V3-V5 region (sintax)",
        region="V3-V5",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_V3-V5_cluster-1.tar.gz",
        filename="gsr-v3-v5.sintax.fasta",
        udb_filename="gsr-v3-v5.sintax.udb",
        layout="tar",
        archive_seqs="*_seqs.fasta",
        archive_taxa="*_taxa.txt",
    ),
    "gsr-v4": Reference(
        name="gsr-v4",
        description="GSR-DB 16S V4 region (sintax)",
        region="V4",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_V4_cluster-1.tar.gz",
        filename="gsr-v4.sintax.fasta",
        udb_filename="gsr-v4.sintax.udb",
        layout="tar",
        archive_seqs="*_seqs.fasta",
        archive_taxa="*_taxa.txt",
    ),
    "gsr-v3-v4": Reference(
        name="gsr-v3-v4",
        description="GSR-DB 16S V3-V4 region (sintax)",
        region="V3-V4",
        url="https://manichanh.vhir.org/gsrdb/GSR-DB_V3-V4_cluster-1.tar.gz",
        filename="gsr-v3-v4.sintax.fasta",
        udb_filename="gsr-v3-v4.sintax.udb",
        layout="tar",
        archive_seqs="*_seqs.fasta",
        archive_taxa="*_taxa.txt",
    ),
    "silva": Reference(
        name="silva",
        description="SILVA 138.2 SSU Ref NR99 (sintax)",
        region="full",
        url="https://ftp.arb-silva.de/release_138.2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz",
        filename="silva-138.2.sintax.fasta",
        udb_filename="silva-138.2.sintax.udb",
        layout="inline",
        ranked="positional",
    ),
    "midori2-co1": Reference(
        name="midori2-co1",
        description="MIDORI2 LONGEST CO1 from GenBank 242 (identity use: no lineage is published)",
        region="COI",
        url="https://www.reference-midori.info/download/Databases/GenBank242_2021-02-13/MOTHUR/"
        "longest/MIDORI_LONGEST_GB242_CO1_MOTHUR.fasta.gz",
        filename="midori2-co1.fasta",
        udb_filename="midori2-co1.udb",
        layout="plain",
        needs="sequences",
        marker="COI",
    ),
    "gtdb": Reference(
        name="gtdb",
        description="GTDB bacterial 16S SSU representatives (sintax)",
        region="full",
        url="https://data.gtdb.ecogenomic.org/releases/latest/genomic_files_reps/bac120_ssu_reps.fna.gz",
        filename="gtdb-bac120-ssu.sintax.fasta",
        udb_filename="gtdb-bac120-ssu.sintax.udb",
        layout="inline",
        ranked="prefixed",
    ),
    "unite": Reference(
        name="unite",
        description=(
            "UNITE general release (dynamic) for Fungi (sintax). Downloaded by hand from the "
            "PlutoF DOI page, then converted with tools/unite_to_sintax.py."
        ),
        region="ITS",
        url="https://doi.plutof.ut.ee/doi/10.15156/BIO/3301229",
        filename="unite.sintax.fasta",
        udb_filename="unite.sintax.udb",
        layout="inline",
        ranked="prefixed",
        marker="ITS",
        needs="taxonomy",
        manual=True,
    ),
    "nifh": Reference(
        name="nifh",
        description=(
            "DiazoTIME nifH/D/K nucleotide reference (GTDB r214 taxonomy), converted to "
            "SINTAX (identity and taxonomy use)."
        ),
        region="nifH",
        url="https://zenodo.org/records/15311397",
        filename="nifh.sintax.fasta",
        udb_filename="nifh.sintax.udb",
        layout="inline",
        ranked="prefixed",
        marker="nifH",
        needs="taxonomy",
        manual=True,
    ),
    "nosz": Reference(
        name="nosz",
        description="nosZ clade I/II reference (zhengxf88 nitrogen-sulfur gene database), already SINTAX",
        region="nosZ",
        url="https://raw.githubusercontent.com/zhengxf88/nitrogen-sulfur-gene-database/main/K00376_nosZ.sintax.gz",
        filename="nosz.sintax.fasta",
        udb_filename="nosz.sintax.udb",
        layout="inline",
        ranked="prefixed",
        marker="nosZ",
        needs="taxonomy",
    ),
    "mcra": Reference(
        name="mcra",
        description=(
            "mcrA reference (Vasileiadis update_mcrA_db, NCBI nt curated). Download the "
            "archive by hand and convert the dada2 variant with tools/dada2_to_sintax.py."
        ),
        region="mcrA",
        url="https://github.com/SotiriosVasileiadis/update_mcrA_db",
        filename="mcra.sintax.fasta",
        udb_filename="mcra.sintax.udb",
        layout="inline",
        ranked="prefixed",
        marker="mcrA",
        needs="taxonomy",
        manual=True,
    ),
    "amoa": Reference(
        name="amoa",
        description=(
            "Custom amoA reference built from NCBI Nucleotide (amoA[Gene], 600-1200 bp "
            "records) with each sequence lineage; built by tools/build_amoa_reference.py."
        ),
        region="amoA",
        url="https://www.ncbi.nlm.nih.gov/nuccore/?term=amoA%5BGene%5D+AND+600:1200%5BSLEN%5D",
        filename="amoa.sintax.fasta",
        udb_filename="amoa.sintax.udb",
        layout="inline",
        ranked="prefixed",
        marker="amoA",
        needs="taxonomy",
        manual=True,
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
        reference = KNOWN[str(value)]
        for filename in (reference.udb_filename, reference.filename):
            candidate = refs_dir(root) / filename
            if candidate.is_file():
                return candidate
        raise ConfigError(
            f"taxonomy reference {value!r} is not present under {refs_dir(root)}; "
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


def _sintax_name(name: str) -> str:
    """A rank name with its spaces joined by underscores.

    vsearch reads a FASTA header up to the first space, so a name that keeps one loses
    everything after it. SILVA writes ``Candidatus Xiphinematobacter`` and
    ``Ixodes scapularis endosymbiont``, and a spaced header turned the first into
    ``Candidatus`` and dropped the second entirely. The underscore form is the name the
    rest of the pipeline then carries.
    """
    return "_".join(name.split())


def _to_sintax_prefixed(rank_string: str) -> str:
    parts: list[str] = []
    for piece in rank_string.split(";"):
        piece = piece.strip()
        if len(piece) > 3 and piece[1:3] == "__":
            letter = _RANK.get(piece[0].lower())
            if letter:
                parts.append(f"{letter}:{_sintax_name(piece[3:])}")
    return ",".join(parts)


def _to_sintax_positional(rank_string: str) -> str:
    pieces = [piece.strip() for piece in rank_string.split(";") if piece.strip()]
    return ",".join(
        f"{letter}:{_sintax_name(name)}"
        for letter, name in zip(_RANK_ORDER, pieces, strict=False)
    )


def build_sintax_fasta(seqs_path: str | Path, taxa_path: str | Path, dest: str | Path) -> int:
    """Combine a GSR `_seqs.fasta` and `_taxa.txt` into one sintax FASTA. Returns the count."""
    taxonomy: dict[str, str] = {}
    with open(taxa_path, encoding="utf-8") as handle:
        next(handle, "")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                taxonomy[fields[0].strip()] = fields[1].strip()

    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with open(seqs_path, encoding="utf-8") as source, open(dest, "w", encoding="utf-8") as out:
        current: list[str] = []
        for line in source:
            if line.startswith(">"):
                if current:
                    _write_record(out, current, taxonomy.get(_record_id(current), ""), "prefixed")
                    written += 1
                current = [line[1:].strip()]
            else:
                current.append(line.strip())
        if current:
            _write_record(out, current, taxonomy.get(_record_id(current), ""), "prefixed")
            written += 1
    return written


def build_inline_sintax_fasta(
    source: str | Path, dest: str | Path, *, ranked: str = "prefixed", gzipped: bool = False
) -> int:
    """Rewrite a FASTA whose taxonomy is in the header into a sintax FASTA. Returns the count."""
    opener = gzip.open if gzipped else open
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with opener(source, "rt", encoding="utf-8") as handle, open(dest, "w", encoding="utf-8") as out:
        seq_id: str | None = None
        header = ""
        sequence: list[str] = []
        for line in handle:
            if line.startswith(">"):
                if seq_id is not None:
                    written += _write_inline(out, seq_id, header, sequence, ranked)
                header = line[1:].strip()
                seq_id, _, _ = header.partition(" ")
                sequence = []
            elif seq_id is not None:
                sequence.append(line.strip())
        if seq_id is not None:
            written += _write_inline(out, seq_id, header, sequence, ranked)
    return written


def _write_inline(out, seq_id: str, header: str, sequence: list[str], ranked: str) -> int:
    sintax = _inline_taxonomy(header, ranked)
    out.write(f">{seq_id};tax={sintax}\n{''.join(sequence)}\n")
    return 1


def _record_id(current: list[str]) -> str:
    return current[0].split()[0]


def _inline_taxonomy(header: str, ranked: str) -> str:
    _, _, taxonomy = header.partition(" ")
    taxonomy = taxonomy.strip()
    if taxonomy.endswith("]") and "[" in taxonomy:  # GTDB appends `[locus_tag=...]`
        taxonomy = taxonomy[: taxonomy.rindex("[")].strip()
    if ranked == "positional":
        return _to_sintax_positional(taxonomy)
    return _to_sintax_prefixed(taxonomy)


def _write_record(out, current: list[str], rank_string: str, ranked: str) -> None:
    seq_id = _record_id(current)
    sequence = "".join(current[1:])
    if ranked == "positional":
        sintax = _to_sintax_positional(rank_string)
    else:
        sintax = _to_sintax_prefixed(rank_string)
    out.write(f">{seq_id};tax={sintax}\n{sequence}\n")


def _download(url: str, dest: Path, *, timeout: float = 300.0) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with httpx.Client(follow_redirects=True, timeout=timeout) as client:
        with client.stream("GET", url) as response:
            response.raise_for_status()
            with open(dest, "wb") as handle:
                for chunk in response.iter_bytes():
                    handle.write(chunk)


def _count_records(path: str | Path) -> int:
    """FASTA records in a file, counted in one pass."""
    with Path(path).open("rt", encoding="utf-8", errors="replace") as handle:
        return sum(1 for line in handle if line.startswith(">"))


def build_udb_file(fasta: str | Path, dest: str | Path, *, runner=None) -> None:
    """Build a vsearch UDB from a sintax FASTA (a faster database for `--sintax`).

    vsearch builds UDBs with `--makeudb_usearch`; there is no sintax-specific variant.
    """
    argv = ["vsearch", "--makeudb_usearch", str(fasta), "--output", str(dest)]
    code, out, err = (runner or subprocess_runner)(argv)
    if code != 0:
        raise EngineError(
            f"vsearch --makeudb_usearch failed ({code}): {(err or out).strip()[:200]}"
        )


def fetch(
    name: str,
    root: str | Path,
    *,
    force: bool = False,
    ttl_days: int | None = None,
    build_udb: bool | None = None,
    opener=None,
    builder=None,
    clock=time.time,
) -> dict | None:
    """Download and assemble a known reference under `<root>/refs`, returning its identity.

    Skips work when the reference exists and is fresh; `force` rebuilds, `ttl_days` bounds
    freshness. `build_udb` defaults to building the UDB when vsearch is present (None),
    `True` requires it, `False` skips it. `opener`/`builder` are injectable so tests never
    touch the network or the binary.
    """
    reference = KNOWN.get(name)
    if reference is None:
        raise ConfigError(f"unknown taxonomy reference: {name!r} (known: {', '.join(KNOWN)})")
    if reference.manual:
        raise ConfigError(
            f"{name}: downloaded by hand, not by this tool. Get the UNITE general release from "
            f"{reference.url}, convert it with tools/unite_to_sintax.py, put the result at "
            f"{path_for(name, root)}, and build the UDB with vsearch --makeudb_usearch."
        )
    dest = path_for(name, root)
    if dest.is_file() and not force:
        current = identity(dest, clock=clock)
        if current is not None and (
            ttl_days is None or clock() - current["identified_at"] <= ttl_days * 86_400
        ):
            return current

    opener = opener or _download
    scratch = dest.parent / f".{name}.download"
    scratch.mkdir(parents=True, exist_ok=True)
    try:
        built = scratch / reference.filename
        if reference.layout == "tar":
            archive_seqs = reference.archive_seqs
            archive_taxa = reference.archive_taxa
            if not archive_seqs:
                raise ConfigError(f"{name}: the tar reference needs a sequence file")
            if reference.needs == "taxonomy" and not archive_taxa:
                raise ConfigError(f"{name}: the tar reference needs both a sequence and a tax file")
            archive = scratch / "reference.tar.gz"
            opener(reference.url, archive)
            extracted: dict[str, Path] = {}
            wanted_members = [archive_seqs]
            if reference.needs == "taxonomy":
                wanted_members.append(str(archive_taxa))
            with tarfile.open(archive) as tar:
                members = {Path(m.name).name: m for m in tar.getmembers()}
                for wanted in wanted_members:
                    # A pattern, because the publisher renames members between releases and
                    # an exact name turns that into a KeyError instead of a clear failure.
                    member = next(
                        (m for name, m in sorted(members.items()) if fnmatch.fnmatch(name, wanted)),
                        None,
                    )
                    if member is None:
                        raise ConfigError(
                            f"{reference.url} has no member matching {wanted!r}; "
                            f"it holds: {', '.join(sorted(members)) or '<nothing>'}"
                        )
                    stream = tar.extractfile(member)
                    if stream is None:  # pragma: no cover - a directory with the right name
                        raise ConfigError(f"{reference.url} member {member.name} is not a file")
                    target = scratch / Path(member.name).name
                    target.write_bytes(stream.read())
                    extracted[wanted] = target
            if reference.needs == "taxonomy":
                if archive_seqs is None or archive_taxa is None:
                    raise ConfigError(
                        f"{reference.url} is a taxonomy reference but names no members"
                    )
                count = build_sintax_fasta(extracted[archive_seqs], extracted[archive_taxa], built)
            else:
                # Identity use: the sequences are the whole product.
                shutil.copyfile(extracted[archive_seqs], built)
                count = _count_records(built)
        elif reference.layout == "plain":
            # A sequences-only reference that is already a gzipped FASTA. Nothing is
            # assembled: the file is decompressed and used as it stands. MIDORI2 publishes
            # its marker sets this way (CO1, CO2, CO3, cytb, ND1 to ND6) and carries no
            # lineage in the headers, which the identity check never reads.
            raw = scratch / "reference.fasta.gz"
            opener(reference.url, raw)
            with (
                gzip.open(raw, "rt", encoding="utf-8", errors="replace") as src,
                open(built, "w", encoding="utf-8") as dst,
            ):
                shutil.copyfileobj(src, dst)
            count = _count_records(built)
        else:
            raw = scratch / "reference.fasta.gz"
            opener(reference.url, raw)
            count = build_inline_sintax_fasta(raw, built, ranked=reference.ranked, gzipped=True)
        dest.parent.mkdir(parents=True, exist_ok=True)
        built.replace(dest)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)

    udb = dest.with_name(reference.udb_filename)
    if build_udb is not False:
        try:
            if builder is not None:
                builder(dest, udb)
            elif which("vsearch") is not None:
                build_udb_file(dest, udb)
            elif build_udb:  # explicitly requested, but vsearch is missing
                raise EngineNotAvailable(
                    "vsearch is needed to build a UDB; install it or pass --no-udb"
                )
        except EngineError:
            if build_udb:  # explicitly requested: surface the failure
                raise
            # auto: the FASTA is canonical and the UDB only a speedup, so keep going

    canonical = identity(dest, clock=clock) or {}
    # The UDB is a derived speedup of the same reference, so the reference's own identity is
    # the sintax FASTA's. The UDB's hash is recorded as its own field: a consumer must not
    # read the derived artifact's hash as the reference's. Before this, `fetch` returned the
    # UDB hash when vsearch was present and the FASTA hash when it was not, so the value the
    # release records depended on whether vsearch happened to be installed (found on thar,
    # 2026-09-16).
    udb_sha256 = (identity(udb, clock=clock) or {}).get("sha256") if udb.is_file() else None
    payload = {
        **canonical,
        "source_url": reference.url,
        "sequences": count,
        "sintax_fasta": str(dest),
        "udb": str(udb) if udb.is_file() else None,
        "udb_sha256": udb_sha256,
        "retrieved_at": clock(),
    }
    formats.write_json(dest.with_name(dest.name + ".provenance.json"), payload)
    # Return the recorded document, so a rebuild returns exactly what a fresh read of the
    # sidecar returns (the fresh path returns `identity`, i.e. this same payload).
    return payload


# Rank letters in a UNITE-style taxonomy string (`k__Fungi;p__Ascomycota;...`) to sintax letters.
_RANK_LETTERS = {"k": "d", "d": "d", "p": "p", "c": "c", "o": "o", "f": "f", "g": "g", "s": "s"}


def references_for_marker(marker: str) -> list[Reference]:
    """The references a marker needs: its identity reference and its taxonomy reference."""
    from ..qc.marker import rules_for

    rules = rules_for(marker)
    if rules is None:
        raise ConfigError(f"unknown marker: {marker!r}")
    names = [rules.reference, rules.taxonomy_ref]
    out: list[Reference] = []
    for name in names:
        if name and name in KNOWN and KNOWN[name] not in out:
            out.append(KNOWN[name])
    return out


def _is_archive(path: Path) -> bool:
    return path.name.lower().endswith((".tar.gz", ".tgz", ".tar"))


def _ranks_field(header: str) -> str | None:
    for field in re.split(r"[|\s]+", header.strip()):
        if ";" in field and "__" in field:
            return field
    return None


def _to_sintax(ranks: str) -> str:
    parts = [
        piece
        for piece in ranks.split(";")
        if len(piece) > 3 and piece[1:3] == "__" and piece[0].lower() in _RANK_LETTERS
    ]
    return ",".join(f"{_RANK_LETTERS[piece[0].lower()]}:{piece[3:]}" for piece in parts)


def _sintax_from_header(header: str) -> str:
    """The sintax taxonomy for a record, from `;tax=` or a rank string in the header."""
    if ";tax=" in header:
        return header.split(";tax=", 1)[1].strip()
    ranks = _ranks_field(header)
    if ranks:
        return _to_sintax(ranks)
    raise ConfigError(f"cannot read a taxonomy from a reference header: {header[:100]!r}")


def _sintax_id(header: str) -> str:
    ranks = _ranks_field(header) or ""
    ident = header[: header.rfind(ranks)].rstrip("| ") if ranks else ""
    return ident or header.split("|", 1)[0].split(" ", 1)[0]


def write_sintax_fasta(source: str | Path, dest: str | Path) -> int:
    """Rewrite a reference FASTA as `>id;tax=...`; returns the record count."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with open(source, encoding="utf-8", errors="replace") as handle, open(dest, "w") as out:
        header, chunks = None, []
        for line in handle:
            if line.startswith(">"):
                if header is not None and chunks:
                    out.write(
                        f">{_sintax_id(header)};tax={_sintax_from_header(header)}\n{''.join(chunks)}\n"
                    )
                    written += 1
                header, chunks = line[1:].strip(), []
            elif header is not None:
                chunks.append(line.strip())
        if header is not None and chunks:
            out.write(
                f">{_sintax_id(header)};tax={_sintax_from_header(header)}\n{''.join(chunks)}\n"
            )
            written += 1
    return written


def _fasta_from_archive(archive: Path, folder: Path) -> Path:
    with tarfile.open(archive) as tar:
        member = next(
            (
                m
                for m in tar.getmembers()
                if m.name.endswith((".fasta", ".fa", ".fna")) and "_dev" not in m.name.lower()
            ),
            None,
        )
        if member is None:
            raise ConfigError(f"{archive} holds no FASTA to install")
        stream = tar.extractfile(member)
        if stream is None:
            raise ConfigError(f"{archive} member {member.name} is not a file")
        target = folder / Path(member.name).name
        target.write_bytes(stream.read())
        return target


def install_manual(
    name: str,
    source: str | Path,
    root: str | Path,
    *,
    force: bool = False,
    builder=None,
    build_udb: bool | None = None,
    engine: str = "vsearch",
    clock=time.time,
) -> dict:
    """Install a by-hand reference (UNITE) from a downloaded file into `<root>/refs`.

    Accepts the publisher's archive (a `.tgz` holding `*general_release*.fasta`) or the FASTA
    itself, converts it to the sintax layout, writes it, and builds the UDB. An empty or
    unreadable taxonomy raises rather than writing a bad reference.
    """
    reference = KNOWN.get(name)
    if reference is None:
        raise ConfigError(f"unknown taxonomy reference: {name!r} (known: {', '.join(KNOWN)})")
    src = Path(source)
    if not src.is_file():
        raise ConfigError(f"no file at {source!r}")
    dest = path_for(name, root)
    if dest.is_file() and not force:
        return {**(identity(dest, clock=clock) or {}), "note": "already present; pass force=True"}
    with tempfile.TemporaryDirectory() as folder:
        fasta = _fasta_from_archive(src, Path(folder)) if _is_archive(src) else src
        try:
            count = write_sintax_fasta(fasta, dest)
        except ConfigError:
            dest.unlink(missing_ok=True)
            raise
        if count == 0:
            dest.unlink(missing_ok=True)
            raise ConfigError(f"{src} holds no reference records")
    udb = dest.with_name(reference.udb_filename)
    if build_udb is not False:
        try:
            if builder is not None:
                builder(dest, udb)
            elif which(engine) is not None:
                build_udb_file(dest, udb)
            elif build_udb:
                raise EngineNotAvailable(f"{engine} is needed to build a UDB; install it")
        except EngineError:
            if build_udb:
                raise
    canonical = identity(dest, clock=clock) or {}
    payload = {
        **canonical,
        "sequences": count,
        "sintax_fasta": str(dest),
        "udb": str(udb) if udb.is_file() else None,
        "source_file": str(src),
        "installed_at": clock(),
    }
    formats.write_json(dest.with_name(dest.name + ".provenance.json"), payload)
    return payload
