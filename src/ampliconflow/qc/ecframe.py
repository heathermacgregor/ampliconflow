"""Anchoring alignment coordinates into the E. coli frame of the region table.

The GSR full-length references are not frame-normalised. Each is an in-silico amplicon
extract, so a primer motif sits at a different offset in every reference: measured across
all 90,231 gsr-full references, the 341F motif falls anywhere from 147 to 449 (median 312),
515F from 312 to 612 (median 477), and 806R from 585 to 883 (median 749), where E. coli
numbering puts them near 340, 514 and 785. Reference lengths run 1,255 to 1,652 bp. A raw
target coordinate therefore depends on which reference a read hit, and cannot be compared
with `subfragment.V_REGIONS` or with another read.

Anchoring removes that dependence: for each hit, take the reference's own offset for the
primer motif nearest the placement, and shift the placement by the difference between that
motif's E. coli position and its offset in the reference. Measured on PRJEB107172, anchoring
collapses the R1 starts from a spread of about 200 bp to a single coordinate (E. coli 341,
4,587 of 4,607 reads) and the R2 ends to a single coordinate (E. coli 805, 4,265 of 4,777).
The motifs are the primers as they sit on the forward strand, so a read that still carries
its primer and a read with the primer trimmed both land in the same frame.

The per-reference offsets are built once from a reference fasta and cached beside it.
"""

from __future__ import annotations

import gzip
import json
import re
from collections.abc import Iterator, Mapping
from pathlib import Path

# Forward-strand primer motifs and the E. coli coordinate of the motif's first base.
# 806R binds the reverse strand, so its motif is the reverse complement of the primer.
PRIMER_MOTIFS: dict[str, tuple[str, int]] = {
    "341F": ("CCTACGGGNGGCWGCAG", 341),
    "515F": ("GTGYCAGCMGCCGCGGTAA", 515),
    "806R": ("ATTAGAWACCCBNGTAGTCC", 786),
}

IUPAC_TO_REGEX: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}

INDEX_SUFFIX = ".frames.json.gz"
SLACK = 25  # bp: how far an anchor motif may sit outside a placement and still be used


def compile_motif(motif: str) -> re.Pattern[str]:
    """A case-insensitive regex for an IUPAC motif."""
    return re.compile("".join(IUPAC_TO_REGEX[base] for base in motif.upper()), re.IGNORECASE)


def motif_offset(sequence: str, motif: str) -> int | None:
    """The 0-based offset of a motif's first occurrence, or None when it is absent."""
    match = compile_motif(motif).search(sequence)
    return match.start() if match else None


def read_fasta(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield `(id, sequence)` pairs; the id is the header up to the first space."""
    name: str | None = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks).upper()


def build_index(
    fasta: str | Path, motifs: Mapping[str, tuple[str, int]] = PRIMER_MOTIFS
) -> dict[str, dict[str, int | None]]:
    """Per-reference offsets for every motif: `{reference: {motif: offset or None}}`."""
    index: dict[str, dict[str, int | None]] = {}
    for name, sequence in read_fasta(fasta):
        index[name] = {key: motif_offset(sequence, motif) for key, (motif, _) in motifs.items()}
    return index


def index_path(fasta: str | Path) -> Path:
    """Where the cached index for a reference fasta lives."""
    return Path(str(fasta) + INDEX_SUFFIX)


def save_index(index: Mapping[str, Mapping[str, int | None]], path: str | Path) -> None:
    with gzip.open(path, "wt") as handle:
        json.dump(index, handle)


def load_index(path: str | Path) -> dict[str, dict[str, int | None]]:
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def reference_fasta(reference: str | Path) -> Path | None:
    """The reference fasta for a reference path.

    Accepts either the UDB (`x.udb` -> the `x.fasta` beside it) or a fasta path, because a
    caller that resolves "the identity reference" may hand over either one and must not get
    a silently missing index out of it.
    """
    text = str(reference)
    if text.endswith(".udb"):
        candidate = Path(text[: -len(".udb")] + ".fasta")
        return candidate if candidate.exists() else None
    if text.endswith((".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz")):
        candidate = Path(text)
        return candidate if candidate.exists() else None
    return None


def ensure_index_for(udb: str | Path) -> dict[str, dict[str, int | None]] | None:
    """The primer-offset index for a UDB's reference fasta, or None when there is no fasta."""
    fasta = reference_fasta(udb)
    return ensure_index(fasta) if fasta is not None else None


def ensure_index(
    fasta: str | Path, motifs: Mapping[str, tuple[str, int]] = PRIMER_MOTIFS
) -> dict[str, dict[str, int | None]]:
    """The cached index for a fasta, building and saving it on first use."""
    cached = index_path(fasta)
    if cached.exists():
        return load_index(cached)
    index = build_index(fasta, motifs)
    save_index(index, cached)
    return index


def _distance_to_edge(offset: int, start: int, end: int) -> int:
    """How far a motif offset sits from the nearer end of a placement.

    Distance to the nearer *edge*, not to the interval. A primer sits at an amplicon end, so
    a motif at a read's start or end is the primer that made it, while a motif in the middle
    of a long read is a conserved sequence that happens to be inside. Measured consequence:
    on a V3-V4 read spanning E. coli 341-642, choosing by interval distance picks 515F (which
    is inside) over 341F (which is at the start) and shifts the placement by the few bases
    that separate the two motifs' frames.
    """
    return min(abs(offset - start), abs(offset - end))


def anchor(
    start: int,
    end: int,
    offsets: Mapping[str, int | None],
    *,
    slack: int = SLACK,
    motifs: Mapping[str, tuple[str, int]] = PRIMER_MOTIFS,
) -> tuple[int, int] | None:
    """A placement in E. coli coordinates, or None when no motif is near enough.

    The nearest motif by offset decides the shift, and the whole placement moves with it, so
    the span stays the read's own span. Returns None rather than guessing when every motif on
    that reference sits further than `slack` from the placement.
    """
    best: tuple[int, str] | None = None
    shift: int | None = None
    for key, offset in offsets.items():
        motif = motifs.get(key)
        if motif is None or offset is None:
            continue
        distance = _distance_to_edge(offset, start, end)
        if best is not None and distance > best[0]:
            continue
        chosen = (distance, key)
        if best is None or chosen < best:
            best = chosen
            shift = motif[1] - offset
    if best is None or shift is None or best[0] > slack:
        return None
    return start + shift, end + shift
