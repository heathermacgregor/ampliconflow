"""Read layout classification: what sits in front of the insert, per read.

Real files are heterogeneous. In one file, some reads carry a 12 bp barcode plus a
spacer before the primer, some start straight at the primer, some have been trimmed
already, some have adapter read-through at the far end, and the occasional read holds two
amplicons or a primer site in the middle. Rate-based checks show that mixture but do not
decompose it, and trimming needs the decomposition: trim only the elements that are
actually present on that read, and leave already-trimmed reads untouched.

Terms, because they get used loosely: a *library* is the prepared pool of DNA (adapters,
primers, barcodes, layout), a *file* is one FASTQ file and is the unit this report covers,
and a *run* is one sequencing run, which has one file when single-end and two when paired.

This module walks each read and labels the elements it finds, with offsets:

    [barcode][spacer][forward primer][insert][reverse primer or adapter remnant]

The file-level report is a composition, for example: 55% barcode plus primer with a
modal leader of 14 bases, 20% already trimmed, 15% primer with adapter read-through, 10%
carrying a primer site somewhere in the middle.

Design consequences this supports:
- Barcoded libraries show up as a modal leader length, so the primer site is not treated
  as noise just because it does not start at base zero. Barcode presence is a property of
  the library preparation, which is why a design shows up across the reads of a file.
- Trimming can be idempotent per read, which matters when a file is partly trimmed.
- Odd layouts are flagged rather than silently trimmed: an internal primer site, a
  primer at both ends of a short read, adapter read-through.

Origin: new. The legacy tree assumed a single uniform read layout and trimmed blind.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import dnaio

from . import primers as primer_qc
from .primer_data import by_name

DEFAULT_MAX_READS = 2_000
DEFAULT_LEADER_MAX = 25
DEFAULT_MIN_INSERT = 50
ADAPTER_TAIL = 40

# Layout archetypes.
TRIMMED = "trimmed"
BARE_PRIMER = "primer_bare"
SPACER_PRIMER = "spacer_primer"
OFFSET_PRIMER = "primer_offset"
NO_READ = "unclassified"

# A leader length is treated as a barcode design when this share of primer-bearing reads
# share the same length. Below it, leaders are reported as scattered, which is what an
# internal conserved site looks like.
LEADER_CONSISTENCY = 0.60
LEADER_MIN = 4
LEADER_MAX_PLAUSIBLE = 20

ADAPTERS = primer_qc.ADAPTERS


@dataclass(frozen=True)
class Layout:
    """The elements found on one read."""

    archetype: str
    leader_length: int
    leader: str
    primer: str | None = None
    primer_mismatches: int | None = None
    primer_length: int = 0
    reverse_primer: str | None = None
    adapter: str | None = None
    internal_primer: str | None = None
    short_insert: bool = False

    @property
    def barcoded(self) -> bool:
        """Per-read call only; the file-level report decides whether leaders are barcodes."""
        return self.archetype == OFFSET_PRIMER


def _primer_length(name: str | None) -> int:
    """Length of a primer's reference sequence, longest variant when names repeat."""
    if not name:
        return 0
    variants = by_name().get(name.upper(), ())
    return max((len(primer.seq) for primer in variants), default=0)


def _adapter_in(sequence: str) -> str | None:
    """Adapter read-through at the far end of the read, either strand."""
    tail = sequence[-ADAPTER_TAIL:]
    reverse = primer_qc.reverse_complement(tail)
    for name, adapter in ADAPTERS.items():
        if adapter in tail or adapter in reverse:
            return name
    return None


def _best_hit(hits: list, *, prefer: str):
    """Pick the most specific hit at the relevant end.

    Several primers often match the same site, and a shorter one is a prefix of a longer
    one. Choosing the longest match avoids leaving primer residues behind after trimming.
    """
    if not hits:
        return None
    if prefer == "start":
        # Fewest mismatches first, then nearest the read start, then the longest primer.
        return max(hits, key=lambda hit: (-hit.mismatches, -hit.offset, hit.length))
    # Fewest mismatches first, then nearest the read end, then the longest primer.
    return max(hits, key=lambda hit: (-hit.mismatches, hit.offset, hit.length))


def classify_read(
    sequence: str,
    *,
    leader_max: int = DEFAULT_LEADER_MAX,
    min_insert: int = DEFAULT_MIN_INSERT,
    max_mismatches: int = primer_qc.DEFAULT_MAX_MISMATCHES,
    error_rate: float = primer_qc.DEFAULT_ERROR_RATE,
) -> Layout:
    """Classify one read's layout."""
    text = sequence.upper()
    if not text:
        return Layout(NO_READ, 0, "")

    hits = primer_qc.scan_sequence(
        text,
        window=max(100, leader_max * 2),
        max_mismatches=max_mismatches,
        error_rate=error_rate,
        anchor_tolerance=leader_max,
        ends=("5prime", "3prime", "any"),
    )

    forward = _best_hit(
        [hit for hit in hits if hit.orientation == "forward" and hit.end == "5prime"],
        prefer="start",
    )
    reverse = _best_hit(
        [hit for hit in hits if hit.orientation == "reverse" and hit.end == "3prime"],
        prefer="end",
    )
    internal = next(
        (
            hit
            for hit in hits
            if hit.end == "any"
            and hit.orientation in ("forward", "reverse")
            and hit.offset > leader_max
            and hit.offset < len(text) - leader_max
        ),
        None,
    )
    adapter = _adapter_in(text)

    if forward is None:
        return Layout(
            TRIMMED, 0, "", adapter=adapter, internal_primer=internal.name if internal else None
        )

    leader = text[: forward.offset]
    if not leader:
        archetype = BARE_PRIMER
    elif set(leader) <= {"N"}:
        archetype = SPACER_PRIMER
    else:
        archetype = OFFSET_PRIMER

    short_insert = False
    if reverse is not None:
        insert_length = len(text) - forward.offset - (len(text) - reverse.offset)
        short_insert = insert_length < min_insert

    return Layout(
        archetype=archetype,
        leader_length=len(leader),
        leader=leader,
        primer=forward.name,
        primer_mismatches=forward.mismatches,
        primer_length=_primer_length(forward.name),
        reverse_primer=reverse.name if reverse else None,
        adapter=adapter,
        internal_primer=internal.name if internal else None,
        short_insert=short_insert,
    )


@dataclass(frozen=True)
class StructureReport:
    """File-level layout composition."""

    path: str
    reads_examined: int
    archetypes: dict[str, int]
    leader_lengths: tuple[tuple[int, int], ...]
    barcode_diversity: float
    modal_leader_share: float
    interpretation: str | None
    adapter_rate: float
    internal_primer_rate: float
    short_insert_rate: float
    evidence: tuple[str, ...] = field(default_factory=tuple)

    @property
    def dominant(self) -> str | None:
        if not self.archetypes:
            return None
        return max(self.archetypes.items(), key=lambda item: item[1])[0]


def structure_report(
    path: str | Path,
    *,
    max_reads: int = DEFAULT_MAX_READS,
    leader_max: int = DEFAULT_LEADER_MAX,
    min_insert: int = DEFAULT_MIN_INSERT,
) -> StructureReport:
    """Classify layouts across a FASTQ file and summarise the composition."""
    archetypes: Counter[str] = Counter()
    leaders: Counter[str] = Counter()
    leader_lengths: Counter[int] = Counter()
    adapters = 0
    internal = 0
    short_inserts = 0
    reads = 0

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            reads += 1
            layout = classify_read(record.sequence, leader_max=leader_max, min_insert=min_insert)
            archetypes[layout.archetype] += 1
            if layout.leader:
                leaders[layout.leader] += 1
                leader_lengths[layout.leader_length] += 1
            if layout.adapter:
                adapters += 1
            if layout.internal_primer:
                internal += 1
            if layout.short_insert:
                short_inserts += 1

    total = reads or 1
    leader_total = sum(leader_lengths.values())
    barcode_diversity = len(leaders) / leader_total if leader_total else 0.0
    modal_length, modal_count = (leader_lengths.most_common(1) or [(0, 0)])[0]
    modal_leader_share = modal_count / leader_total if leader_total else 0.0
    interpretation: str | None = None
    if leader_total:
        if (
            modal_leader_share >= LEADER_CONSISTENCY
            and barcode_diversity >= 0.30
            and LEADER_MIN <= modal_length <= LEADER_MAX_PLAUSIBLE
        ):
            interpretation = (
                f"barcoded library: modal leader {modal_length} bp in "
                f"{modal_leader_share:.0%} of primer-bearing reads, {len(leaders)} distinct leaders"
            )
        else:
            interpretation = (
                f"leader lengths not barcode-like (modal {modal_length} bp in "
                f"{modal_leader_share:.0%}, {len(leaders)} distinct leaders): likely internal "
                "conserved sites rather than barcodes"
            )
    composition = ", ".join(
        f"{name} {count / total:.0%}" for name, count in archetypes.most_common()
    )
    evidence = [f"{reads} reads; composition: {composition}"]
    if interpretation:
        evidence.append(interpretation)
    if leader_lengths:
        common = leader_lengths.most_common(3)
        evidence.append(
            f"leader lengths (bases before the primer): {common}; {len(leaders)} distinct leaders"
        )
    if adapters:
        evidence.append(f"adapter read-through in {adapters / total:.1%} of reads")
    if internal:
        evidence.append(
            f"primer site in the middle of the read in {internal / total:.1%} of reads "
            "(possible concatenated mates or chimeric reads)"
        )
    if short_inserts:
        evidence.append(
            f"implausibly short insert between both primers in {short_inserts / total:.1%} of reads"
        )

    return StructureReport(
        path=str(path),
        reads_examined=reads,
        archetypes=dict(archetypes.most_common()),
        leader_lengths=tuple(leader_lengths.most_common(3)),
        barcode_diversity=barcode_diversity,
        modal_leader_share=modal_leader_share,
        interpretation=interpretation,
        adapter_rate=adapters / total,
        internal_primer_rate=internal / total,
        short_insert_rate=short_inserts / total,
        evidence=tuple(evidence),
    )
