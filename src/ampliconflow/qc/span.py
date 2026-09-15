"""Where reads sit on the 16S gene, taken from the alignment coordinates.

Hit rates cannot tell one region from another, because a read covering V4 also covers the V4
part of a V3-V4 database. What can tell them apart is *where* the read aligns. The UC format
that `vsearch --usearch_global` writes carries a CIGAR for every hit, from which the target
coordinates and the query coordinates within the read are read back, so both questions are
answerable from one run:

- **which span of 16S the library covers** (the amplicon), from the target coordinates;
- **whether trimming worked**, from the query coordinates: a primer removed cleanly leaves
  every read starting at the same place, a failed trim leaves them ragged.

Nothing here guesses. A span that is not consistent is reported as not consistent, with the
numbers that decided it.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from statistics import median

from .subfragment import region_for_positions

FLOOR = 5  # bp: how far a read may sit from the median start or end and still be "the same"
MIN_SHARE = 0.6  # and how many reads must sit there for the span to be called consistent


@dataclass(frozen=True)
class AlignedRead:
    """One read's placement, in the reference's coordinates and within the read."""

    query: str
    identity: float
    length: int
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    target: str = ""
    query_length: int = 0


@dataclass(frozen=True)
class SpanReport:
    """The span a library covers, and how tightly the reads agree on it."""

    reads: int
    aligned: int
    median_start: int | None = None
    median_end: int | None = None
    start_spread: int | None = None
    end_spread: int | None = None
    regions: tuple[str, ...] = ()
    consistent: bool = False
    note: str = ""
    placements: list[AlignedRead] = field(default_factory=list)

    def as_dict(self) -> dict[str, object]:
        return {
            "reads": self.reads,
            "aligned": self.aligned,
            "median_start": self.median_start,
            "median_end": self.median_end,
            "start_spread": self.start_spread,
            "end_spread": self.end_spread,
            "regions": list(self.regions),
            "consistent": self.consistent,
            "note": self.note,
        }


def _cigar_coordinates(cigar: str) -> tuple[int, int, int, int] | None:
    """Target and query coordinates from a vsearch UC CIGAR string.

    vsearch does not write the numeric coordinates USEARCH's UC format carries; it writes a
    CIGAR. A leading run of `I` is reference-only sequence ahead of the read, `M` consumes
    both, and `D` is read-only. The frame is measured, not assumed: a 251 bp read sitting at
    0-based offset 481 of a 1,483 bp reference gives `481I251M751I`, so the target span is
    0-based, start-inclusive, end-exclusive. Returns ``(target_start, target_end,
    query_start, query_end)`` over the aligned block, or ``None`` when the CIGAR carries no
    aligned block (an all-insertion record is not a placement).
    """
    target = query = 0
    target_start: int | None = None
    query_start: int | None = None
    target_end = query_end = 0
    number = ""
    for char in cigar:
        if char.isdigit():
            number += char
            continue
        if not number:
            return None
        width = int(number)
        number = ""
        op = char.upper()
        if op in ("M", "=", "X"):
            if target_start is None:
                target_start, query_start = target, query
            target += width
            query += width
            target_end, query_end = target, query
        elif op == "I":
            target += width
        elif op == "D":
            query += width
        else:
            return None
    if target_start is None or query_start is None:
        return None
    return target_start, target_end, query_start, query_end


def parse_uc(text: str) -> list[AlignedRead]:
    """The `H` records of a vsearch UC file: hits with their identity and coordinates.

    vsearch columns for a hit: type, target index, query length, %id, strand, two unused
    fields, the CIGAR string, the query label and the target label. `N` (no hit) and the
    other record types carry no coordinates and are skipped. The target label and the query
    length are kept because anchoring a hit into the E. coli frame needs the reference
    (`ecframe.anchor`) and the coverage filter needs the read length.
    """
    placed: list[AlignedRead] = []
    for line in text.splitlines():
        fields = line.split("\t")
        if len(fields) < 10 or fields[0] != "H":
            continue
        try:
            identity = float(fields[3])
            query_length = int(fields[2])
        except ValueError:
            continue
        coords = _cigar_coordinates(fields[7])
        if coords is None:
            continue
        target_start, target_end, query_start, query_end = coords
        placed.append(
            AlignedRead(
                query=fields[8],
                identity=identity,
                length=query_end - query_start,
                query_start=query_start,
                query_end=query_end,
                target_start=target_start,
                target_end=target_end,
                target=fields[9],
                query_length=query_length,
            )
        )
    return placed


def read_uc(path: str | Path) -> list[AlignedRead]:
    return parse_uc(Path(path).read_text())


def _spread(values: Sequence[int]) -> int | None:
    """A robust width: the 10th to 90th percentile, so a few stray reads cannot hide a mess."""
    if not values:
        return None
    ordered = sorted(values)
    low = ordered[int(len(ordered) * 0.1)]
    high = ordered[min(len(ordered) - 1, int(len(ordered) * 0.9))]
    return high - low


def span_report(
    aligned: Iterable[AlignedRead],
    *,
    reads: int | None = None,
    tolerance: int = FLOOR,
    min_share: float = MIN_SHARE,
) -> SpanReport:
    """Summarize placements: the median span, how tight it is, and the regions it covers.

    The coordinates here are the reference's own, which are not comparable between
    references: gsr-full is not frame-normalised, so `regions` is only meaningful for a
    reference set that shares a frame. For a real region call, anchor the placements with
    `ecframe.anchor` and use `regionid.call_from_span`.
    """
    placed = list(aligned)
    total = reads if reads is not None else len(placed)
    if not placed:
        return SpanReport(reads=total, aligned=0, note="no read aligned to the reference")

    starts = [item.target_start for item in placed]
    ends = [item.target_end for item in placed]
    middle_start = int(median(starts))
    middle_end = int(median(ends))
    agreeing = sum(
        1
        for item in placed
        if abs(item.target_start - middle_start) <= tolerance
        and abs(item.target_end - middle_end) <= tolerance
    )
    share = agreeing / len(placed)
    regions = region_for_positions(middle_start, middle_end)
    consistent = share >= min_share
    return SpanReport(
        reads=total,
        aligned=len(placed),
        median_start=middle_start,
        median_end=middle_end,
        start_spread=_spread(starts),
        end_spread=_spread(ends),
        regions=regions,
        consistent=consistent,
        note=(
            f"{share:.0%} of aligned reads sit within {tolerance} bp of the median span "
            f"({middle_start}-{middle_end})"
        ),
        placements=placed,
    )


def trim_consistency(
    aligned: Iterable[AlignedRead], *, tolerance: int = FLOOR, min_share: float = MIN_SHARE
) -> SpanReport:
    """Whether the reads agree on where they *begin and end within themselves*.

    This is the trimming question, and it does not need the reference: after a clean primer
    removal every read starts at the same offset (in a primer-trimmed library, at 0), so a
    tight spread means the trim did its job and a wide one means some reads kept primer.
    """
    placed = list(aligned)
    if not placed:
        return SpanReport(reads=0, aligned=0, note="no read aligned to the reference")
    starts = [item.query_start for item in placed]
    ends = [item.query_end for item in placed]
    middle_start = int(median(starts))
    middle_end = int(median(ends))
    agreeing = sum(
        1
        for item in placed
        if abs(item.query_start - middle_start) <= tolerance
        and abs(item.query_end - middle_end) <= tolerance
    )
    share = agreeing / len(placed)
    return SpanReport(
        reads=len(placed),
        aligned=len(placed),
        median_start=middle_start,
        median_end=middle_end,
        start_spread=_spread(starts),
        end_spread=_spread(ends),
        consistent=share >= min_share,
        note=(
            f"reads begin at {middle_start} and end at {middle_end} of themselves; "
            f"{share:.0%} agree within {tolerance} bp"
        ),
        placements=placed,
    )


def compare_trims(before: SpanReport, after: SpanReport) -> dict[str, object]:
    """The before/after view of a trim: did the reads become consistent, and how much."""
    return {
        "before": before.as_dict(),
        "after": after.as_dict(),
        "became_consistent": bool(not before.consistent and after.consistent),
        "still_ragged": bool(before.consistent is False and after.consistent is False),
        "query_start_spread": [before.start_spread, after.start_spread],
        "target_start_spread": [before.median_start, after.median_start],
    }
