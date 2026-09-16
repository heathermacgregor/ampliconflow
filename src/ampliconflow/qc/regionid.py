"""Region identification from the region-specific databases, and the rule for trusting it.

`subfragment.py` reads anchored primers and maps their E. coli positions to a region label.
That is exact when the primers survive and silent when they do not: 23 of 24 runs in one real
study came back `region unknown` even though the study is a single method. This module adds
the second signal and, more importantly, the rule for using it without guessing.

The signal is a `vsearch --usearch_global` of the reads against each region database (GSR-DB
V1-V3, V3-V4, V3-V5, V4). A read covering V4 hits the V4 database. A full-length read hits
every one of them, so "full length" is a result here, not a failure.

The rules exist because a wrong region label is worse than an absent one:

- a candidate needs a minimum share of reads to hit its database at the identity floor;
- the best candidate must beat the runner-up by a stated margin, because two databases hit at
  similar rates mean the reads are consistent with both;
- every database above the floor is a full-length library, reported as such (`V1-V9`), not as
  whichever region scored highest;
- anything else is `unknown` with the measured rates attached, so the reason is visible and a
  human can overrule with evidence.

Primer evidence wins when it is present, and a disagreement between the two signals is
reported rather than silently resolved.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path

from .ecframe import anchor
from .span import AlignedRead
from .subfragment import V_REGIONS, region_for_positions

# The region databases, by the label a call returns. Order is the conventional order.
REGION_DATABASES: dict[str, str] = {
    "V1-V3": "gsr-v1-v3",
    "V3-V4": "gsr-v3-v4",
    "V3-V5": "gsr-v3-v5",
    "V4": "gsr-v4",
}

FULL_LENGTH = "V1-V9"

DATABASE = "database"
PRIMERS = "primers"
NONE = "none"

DEFAULT_MIN_HIT = 0.5  # a majority of reads must land in the database to be a candidate
DEFAULT_MARGIN = 0.2  # and the winner must be this far ahead of the runner-up

SPAN = "span"

# The span rule, all three numbers measured rather than chosen a priori. A hit must cover
# most of its read, because a short local match at 100% identity clears any identity floor
# and says nothing about the amplicon. The tolerance is about one primer, so a read that
# still carries its primer and a read with the primer trimmed both pass. And a majority of
# placements must agree, or the span is reported as ragged instead of labelled.
DEFAULT_MIN_COVERAGE = 0.8
DEFAULT_SPAN_TOLERANCE = 25
# How much of a span must fall inside a region before a partial (containment-free) call is made.
DEFAULT_PARTIAL_SHARE = 0.5
# A region call stands on placements, and a handful of them is not one. Measured on the
# Lawrencium run: thin calls produced a study split across V3, V1-V3 and V4 where the
# primers say one target. Below the floor the answer is `unknown`, with the count stated.
DEFAULT_MIN_PLACEMENTS = 50


@dataclass(frozen=True)
class RegionEvidence:
    """One database's result: the share of reads that aligned at or above the floor."""

    region: str
    rate: float
    reads: int
    database: str = ""

    def as_dict(self) -> dict[str, object]:
        return {
            "region": self.region,
            "rate": round(self.rate, 4),
            "reads": self.reads,
            "database": self.database,
        }


@dataclass(frozen=True)
class RegionCall:
    """The region, which signal decided it, and the evidence behind it."""

    region: str | None
    source: str = NONE
    confidence: float = 0.0
    note: str = ""
    evidence: tuple[RegionEvidence, ...] = field(default_factory=tuple)
    conflict: str | None = None

    @property
    def known(self) -> bool:
        return self.region is not None

    def as_dict(self) -> dict[str, object]:
        return {
            "region": self.region,
            "source": self.source,
            "confidence": round(self.confidence, 3),
            "note": self.note,
            "conflict": self.conflict,
            "evidence": [item.as_dict() for item in self.evidence],
        }


def call_from_databases(
    rates: Mapping[str, float],
    *,
    min_hit: float = DEFAULT_MIN_HIT,
    margin: float = DEFAULT_MARGIN,
) -> RegionCall:
    """Turn per-database hit rates into a region call, or into an honest `unknown`."""
    evidence = tuple(
        RegionEvidence(region=region, rate=rate, reads=0)
        for region, rate in sorted(rates.items(), key=lambda kv: (-kv[1], kv[0]))
    )
    if not rates:
        return RegionCall(None, note="no region database was measured", evidence=evidence)

    ordered = sorted(rates.items(), key=lambda kv: (-kv[1], kv[0]))
    best_region, best_rate = ordered[0]
    runner_region, runner_rate = ordered[1] if len(ordered) > 1 else (None, 0.0)

    if best_rate < min_hit:
        return RegionCall(
            None,
            note=f"no database reached {min_hit:.0%} of reads (best {best_region} {best_rate:.1%})",
            evidence=evidence,
        )

    # Every database hit at the floor: the library spans them, which is a full-length amplicon.
    if len(ordered) > 1 and all(rate >= min_hit for _, rate in ordered):
        return RegionCall(
            FULL_LENGTH,
            source=DATABASE,
            confidence=round(min(best_rate, 1.0), 3),
            note="every region database is hit; consistent with a full-length amplicon",
            evidence=evidence,
        )

    if runner_region is not None and (best_rate - runner_rate) < margin:
        return RegionCall(
            None,
            note=(
                f"{best_region} {best_rate:.1%} is within {margin:.0%} of "
                f"{runner_region} {runner_rate:.1%}"
            ),
            evidence=evidence,
        )
    return RegionCall(
        best_region,
        source=DATABASE,
        confidence=round(best_rate, 3),
        note=f"{best_rate:.1%} of reads hit the {best_region} database",
        evidence=evidence,
    )


def resolve_region(primer_region: str | None, database_call: RegionCall) -> RegionCall:
    """Primer evidence wins; the database fills the gap and any disagreement is recorded."""
    if not primer_region:
        return database_call
    conflict = None
    if database_call.region and database_call.region != primer_region:
        conflict = f"primers say {primer_region}, database says {database_call.region}"
    note = "region from anchored primers"
    if conflict:
        note = f"{note} ({conflict}; primers kept)"
    return replace(
        database_call,
        region=primer_region,
        source=PRIMERS,
        confidence=1.0,
        note=note,
        conflict=conflict,
    )


def _edge(values: list[int], share: float) -> int:
    """A robust outer edge of a coordinate list, so a few strays cannot set the span."""
    ordered = sorted(values)
    return ordered[min(len(ordered) - 1, int(len(ordered) * share))]


def call_from_span(
    placed: Iterable[AlignedRead],
    offsets: Mapping[str, Mapping[str, int | None]],
    *,
    tolerance: int = DEFAULT_SPAN_TOLERANCE,
    min_coverage: float = DEFAULT_MIN_COVERAGE,
    min_placements: int = DEFAULT_MIN_PLACEMENTS,
) -> RegionCall:
    """The region from where the reads sit on the gene, once each hit's frame is anchored.

    Two filters run before the call, both learned from measured data:

    - a hit must cover most of its read. On PRJEB107172, 489 hits of about 25 bp at 100%
      identity, all at the 3' end of one reference, were the whole of a 10% "second mode"
      that wrecked every percentile taken over the raw coordinates;
    - a hit must anchor, meaning its reference carries a primer motif near the placement.
      The reference frames differ (gsr-full is not frame-normalised), so an unanchored
      coordinate is not comparable with the region table.

    The amplicon span is the robust outer edge of the anchored placements (5th to 95th
    percentile), and the region is the one that span covers, with a primer-length tolerance
    so a carried primer and a trimmed one both pass. Both mates are wanted, because each
    anchors at its own primer: on PRJEB107172 mate 1 sets the left edge (E. coli 341) and
    mate 2 the right edge (805). Returns `unknown` with the measured numbers when nothing
    anchors or when the span covers no region.
    """
    usable: list[tuple[int, int]] = []
    short = unanchored = 0
    for item in placed:
        if item.query_length and item.length < item.query_length * min_coverage:
            short += 1
            continue
        reference = offsets.get(item.target)
        anchored = anchor(item.target_start, item.target_end, reference) if reference else None
        if anchored is None:
            unanchored += 1
            continue
        usable.append(anchored)

    if not usable:
        return RegionCall(
            None,
            source=SPAN,
            note=(
                f"no placement could be anchored ({short} cover less than "
                f"{min_coverage:.0%} of their read, {unanchored} have no primer motif near)"
            ),
        )
    if len(usable) < min_placements:
        return RegionCall(
            None,
            source=SPAN,
            note=(
                f"only {len(usable)} placement(s) anchored (floor {min_placements}); "
                "not enough to name a region"
            ),
        )

    low = _edge([start for start, _ in usable], 0.05)
    high = _edge([end for _, end in usable], 0.95)
    inside = sum(1 for start, end in usable if low - tolerance <= start and end <= high + tolerance)
    share = inside / len(usable)
    regions = region_for_positions(low, high, tolerance=tolerance)
    partial: tuple[str, float] | None = None
    if set(V_REGIONS) <= set(regions):
        label: str | None = FULL_LENGTH
    elif regions:
        label = regions[0] if len(regions) == 1 else f"{regions[0]}-{regions[-1]}"
    else:
        # A read shorter than the conserved stretch it sits in cannot contain that stretch.
        # Measured on PRJEB102573: 45 of 87 runs came back unknown because their anchored spans
        # (about 94 bases) were not contained in V4 although they overlap it. Take the region the
        # span mostly falls in, and say that is what happened.
        partial = _best_overlap(low, high)
        label = partial[0] if partial else None
    evidence = (RegionEvidence(region=label or SPAN, rate=round(share, 3), reads=len(usable)),)

    if not regions and partial is None:
        return RegionCall(
            None,
            source=SPAN,
            note=f"anchored span {low}-{high} covers no V region",
            evidence=evidence,
        )
    if not regions and partial is not None:
        label, overlap = partial
        return RegionCall(
            label,
            source=SPAN,
            confidence=round(share * overlap, 3),
            note=(
                f"anchored span {low}-{high} lies {overlap:.0%} inside {label}; the span is "
                f"shorter than the region, so the call is partial"
            ),
            evidence=evidence,
        )
    return RegionCall(
        label,
        source=SPAN,
        confidence=round(share, 3),
        note=(
            f"anchored span {low}-{high} covers {label}; {share:.0%} of {len(usable)} "
            f"placements lie inside it"
        ),
        evidence=evidence,
    )


def _best_overlap(
    low: int, high: int, *, min_share: float = DEFAULT_PARTIAL_SHARE
) -> tuple[str, float] | None:
    """The region a span mostly falls in, when it contains none of them whole.

    Only a single region is considered, and only when the span really is inside it: a span
    that straddles two regions without containing either stays unknown, because naming one of
    them would be a guess.
    """
    span = max(high - low, 1)
    best: tuple[str, float] | None = None
    for name, (start, end) in V_REGIONS.items():
        overlap = max(0, min(high, end) - max(low, start))
        share_of_span = overlap / span
        if share_of_span >= min_share and (best is None or share_of_span > best[1]):
            best = (name, share_of_span)
    return best


def measure_regions(
    reads: str | Path,
    *,
    databases: Mapping[str, str | Path],
    min_identity: float = 0.8,
    threads: int = 1,
    runner: object | None = None,
    min_hit: float = DEFAULT_MIN_HIT,
    margin: float = DEFAULT_MARGIN,
) -> RegionCall:
    """Align the reads against every region database, then decide.

    Every database is measured, including the ones that will lose: the runner-up's rate is
    what makes a call trustworthy or not, so it is never skipped for speed.
    """
    from .identity import alignment_report

    rates: dict[str, float] = {}
    evidence: list[RegionEvidence] = []
    for region, database in databases.items():
        report = alignment_report(
            reads, udb=database, min_identity=min_identity, threads=threads, runner=runner
        )
        rates[region] = report.rate
        evidence.append(
            RegionEvidence(
                region=region, rate=report.rate, reads=report.reads_examined, database=str(database)
            )
        )
    return replace(
        call_from_databases(rates, min_hit=min_hit, margin=margin),
        evidence=tuple(sorted(evidence, key=lambda item: (-item.rate, item.region))),
    )
