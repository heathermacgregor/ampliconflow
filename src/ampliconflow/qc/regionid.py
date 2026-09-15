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

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path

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
