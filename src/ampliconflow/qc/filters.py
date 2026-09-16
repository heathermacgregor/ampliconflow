"""The filter parameters a denoiser needs, chosen from the reads rather than fixed.

DADA2's `filterAndTrim` decides what the error model ever sees. Leave it at the defaults
(no truncation, `maxEE = Inf`) and the low-quality tail of every read enters `learnErrors`,
which overestimates the error rate, which costs real ASVs and admits spurious ones. The
legacy tree ran QIIME 2's DADA2 with constants: `truncQ 2`, `maxEE 2` (forward) and `5`
(reverse), `truncLen 240` (workflow_16s api/sequence/qiime/api.py @ de25d93).

Adopted: `truncQ 2` and the expected-error idea, with `maxEE 2` for this single-end pipeline
(the pipeline denoises one file per sample, so there is no reverse read to give `5` to).

Replaced: the fixed `truncLen`. 240 bases is a property of one amplicon on one instrument.
A tail truncated while it is still bad quality, or a good tail cut short, is exactly what the
error model then learns, so the length is read off each run's own per-base quality profile:
truncate at the last position whose mean quality still clears a floor, with a small margin.
A run with no quality scores is not guessed at; it is left untruncated and says so.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from .reads import ReadStats

# The legacy constants, kept where they are principled.
DEFAULT_TRUNC_Q = 2  # legacy DEFAULT_TRUNC_Q
DEFAULT_MAX_EE = 2.0  # legacy DEFAULT_MAX_EE_F
DEFAULT_MIN_LEN = 20
# This module's own policy.
DEFAULT_QUALITY_FLOOR = 25.0  # a position below this is not worth keeping
DEFAULT_MARGIN = 5  # bases trimmed past the crossing, to sit clear of the tail
DEFAULT_MIN_TRUNC_LEN = 100  # never truncate a read below this
SMOOTH_WINDOW = 3


@dataclass(frozen=True)
class FilterChoice:
    """One run's filter parameters, with the reason and the numbers behind them."""

    trunc_len: int  # 0 means no truncation (DADA2's own convention)
    max_ee: float
    trunc_q: int
    min_len: int
    reason: str
    evidence: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {
            "trunc_len": self.trunc_len,
            "max_ee": self.max_ee,
            "trunc_q": self.trunc_q,
            "min_len": self.min_len,
            "reason": self.reason,
            "evidence": self.evidence,
        }


def _smoothed(profile: tuple[float, ...], window: int = SMOOTH_WINDOW) -> list[float]:
    """A moving average of the profile, so one noisy position cannot set the length."""
    if window <= 1 or len(profile) <= window:
        return list(profile)
    half = window // 2
    out: list[float] = []
    for index in range(len(profile)):
        low = max(0, index - half)
        high = min(len(profile), index + half + 1)
        window_values = profile[low:high]
        out.append(sum(window_values) / len(window_values))
    return out


def choose_filter(
    stats: ReadStats,
    *,
    quality_floor: float = DEFAULT_QUALITY_FLOOR,
    margin: int = DEFAULT_MARGIN,
    min_trunc_len: int = DEFAULT_MIN_TRUNC_LEN,
    max_ee: float = DEFAULT_MAX_EE,
    trunc_q: int = DEFAULT_TRUNC_Q,
    min_len: int = DEFAULT_MIN_LEN,
) -> FilterChoice:
    """Truncate where this run's quality actually ends, and keep the expected-error cutoff.

    The rule: the last position whose smoothed mean quality clears `quality_floor`, less
    `margin` bases, and never past the median read. A run with no quality scores in the
    sample read is left untruncated and says so, rather than receiving a length nobody
    measured.
    """
    profile = stats.quality_profile
    evidence: dict[str, Any] = {
        "quality_floor": quality_floor,
        "margin": margin,
        "reads_examined": stats.reads_examined,
        "length_median": stats.length_median,
        "position_count": len(profile),
    }
    if not profile:
        return FilterChoice(
            trunc_len=0,
            max_ee=max_ee,
            trunc_q=trunc_q,
            min_len=min_len,
            reason="no quality scores read, so no truncation",
            evidence=evidence,
        )
    smooth = _smoothed(profile)
    crossing = next(
        (index for index, value in enumerate(smooth) if value < quality_floor), None
    )
    if crossing is None:
        # The profile never drops below the floor inside the window that was read: keep the
        # reads whole, up to the median length, so a longer read is never invented.
        chosen = int(min(len(profile), max(stats.length_median, 1)))
        evidence["crossing"] = None
        evidence["quality_at_crossing"] = None
        reason = (
            f"quality stays at or above Q{quality_floor:g} for the {len(profile)} positions "
            f"read, so the reads are kept whole"
        )
        trunc_len = chosen if chosen >= min_trunc_len else 0
        if trunc_len == 0:
            reason = (
                f"quality stays above Q{quality_floor:g} but the reads are shorter than "
                f"{min_trunc_len}, so no truncation"
            )
        return FilterChoice(trunc_len, max_ee, trunc_q, min_len, reason, evidence)

    trunc_len = crossing - margin
    evidence["crossing"] = crossing
    evidence["quality_at_crossing"] = round(profile[crossing], 2)
    if trunc_len < min_trunc_len:
        trunc_len = min_trunc_len
        reason = (
            f"mean quality drops below Q{quality_floor:g} at position {crossing}, so the "
            f"reads are truncated to the floor of {min_trunc_len} bases"
        )
    else:
        reason = (
            f"mean quality drops below Q{quality_floor:g} at position {crossing}, so the "
            f"reads are truncated to {trunc_len} bases"
        )
    return FilterChoice(trunc_len, max_ee, trunc_q, min_len, reason, evidence)
