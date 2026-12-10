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

import statistics
from collections.abc import Mapping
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
# When the runs disagree by more than this share of their median length, no single length is
# both safe for every run and worth having: one run forces the table far below the rest.
SPREAD_THRESHOLD = 0.20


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


def _cap_to_reads(base: int, stats: ReadStats, min_trunc_len: int) -> tuple[int, str]:
    """The truncation a file can actually take, and the reason for the limit.

    DADA2's filter runs per file, and a truncation past the end of a read is a hard error
    there, reported once per file inside a function that names itself rather than the file
    (measured on Lawrencium). So the length is capped by the shortest read in the file when
    that is still sane, then by the 10th percentile, and if the reads vary below the floor
    truncation is dropped entirely: cutting to a junk length would remove real sequence from
    the short reads, which is worse than keeping a low-quality tail.
    """
    if stats.length_min >= min_trunc_len:
        cap, note = int(stats.length_min), "capped by the shortest read in the file"
    elif stats.length_p10 >= min_trunc_len:
        cap, note = int(stats.length_p10), "capped by the 10th-percentile read length"
    else:
        return 0, (
            f"read lengths vary below the {min_trunc_len}-base floor "
            f"(shortest {int(stats.length_min)}, 10th percentile {stats.length_p10:.0f})"
        )
    if base <= 0:
        # Quality is below the floor from the first base: there is no good region to keep, so
        # the read is cut at the floor rather than kept whole. Short reads are already capped
        # by the line above, so this cannot cut past the end of one.
        return min(min_trunc_len, cap), (
            f"floored at {min_trunc_len} bases, quality is below the floor from the start"
        )
    if base > cap:
        return cap, note
    if base < min_trunc_len:
        return min(min_trunc_len, cap), f"floored at {min_trunc_len} bases"
    return base, ""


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
    """Truncate where this run's quality actually ends, and never past the reads themselves.

    The rule: the last position whose smoothed mean quality clears `quality_floor`, less
    `margin` bases, then capped by what the file can take (see `_cap_to_reads`). A run with no
    quality scores in the sample read is left untruncated and says so, rather than receiving a
    length nobody measured.
    """
    profile = stats.quality_profile
    evidence: dict[str, Any] = {
        "quality_floor": quality_floor,
        "margin": margin,
        "reads_examined": stats.reads_examined,
        "length_median": stats.length_median,
        "length_min": stats.length_min,
        "length_p10": stats.length_p10,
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
    crossing = next((index for index, value in enumerate(smooth) if value < quality_floor), None)
    if crossing is None:
        base = int(min(len(profile), max(stats.length_median, 1)))
        basis = (
            f"quality stays at or above Q{quality_floor:g} for the {len(profile)} positions read"
        )
        evidence["crossing"] = None
        evidence["quality_at_crossing"] = None
    else:
        base = crossing - margin
        basis = f"mean quality drops below Q{quality_floor:g} at position {crossing}"
        evidence["crossing"] = crossing
        evidence["quality_at_crossing"] = round(profile[crossing], 2)

    trunc_len, note = _cap_to_reads(base, stats, min_trunc_len)
    evidence["capped_by"] = note or None
    if trunc_len == 0:
        return FilterChoice(
            trunc_len=0,
            max_ee=max_ee,
            trunc_q=trunc_q,
            min_len=min_len,
            reason=f"{basis}, and {note}, so the reads are not truncated",
            evidence=evidence,
        )
    reason = f"{basis}, so the reads are truncated to {trunc_len} bases"
    if note:
        reason = f"{reason} ({note})"
    return FilterChoice(trunc_len, max_ee, trunc_q, min_len, reason, evidence)


def uniform_truncation(choices: Mapping[str, FilterChoice]) -> dict[str, FilterChoice]:
    """Give every run in one feature table the same truncation length.

    DADA2 compares exact sequences across samples, so an ASV cut at 163 bases can never
    match the same amplicon cut at 100. A per-run length therefore does not shorten a read:
    it splits one study into as many ASV sets as there are lengths. Measured on PRJNA1288356:
    six runs, six lengths (100, 116, 142, 163, 199, 280), and 38,234 ASVs whose lengths are
    exactly those six values and nothing else. The table looked large and held nothing shared.

    The rule: the shortest truncation the runs asked for, applied to all of them. A run that
    wanted no truncation (0) takes the shared length, because cutting it is harmless and
    leaving it long is what breaks the comparison. When every run wanted 0, the table keeps
    0. The per-run value and the run that set the minimum stay in the evidence.
    """
    if not choices:
        return {}
    positive = {name: choice.trunc_len for name, choice in choices.items() if choice.trunc_len > 0}
    if not positive:
        return dict(choices)
    source, shared = min(positive.items(), key=lambda item: (item[1], item[0]))
    out: dict[str, FilterChoice] = {}
    for name, choice in choices.items():
        evidence = dict(choice.evidence)
        evidence.update(
            {
                "per_run_trunc_len": choice.trunc_len,
                "shared_trunc_len": shared,
                "shared_set_by": source,
            }
        )
        reason = (
            f"truncated to {shared} bases, the shortest length the runs asked for "
            f"(this run: {choice.trunc_len}, minimum set by {source})"
            if choice.trunc_len != shared
            else f"truncated to {shared} bases, the shortest length the runs asked for"
        )
        out[name] = FilterChoice(
            trunc_len=shared,
            max_ee=choice.max_ee,
            trunc_q=choice.trunc_q,
            min_len=choice.min_len,
            reason=f"{choice.reason}; {reason}",
            evidence=evidence,
        )
    return out


def table_truncation(
    choices: Mapping[str, FilterChoice],
    *,
    spread_threshold: float = SPREAD_THRESHOLD,
) -> tuple[dict[str, FilterChoice], dict[str, Any]]:
    """Choose one truncation length for a table, and record why the alternatives lost.

    Three cases:

    - every run wanted no truncation: the table keeps no truncation;
    - the runs agree within `spread_threshold` of their median length: the shared minimum,
      which is the strictest comparable length and costs little;
    - the runs disagree by more: no truncation, because a shared minimum would cut the
      table far below what most of the runs can support, and dada2 filters each read's own
      tail with `truncQ` and `maxEE` instead.

    The decision, the per-run lengths and the rejected alternatives return with the choices,
    so the release can state which method produced the table and what it would have cost.
    """
    if not choices:
        return {}, {"method": "no_runs", "chosen_trunc_len": 0, "alternatives": {}}
    per_run = {name: choice.trunc_len for name, choice in choices.items()}
    nonzero = [value for value in per_run.values() if value > 0]
    if not nonzero:
        return dict(choices), {
            "method": "no_truncation",
            "chosen_trunc_len": 0,
            "per_run_trunc_len": per_run,
            "reason": "no run asked for truncation: quality held to the end of every read",
            "alternatives": {"shared_minimum": 0},
        }
    median = statistics.median(nonzero)
    shortest = min(nonzero)
    spread_share = (max(nonzero) - shortest) / median if median else 0.0
    decision: dict[str, Any] = {
        "per_run_trunc_len": per_run,
        "median_trunc_len": median,
        "spread_share": round(spread_share, 3),
        "spread_threshold": spread_threshold,
    }
    if spread_share <= spread_threshold:
        shared = uniform_truncation(choices)
        decision.update(
            {
                "method": "shared_minimum",
                "chosen_trunc_len": shortest,
                "reason": (
                    f"the runs agree within {spread_threshold:.0%} of their median length, so the "
                    f"shortest length ({shortest}) keeps the table comparable at little cost"
                ),
                "alternatives": {
                    "no_truncation": 0,
                    "shared_median": int(median),
                },
            }
        )
        return shared, decision
    out: dict[str, FilterChoice] = {}
    for name, choice in choices.items():
        evidence = dict(choice.evidence)
        evidence.update(
            {
                "per_run_trunc_len": choice.trunc_len,
                "shared_trunc_len": 0,
                "table_method": "no_truncation_variable_quality",
            }
        )
        out[name] = FilterChoice(
            trunc_len=0,
            max_ee=choice.max_ee,
            trunc_q=choice.trunc_q,
            min_len=choice.min_len,
            reason=(
                f"{choice.reason}; not truncated for the table: the runs disagree on length "
                f"({shortest}-{max(nonzero)} bases, spread {spread_share:.0%} of the median), so "
                "truncQ and maxEE filter each read's own tail instead"
            ),
            evidence=evidence,
        )
    decision.update(
        {
            "method": "no_truncation_variable_quality",
            "chosen_trunc_len": 0,
            "reason": (
                f"the per-run lengths span {shortest}-{max(nonzero)} bases, a spread of "
                f"{spread_share:.0%} of the median {median:g}; a shared minimum would cut the "
                f"table to {shortest} bases for every sample, so the table is untruncated and "
                "each read is filtered on its own tail"
            ),
            "alternatives": {
                "shared_minimum": shortest,
                "shared_median": int(median),
                "rejected": (
                    f"shared_minimum would cost "
                    f"{(1 - shortest / median):.0%} of the median read length"
                ),
            },
        }
    )
    return out, decision
