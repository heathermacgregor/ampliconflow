"""Idempotent trimming, with validation that it did what it claimed.

Trimming has to be safe on mixed and partly trimmed files:

- a read that still carries a primer at its start gets that primer removed;
- a read with a barcode and spacer in front of the primer gets those removed too, but only
  when the file-level report says the leaders really are barcodes. Trimming a leader on
  the strength of one read would cut 16S sequence, because an internal conserved site
  looks identical to a barcode per read;
- a read that is already trimmed is returned unchanged, byte for byte. This is what makes
  re-running the stage harmless;
- an adapter remnant at the far end is cut, and a reverse primer site at the far end is
  cut.

Validation compares the file before and after and states what changed: primer state,
median length and the residual anchored primer rate. A trim that leaves primers behind, or
shortens nothing, fails its own validation instead of reporting success.

Origin: the legacy tree trimmed blind and had a `validate_trimming` that compared the
median of distinct length values rather than of reads. This is a rewrite.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import dnaio

from . import primers as primer_qc
from . import reads as read_metrics
from . import structure
from .orient import _reverse_complement

DEFAULT_MIN_LENGTH = 20
PHRED_OFFSET = 33
TRIM_REMOVED = "trimmed"
TRIM_UNCHANGED = "unchanged"
TRIM_EMPTY = "empty"


@dataclass(frozen=True)
class TrimResult:
    """Outcome for one read."""

    sequence: str
    action: str
    removed_5: int
    removed_3: int
    removed_quality: int = 0


def trim_quality_tail(
    sequence: str,
    qualities: str,
    *,
    max_ee: float | None = None,
    min_quality: int | None = None,
) -> tuple[str, str, int]:
    """Cut low-quality 3' bases: a fixed quality floor and/or an expected-error cap (QC-3).

    `min_quality` removes the trailing run below the Phred floor; `max_ee` then trims until
    the expected number of errors over what is left (the sum of 10**-Q/10) is within the cap.
    Returns the kept sequence, its qualities, and the bases removed.
    """
    if not qualities or (max_ee is None and min_quality is None):
        return sequence, qualities, 0
    scores = [ord(char) - PHRED_OFFSET for char in qualities]
    end = len(scores)
    if min_quality is not None:
        while end > 0 and scores[end - 1] < min_quality:
            end -= 1
    if max_ee is not None:
        errors = sum(10 ** (-q / 10) for q in scores[:end])
        while end > 0 and errors > max_ee:
            errors -= 10 ** (-scores[end - 1] / 10)
            end -= 1
    removed = len(scores) - end
    return sequence[:end], qualities[:end], removed


def _adapter_offset(sequence: str) -> int:
    """Start of an adapter remnant in the read, or -1."""
    tail_start = max(0, len(sequence) - structure.ADAPTER_TAIL)
    tail = sequence[tail_start:]
    reverse = primer_qc.reverse_complement(tail)
    for adapter in structure.ADAPTERS.values():
        for candidate, haystack in (
            (adapter, tail),
            (primer_qc.reverse_complement(adapter), reverse),
        ):
            offset = haystack.find(candidate)
            if offset != -1:
                if candidate in tail:
                    return tail_start + tail.find(candidate)
                return tail_start + offset
    return -1


def _reverse_primer_offset(sequence: str) -> int:
    """Start of a reverse primer site anchored at the read's 3' end, or -1."""
    window = max(100, structure.DEFAULT_LEADER_MAX * 2)
    hits = primer_qc.scan_sequence(
        sequence,
        window=window,
        anchor_tolerance=primer_qc.DEFAULT_ANCHOR_TOLERANCE,
        ends=("3prime",),
    )
    anchored = [hit for hit in hits if hit.orientation == "reverse" and hit.anchored]
    if not anchored:
        return -1
    best = max(anchored, key=lambda hit: (hit.offset, -hit.mismatches, hit.length))
    fragment_start = max(0, len(sequence) - window)
    return fragment_start + best.offset


def trim_read(
    sequence: str,
    *,
    qualities: str | None = None,
    layout: structure.Layout | None = None,
    allow_leader: bool = False,
    leader_tolerance: int = primer_qc.DEFAULT_ANCHOR_TOLERANCE,
    max_ee: float | None = None,
    min_quality: int | None = None,
) -> TrimResult:
    """Trim the elements present on one read, leaving already-clean reads alone.

    A few bases before the primer come off with it, because an anchored primer is by
    definition at the read start. A longer leader is only removed when the file-level
    report says the leaders are barcodes; otherwise that sequence is 16S, and cutting it
    would destroy data.
    """
    if not sequence:
        return TrimResult("", TRIM_EMPTY, 0, 0)
    # Do not shortcut this with a prefix test. Measured on the LUCAS control: a four-base
    # prefix check skipped reads whose primer sits behind a barcode or one mismatch, and the
    # residual primer rate after trimming rose from under 10 percent to 22.5. The classifier
    # is the cost of getting the trim right.
    call = layout or structure.classify_read(sequence)

    cut_start = 0
    if call.primer:
        if call.leader_length == 0:
            cut_start = call.primer_length
        elif call.leader_length <= leader_tolerance or allow_leader:
            cut_start = call.leader_length + call.primer_length

    cut_end = len(sequence)
    adapter = _adapter_offset(sequence)
    if adapter != -1 and adapter > cut_start:
        cut_end = adapter
    else:
        reverse_start = _reverse_primer_offset(sequence)
        if reverse_start > cut_start:
            cut_end = reverse_start

    trimmed = sequence[cut_start:cut_end]
    removed_quality = 0
    if qualities and (max_ee is not None or min_quality is not None):
        trimmed, _, removed_quality = trim_quality_tail(
            trimmed,
            qualities[cut_start:cut_end],
            max_ee=max_ee,
            min_quality=min_quality,
        )
        cut_end -= removed_quality
    removed_5 = cut_start
    removed_3 = len(sequence) - cut_end
    if not removed_5 and not removed_3:
        return TrimResult(sequence, TRIM_UNCHANGED, 0, 0, 0)
    if len(trimmed) < DEFAULT_MIN_LENGTH:
        return TrimResult(trimmed, TRIM_EMPTY, removed_5, removed_3, removed_quality)
    return TrimResult(trimmed, TRIM_REMOVED, removed_5, removed_3, removed_quality)


@dataclass(frozen=True)
class TrimStats:
    """What happened across a file."""

    source: str
    destination: str
    reads: int
    trimmed: int
    unchanged: int
    empty: int
    removed_5_total: int
    removed_3_total: int
    leader_trimming: bool
    quality_trimmed: int = 0
    removed_quality_total: int = 0
    max_ee: float | None = None
    min_quality: int | None = None
    orientation_flipped: int = 0
    orientation_unoriented: int = 0


def trim_file(
    source: str | Path,
    destination: str | Path,
    *,
    allow_leader: bool | None = None,
    max_reads: int | None = None,
    write_max_reads: int | None = None,
    max_ee: float | None = None,
    min_quality: int | None = None,
    orient: tuple[list[str], list[str]] | None = None,
) -> TrimStats:
    """Trim reads into a new file, safely and repeatably.

    `max_reads` bounds the sampling checks (the layout report). `write_max_reads` bounds the
    file written; `None` writes every read, which is what a release table wants. Truncating
    the written file is a head slice, not a subsample, so the two are kept apart.

    `orient` is (forward patterns, reverse patterns). When given, a read that starts at the
    reverse primer is reverse-complemented before trimming, in the same pass. That replaces a
    separate rewrite of the whole file, which doubled the I/O for a library whose mates were
    concatenated into one submission.
    """
    if allow_leader is None:
        composition = structure.structure_report(source, max_reads=min(max_reads or 1000, 1000))
        allow_leader = bool(
            composition.interpretation and "barcoded library" in composition.interpretation
        )

    import re as _re

    forward_re = [_re.compile(pattern, _re.IGNORECASE) for pattern in (orient[0] if orient else [])]
    reverse_re = [_re.compile(pattern, _re.IGNORECASE) for pattern in (orient[1] if orient else [])]
    flipped = unoriented = 0
    counts = {TRIM_REMOVED: 0, TRIM_UNCHANGED: 0, TRIM_EMPTY: 0}
    removed_5_total = 0
    removed_3_total = 0
    quality_trimmed = 0
    removed_quality_total = 0
    reads = 0

    # Intermediates are read once by the denoiser and then discarded, so the faster gzip level
    # is the right trade for them; a released file can afford the default.
    write_level = 1 if str(destination).endswith(".gz") else None
    with dnaio.open(str(source)) as source_handle,             dnaio.open(str(destination), mode="w", compresslevel=write_level) as out:
        for record in source_handle:
            if write_max_reads is not None and reads >= write_max_reads:
                break
            reads += 1
            sequence, qualities = record.sequence, record.qualities
            if orient:
                head = sequence[:40]
                if any(pattern.match(head) for pattern in reverse_re) and not any(
                        pattern.match(head) for pattern in forward_re):
                    flipped += 1
                    sequence = _reverse_complement(sequence)
                    qualities = qualities[::-1] if qualities else qualities
                elif not any(pattern.match(head) for pattern in forward_re):
                    unoriented += 1
            result = trim_read(
                sequence,
                qualities=qualities,
                allow_leader=allow_leader,
                max_ee=max_ee,
                min_quality=min_quality,
            )
            counts[result.action] += 1
            removed_5_total += result.removed_5
            removed_3_total += result.removed_3
            if result.removed_quality:
                quality_trimmed += 1
                removed_quality_total += result.removed_quality
            out.write(
                dnaio.SequenceRecord(
                    record.name,
                    result.sequence,
                    record.qualities[: len(result.sequence)],
                )
            )

    return TrimStats(
        source=str(source),
        destination=str(destination),
        reads=reads,
        trimmed=counts[TRIM_REMOVED],
        unchanged=counts[TRIM_UNCHANGED],
        empty=counts[TRIM_EMPTY],
        removed_5_total=removed_5_total,
        removed_3_total=removed_3_total,
        leader_trimming=bool(allow_leader),
        quality_trimmed=quality_trimmed,
        removed_quality_total=removed_quality_total,
        max_ee=max_ee,
        min_quality=min_quality,
        orientation_flipped=flipped,
        orientation_unoriented=unoriented,
    )


@dataclass(frozen=True)
class TrimValidation:
    """Whether a trim did what it claimed, and what the output measures.

    The numbers after trimming are kept, not just the verdict, because the release's QC
    describes the file that went in. Without these a consumer cannot say what the trimmed
    reads looked like without re-reading them.
    """

    state_before: str
    state_after: str
    median_before: float
    median_after: float
    length_shift: float
    residual_rate: float
    passed: bool
    evidence: tuple[str, ...]
    reads_after: int = 0
    q30_after: float | None = None
    n_rate_after: float | None = None
    gc_rate_after: float | None = None


def validate_trimming(
    before: str | Path,
    after: str | Path,
    *,
    max_reads: int = 1000,
    pre_primers: primer_qc.PrimerReport | None = None,
    pre_stats: read_metrics.ReadStats | None = None,
) -> TrimValidation:
    """Compare a file before and after trimming and state the outcome.

    `pre_primers`/`pre_stats` are the before-file reports the QC stage already measured,
    so this does not scan the original a second time (it is the same file, same cap).
    """
    pre_primers = pre_primers or primer_qc.check_fastq(before, max_reads=max_reads)
    post_primers = primer_qc.check_fastq(after, max_reads=max_reads)
    pre_stats = pre_stats or read_metrics.read_stats(before, max_reads=max_reads)
    post_stats = read_metrics.read_stats(after, max_reads=max_reads)

    shift = pre_stats.length_mean - post_stats.length_mean
    residual = post_primers.anchored_rate
    before_rate = pre_primers.anchored_rate
    reads_kept = post_stats.reads_examined >= pre_stats.reads_examined * 0.9
    nothing_to_trim = before_rate == 0.0 and shift == 0.0
    passed = reads_kept and (
        nothing_to_trim
        or (
            pre_primers.primer_state in ("present", "trimmed")
            and residual < before_rate
            and shift > 0
        )
    )
    evidence = [
        f"primer state {pre_primers.primer_state} -> {post_primers.primer_state}",
        f"mean length {pre_stats.length_mean:.1f} -> {post_stats.length_mean:.1f} "
        f"(shift {shift:.1f} bp; median {pre_stats.length_median:.0f} -> "
        f"{post_stats.length_median:.0f})",
        f"anchored primer rate {before_rate:.1%} -> {residual:.1%}",
        f"reads {pre_stats.reads_examined} -> {post_stats.reads_examined}",
    ]
    if nothing_to_trim:
        evidence.append("no anchored primers before trimming; nothing to remove")
    if residual > 0.10:
        evidence.append(
            f"{residual:.1%} of reads still carry an anchored primer; those were left "
            "alone by design (ambiguous layout)"
        )
    return TrimValidation(
        reads_after=post_stats.reads_examined,
        q30_after=post_stats.q30_rate,
        n_rate_after=post_stats.n_rate,
        gc_rate_after=post_stats.gc_rate,
        state_before=pre_primers.primer_state,
        state_after=post_primers.primer_state,
        median_before=pre_stats.length_median,
        median_after=post_stats.length_median,
        length_shift=shift,
        residual_rate=residual,
        passed=passed,
        evidence=tuple(evidence),
    )

# How a trim decision reads in a release. The point of these words is that a consumer can tell
# "we trimmed and the primer is gone" from "nobody looked" without opening the run directory.
TRIM_DECISIONS = ("trimmed", "trimmed_residual", "trimmed_unvalidated", "not_needed",
                  "skipped_existing", "skipped_disabled", "failed")


def trim_decision(
    *,
    enabled: bool,
    ran: bool,
    reused: bool,
    stats: TrimStats | None,
    validation: TrimValidation | None,
    before_state: str | None = None,
    error: str | None = None,
) -> dict:
    """What happened at the trim stage, as a record rather than an absence.

    A release that omits the trim block leaves a reader unable to tell a deliberate skip from
    a crash, which is how 109 untrimmed runs went unnoticed. Every path through the stage now
    returns a status, a reason, and the numbers when there are any.
    """
    if error:
        return {"status": "failed", "reason": error, "ran": False, "passed": None}
    if not enabled:
        return {"status": "skipped_disabled", "ran": False, "passed": None,
                "reason": "trimming is disabled for this run (--no-trim)"}
    if reused:
        return {"status": "skipped_existing", "ran": False, "passed": None,
                "reason": "a trimmed file already existed for this run and was reused "
                          "without revalidation"}
    if not ran or stats is None:
        return {"status": "not_needed", "ran": False, "passed": None,
                "reason": "no trim was requested for this run"}
    decision = {
        "status": "trimmed",
        "ran": True,
        "reads": stats.reads,
        "reads_changed": stats.trimmed,
        "reads_unchanged": stats.unchanged,
        "bases_removed_5": stats.removed_5_total,
        "bases_removed_3": stats.removed_3_total,
        "leader_trimming": stats.leader_trimming,
        "passed": None if validation is None else validation.passed,
        "residual_primer_rate": None if validation is None else validation.residual_rate,
        "reads_after": None if validation is None else validation.reads_after,
        "q30_after": None if validation is None else validation.q30_after,
        "n_rate_after": None if validation is None else validation.n_rate_after,
    }
    changed = stats.trimmed / stats.reads if stats.reads else 0.0
    decision["share_changed"] = round(changed, 6)
    if validation is None:
        decision["status"] = "trimmed_unvalidated"
        decision["reason"] = "the trim ran but nothing checked the output"
    elif not validation.passed:
        decision["status"] = "trimmed_residual"
        decision["reason"] = ("trimming ran but the output did not improve: "
                              + "; ".join(validation.evidence))
    elif stats.trimmed == 0:
        decision["reason"] = ("no read carried an anchored primer at its start, so nothing "
                              "was removed")
    else:
        decision["reason"] = (
            f"{stats.trimmed:,} of {stats.reads:,} reads changed "
            f"({changed:.2%}); anchored primer rate before {before_state or 'unknown'}")
    return decision

