"""16S checker: decide whether a read or amplicon looks like 16S rRNA.

Origin: workflow_16s/src/workflow_16s/upstream/sequences/analysis.py :: Validate16S @ de25d93
(read-only).

Adopted:
- A minimum length floor (legacy `min_len`) before a read is considered at all.
- A capped number of reads per run (`max_reads`) for a fast pass.
- A per-run pass rate as the report signal.
- The merged-read length heuristic (legacy `is_merged_read`, threshold 320 bp).

Adapted:
- Primer evidence from our own detector instead of a vsearch alignment against a 16S
  reference database, so the check runs offline and in milliseconds. The result is
  reported as primer-based evidence, not as an alignment identity.
- The subfragment label comes from the primer pair, via `qc.subfragment`, and is
  rejected when the spanned region cannot fit inside the read.
- The observed mean read length is checked against the expected amplicon range for
  the inferred region, which catches a wrong region claim and unimplemented merging.

Dropped:
- The vsearch alignment path (legacy used `--usearch_global` against a 16S UDB). A
  vsearch engine can add alignment confirmation later without changing this API.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import dnaio

from ..models import QcVerdict, TargetGene
from . import subfragment
from .primer_data import Primer
from .primers import (
    DEFAULT_ANCHOR_TOLERANCE,
    DEFAULT_ERROR_RATE,
    DEFAULT_MAX_MISMATCHES,
    DEFAULT_WINDOW,
    detect_primers,
    scan_sequence,
)

DEFAULT_MIN_LENGTH = 100
DEFAULT_GENE_MAX_READS = 1_000
# A primer may name a region only when it is anchored in a material share of the sampled
# reads. Measured on PRJNA1288356: U341F/Bakt_341F hit 0.9% of reads with one mismatch and no
# exact match, and that was enough to label two runs V3 while the alignment span, the stronger
# evidence, could anchor nothing at all. A false region label splits a study into two tables.
MIN_REGION_PRIMER_RATE = 0.10

# Adopted from the legacy merged-read heuristic in infer/infer_region.py.
MERGED_MIN_LENGTH = 320

# Weight of the two evidence checks in `QcVerdict.confidence`.
_LENGTH_WEIGHT = 0.4
_PRIMER_WEIGHT = 0.6


def _hits(
    sequence: str,
    primer_set: Sequence[Primer] | None,
    window: int,
    max_mismatches: int,
    error_rate: float,
    anchor_tolerance: int,
) -> list:
    return scan_sequence(
        sequence,
        primer_set=primer_set,
        window=window,
        max_mismatches=max_mismatches,
        error_rate=error_rate,
        anchor_tolerance=anchor_tolerance,
    )


def _primer_span(first: object, second: object) -> int | None:
    """The gene-coordinate span between two primer hits, when both positions are known."""
    a = subfragment.primer_position(getattr(first, "name", ""))
    b = subfragment.primer_position(getattr(second, "name", ""))
    if a is None or b is None:
        return None
    return max(a[1], b[1]) - min(a[0], b[0])


def _best_pair(anchored: list, length: int) -> tuple | None:
    """The forward and reverse anchored primer that best bound the amplicon.

    A read can match many primer names in one window: the snapshot carries aliases and
    degenerate relatives, and grouping or inferring from all of them is noise. The amplicon is
    bounded by one forward end and one reverse end, so take the pair with the fewest total
    mismatches whose positions span a plausible amplicon (at most 1.5 read lengths), preferring
    the tightest such span. Returns None when no convincing pair exists.
    """
    forwards = [hit for hit in anchored if subfragment.primer_direction([hit.name]) == "forward"]
    reverses = [hit for hit in anchored if subfragment.primer_direction([hit.name]) == "reverse"]
    best: tuple[tuple[int, int], tuple] | None = None
    for first in forwards:
        for second in reverses:
            span = _primer_span(first, second)
            if span is None or span > length * 1.5:
                continue
            key = (first.mismatches + second.mismatches, span)
            if best is None or key < best[0]:
                best = (key, (first, second))
    return best[1] if best else None


def check_16s(
    sequence: str,
    *,
    run_accession: str = "",
    marker: "TargetGene" = None,
    min_length: int = DEFAULT_MIN_LENGTH,
    primer_set: Sequence[Primer] | None = None,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    error_rate: float = DEFAULT_ERROR_RATE,
    anchor_tolerance: int = DEFAULT_ANCHOR_TOLERANCE,
    observed_length: int | None = None,
) -> QcVerdict:
    """Label a sequence as 16S or not, with the evidence that supports the call."""
    text = sequence.strip().upper()
    length = len(text)
    evidence: list[str] = []
    confidence = 0.0

    length_ok = length >= min_length
    evidence.append(f"length={length} ({'ok' if length_ok else f'below {min_length}'})")
    if length_ok:
        confidence += _LENGTH_WEIGHT

    hits = (
        _hits(text, primer_set, window, max_mismatches, error_rate, anchor_tolerance)
        if length_ok
        else []
    )
    anchored = [hit for hit in hits if hit.anchored]
    if anchored:
        confidence += _PRIMER_WEIGHT
        for hit in anchored[:5]:
            evidence.append(
                f"primer {hit.name} ({hit.orientation}) anchored at {hit.end} offset "
                f"{hit.offset}, {hit.mismatches} mismatch(es)"
            )
    elif hits:
        evidence.append(
            f"{len(hits)} primer site(s) matched inside the read but none at a read end, "
            "which is the signature of already-trimmed primers"
        )
    else:
        evidence.append("no known 16S primer in the searched windows")

    names: list[str] = []
    for hit in anchored:
        if hit.name not in names:
            names.append(hit.name)
    # The amplicon is bounded by one forward and one reverse primer. A read that matches many
    # names in one window is matching aliases, so the pair is what the *region* is inferred
    # from; the full list of anchored names is still what the run reported.
    pair = _best_pair(anchored, int(length))
    pair_names = [hit.name for hit in pair] if pair is not None else []
    if pair_names and len(names) > len(pair_names):
        evidence.append(
            f"amplicon ends: {pair_names[0]} + {pair_names[1]}; a further "
            f"{len(names) - len(pair_names)} primer name(s) matched in one window"
        )
    sub = None
    sub_confidence: float | None = None
    basis: str | None = None
    if len(pair_names) == 2:
        sub, sub_confidence = subfragment.identify_subfragment_scored(
            pair_names, max_span=int(length * 1.5), observed_length=observed_length
        )
        basis = "pair" if sub else None
    if sub is None and len(names) >= 2:
        # No clean pair: vote over the names, but only pairs consistent with the fragment.
        sub, sub_confidence = subfragment.identify_subfragment_scored(
            names, max_span=int(length * 1.5), observed_length=observed_length
        )
        basis = "pair" if sub else None
    if sub is None and len(names) == 1:
        # A single forward or reverse primer still bounds the region once the read length is
        # known and that length fits the region's expected amplicon. A pair would be
        # stronger, so the call carries a lower confidence and the evidence states the basis.
        sub, sub_confidence = subfragment.identify_subfragment_scored(
            names, allow_single=True, read_length=int(length)
        )
        basis = "single" if sub else None
    if sub:
        if basis == "pair":
            evidence.append(f"primer pair spans {sub}")
        else:
            evidence.append(
                f"region {sub} inferred from one primer ({names[0]}) and read length "
                f"{int(length)} (confidence {sub_confidence:.2f})"
            )
        expected = subfragment.expected_amplicon(sub)
        if expected is not None:
            fits = expected[0] <= length <= expected[1]
            evidence.append(
                f"length {length} vs expected {expected[0]}-{expected[1]} for {sub}: "
                f"{'ok' if fits else 'outside'}"
            )

    passed = length_ok and bool(anchored)
    # The primer check reports the marker it was asked to test. Hard-coding 16S here is what
    # let an ITS study be filed as 16S whenever the primer path decided the call.
    tested = marker or TargetGene.RRNA_16S
    return QcVerdict(
        run_accession=run_accession,
        target_gene=tested if passed else None,
        primers=names,
        subfragment=sub,
        subfragment_confidence=sub_confidence,
        confidence=round(confidence, 2),
        passed=passed,
        evidence=evidence,
    )


@dataclass(frozen=True)
class GeneReport:
    """Per-file 16S summary: how many sampled reads look like 16S."""

    path: str
    reads_examined: int
    reads_with_primer: int
    rate: float
    mean_length: float
    max_length: int
    primers: tuple[str, ...]
    subfragment: str | None
    subfragment_confidence: float | None
    expected_length: tuple[int, int] | None
    length_matches_region: bool | None
    likely_merged: bool
    min_length: int
    window: int
    max_mismatches: int
    max_reads: int
    error_rate: float
    anchor_tolerance: int
    # The primer names that met the rate floor, and so were allowed to name the region.
    region_primers: tuple[str, ...] = ()

    @property
    def passed(self) -> bool:
        return self.reads_examined > 0 and self.rate >= 0.5


def check_fastq(
    path: str | Path,
    *,
    run_accession: str = "",
    primer_set: Sequence[Primer] | None = None,
    max_reads: int = DEFAULT_GENE_MAX_READS,
    min_length: int = DEFAULT_MIN_LENGTH,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    error_rate: float = DEFAULT_ERROR_RATE,
    anchor_tolerance: int = DEFAULT_ANCHOR_TOLERANCE,
    observed_length: int | None = None,
) -> GeneReport:
    """Sample reads from a FASTQ file and report the share that look like 16S.

    `run_accession` is accepted for symmetry with `check_16s`; use `verdict()` to
    turn a report into a `QcVerdict` when a run-level verdict is needed.
    """
    reads = 0
    with_primer = 0
    length_total = 0
    max_length = 0
    names: list[str] = []
    name_hits: dict[str, int] = {}

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            sequence = record.sequence.upper()
            reads += 1
            length = len(sequence)
            length_total += length
            max_length = max(max_length, length)
            if length < min_length:
                continue
            found = detect_primers(
                sequence,
                primer_set=primer_set,
                window=window,
                max_mismatches=max_mismatches,
                error_rate=error_rate,
                anchor_tolerance=anchor_tolerance,
            )
            if found:
                with_primer += 1
                for name in found:
                    name_hits[name] = name_hits.get(name, 0) + 1
                    if name not in names:
                        names.append(name)

    rate = with_primer / reads if reads else 0.0
    mean_length = length_total / reads if reads else 0.0
    # Only a primer anchored in a material share of reads may name the region. The full list
    # stays on the report, so a rare hit is still visible without being allowed to decide.
    supported = [
        name
        for name in names
        if reads and name_hits.get(name, 0) / reads >= MIN_REGION_PRIMER_RATE
    ]
    sub = None
    sub_confidence: float | None = None
    if len(supported) >= 2:
        # observed_length, when the run was merged, is the fragment that was sequenced: a
        # pair whose span is nowhere near it is not this library's pair.
        sub, sub_confidence = subfragment.identify_subfragment_scored(
            supported,
            max_span=int(mean_length * 1.5),
            observed_length=observed_length,
        )
    if sub is None and len(supported) == 1:
        sub, sub_confidence = subfragment.identify_subfragment_scored(
            supported, allow_single=True, read_length=int(round(mean_length))
        )
    expected = subfragment.expected_amplicon(sub) if sub else None
    return GeneReport(
        path=str(path),
        reads_examined=reads,
        reads_with_primer=with_primer,
        rate=rate,
        mean_length=mean_length,
        max_length=max_length,
        primers=tuple(names),
        region_primers=tuple(supported),
        subfragment=sub,
        subfragment_confidence=sub_confidence,
        expected_length=expected,
        length_matches_region=(
            expected[0] <= round(mean_length) <= expected[1] if expected is not None else None
        ),
        likely_merged=mean_length >= MERGED_MIN_LENGTH,
        min_length=min_length,
        window=window,
        max_mismatches=max_mismatches,
        max_reads=max_reads,
        error_rate=error_rate,
        anchor_tolerance=anchor_tolerance,
    )


def verdict(report: GeneReport, *, run_accession: str | None = None,
            marker: "TargetGene" = None) -> QcVerdict:
    """Turn a per-file report into a run-level verdict."""
    accession = run_accession if run_accession is not None else Path(report.path).stem
    evidence = [
        f"reads examined={report.reads_examined} (cap {report.max_reads})",
        f"reads with an anchored 16S primer={report.reads_with_primer} ({report.rate:.1%})",
        f"mean length={report.mean_length:.0f} max={report.max_length}",
    ]
    ignored = [name for name in report.primers if name not in report.region_primers]
    if ignored and report.primers:
        evidence.append(
            f"region naming ignored {', '.join(ignored)}: anchored in fewer than "
            f"{MIN_REGION_PRIMER_RATE:.0%} of the reads examined"
        )
    if report.subfragment:
        basis = (
            f" (confidence {report.subfragment_confidence:.2f})"
            if report.subfragment_confidence is not None
            else ""
        )
        evidence.append(f"primer pair spans {report.subfragment}{basis}")
    if report.expected_length is not None:
        verdict_text = "ok" if report.length_matches_region else "outside"
        evidence.append(
            f"mean length vs expected {report.expected_length[0]}-{report.expected_length[1]}: "
            f"{verdict_text}"
        )
    evidence.append(f"merged reads likely: {'yes' if report.likely_merged else 'no'}")
    tested = marker or TargetGene.RRNA_16S
    return QcVerdict(
        run_accession=accession,
        target_gene=tested if report.passed else None,
        primers=list(report.primers),
        subfragment=report.subfragment,
        subfragment_confidence=report.subfragment_confidence,
        confidence=round(min(1.0, report.rate), 2),
        passed=report.passed,
        evidence=evidence,
    )
