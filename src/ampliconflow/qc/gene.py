"""16S checker: decide whether a read or amplicon looks like 16S rRNA.

Origin: workflow_16s/src/workflow_16s/upstream/sequences/analysis.py :: Validate16S @ de25d93
(read-only).

Adopted:
- A minimum length floor (legacy `min_len`) before a read is considered at all.
- A capped number of reads per run (`max_reads`) for a fast pass.
- A per-run pass rate as the report signal.

Adapted:
- Primer evidence from our own detector instead of a vsearch alignment against a 16S
  reference database, so the check runs offline and in milliseconds. The result is
  reported as primer-based evidence, not as an alignment identity.
- The subfragment label comes from the primer pair, via `qc.subfragment`.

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
    DEFAULT_MAX_MISMATCHES,
    DEFAULT_WINDOW,
    detect_primers,
    scan_sequence,
)

DEFAULT_MIN_LENGTH = 100
DEFAULT_GENE_MAX_READS = 1_000

# Weight of the two evidence checks in `QcVerdict.confidence`.
_LENGTH_WEIGHT = 0.4
_PRIMER_WEIGHT = 0.6


def _hits(
    sequence: str, primer_set: Sequence[Primer] | None, window: int, max_mismatches: int
) -> list:
    return scan_sequence(
        sequence, primer_set=primer_set, window=window, max_mismatches=max_mismatches
    )


def check_16s(
    sequence: str,
    *,
    run_accession: str = "",
    min_length: int = DEFAULT_MIN_LENGTH,
    primer_set: Sequence[Primer] | None = None,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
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

    hits = _hits(text, primer_set, window, max_mismatches) if length_ok else []
    if hits:
        confidence += _PRIMER_WEIGHT
        for hit in hits[:5]:
            evidence.append(
                f"primer {hit.name} ({hit.orientation}) at {hit.end} offset {hit.offset}, "
                f"{hit.mismatches} mismatch(es)"
            )
    else:
        evidence.append("no known 16S primer in the searched windows")

    names: list[str] = []
    for hit in hits:
        if hit.name not in names:
            names.append(hit.name)
    sub = None
    if len(names) >= 2:
        sub = subfragment.identify_subfragment(names, max_span=int(length * 1.5))
    if sub:
        evidence.append(f"primer pair spans {sub}")

    passed = length_ok and bool(hits)
    return QcVerdict(
        run_accession=run_accession,
        target_gene=TargetGene.RRNA_16S if passed else None,
        primers=names,
        subfragment=sub,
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
    primers: tuple[str, ...]
    min_length: int
    window: int
    max_mismatches: int
    max_reads: int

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
) -> GeneReport:
    """Sample reads from a FASTQ file and report the share that look like 16S.

    `run_accession` is accepted for symmetry with `check_16s`; use `verdict()` to
    turn a report into a `QcVerdict` when a run-level verdict is needed.
    """
    reads = 0
    with_primer = 0
    length_total = 0
    names: list[str] = []

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            sequence = record.sequence.upper()
            reads += 1
            length_total += len(sequence)
            if len(sequence) < min_length:
                continue
            found = detect_primers(
                sequence, primer_set=primer_set, window=window, max_mismatches=max_mismatches
            )
            if found:
                with_primer += 1
                for name in found:
                    if name not in names:
                        names.append(name)

    rate = with_primer / reads if reads else 0.0
    return GeneReport(
        path=str(path),
        reads_examined=reads,
        reads_with_primer=with_primer,
        rate=rate,
        mean_length=length_total / reads if reads else 0.0,
        primers=tuple(names),
        min_length=min_length,
        window=window,
        max_mismatches=max_mismatches,
        max_reads=max_reads,
    )


def verdict(report: GeneReport, *, run_accession: str | None = None) -> QcVerdict:
    """Turn a per-file report into a run-level verdict."""
    accession = run_accession if run_accession is not None else Path(report.path).stem
    evidence = [
        f"reads examined={report.reads_examined} (cap {report.max_reads})",
        f"reads with a known 16S primer={report.reads_with_primer} ({report.rate:.1%})",
        f"mean length={report.mean_length:.0f}",
    ]
    sub = None
    if len(report.primers) >= 2:
        sub = subfragment.identify_subfragment(
            list(report.primers), max_span=int(report.mean_length * 1.5)
        )
    if sub:
        evidence.append(f"primer pair spans {sub}")
    return QcVerdict(
        run_accession=accession,
        target_gene=TargetGene.RRNA_16S if report.passed else None,
        primers=list(report.primers),
        subfragment=sub,
        confidence=round(min(1.0, report.rate), 2),
        passed=report.passed,
        evidence=evidence,
    )
