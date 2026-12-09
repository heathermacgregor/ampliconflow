"""Primer checker: IUPAC-aware detection of known primers in FASTQ reads.

Origin: workflow_16s/src/workflow_16s/qc/primer_qc.py :: PrimerQC @ de25d93 (read-only).

Adopted:
- IUPAC-aware matching of a primer set against reads.
- 5' and 3' window scanning, and reverse-complement orientation detection.
- Adapter and PhiX contamination frequencies.

Adapted:
- Pure-Python bounded-mismatch matcher, seeded by exact anchor blocks, instead of
  one cutadapt subprocess per primer. Anchors are used both as a cheap candidate
  filter and to drive verification, so only plausible start offsets are scored.
- One reverse complement per read, not one per read per primer.
- dnaio for FASTQ reading instead of Biopython SeqIO.
- The mismatch budget scales with primer length (`error_rate`), capped by
  `max_mismatches`, so a 17-mer cannot tolerate two substitutions the way a
  20-mer can.
- Hits are anchored: a primer counts as detected only when the site sits within
  `anchor_tolerance` bases of the searched read end. A matched site further in is
  still reported, but as `internal_rate`, because that is the signature of
  already-trimmed primers rather than of a primer site at the read end.
- Primers that share a sequence are collapsed to one entry with all names listed
  as variants. The probeBase snapshot carries many aliases per site, and reporting
  one row per alias made a single site look like eight independent detections.

Dropped:
- The HTML report generator (was a CSV writer under an `.html` name).
- The pandas frame and the per-primer cutadapt subprocess path.

Matching rule: a read matches a primer when the primer occurs within the searched
window with at most its budget of substitutions. IUPAC codes in the primer match
any of their allowed bases. Verification is driven by anchor blocks: the primer is
split into `budget + 1` blocks, so at most `budget` of them can contain a
substitution and at least one must match exactly. Only fully unambiguous blocks are
used as anchors; a primer with no unambiguous block falls back to a full scan.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import dnaio

from .primer_data import Primer
from .primer_data import get as get_primer
from .primer_data import primers as snapshot_primers

DEFAULT_WINDOW = 100
DEFAULT_MAX_MISMATCHES = 2
DEFAULT_ERROR_RATE = 0.10
DEFAULT_ANCHOR_TOLERANCE = 5
DEFAULT_MAX_READS = 10_000
DEFAULT_ANCHOR_MIN = 6
# Shortest exact run accepted as a fallback anchor. Weaker than DEFAULT_ANCHOR_MIN on
# purpose, so that primers whose clean blocks are short or degenerate still get anchors.
FALLBACK_ANCHOR_MIN = 4
# A read end counts as carrying a primer at this rate. Chosen well above the
# chance-match floor measured on PRJEB21351 (non-terminal loci sat at 4-5%), so a
# one-ended library cannot be reported as a two-ended one.
DEFAULT_END_RATE = 0.2

ENDS = ("5prime", "3prime")

# IUPAC nucleotide codes to the bases they allow.
IUPAC_ALLOWED: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

# Adopted from PrimerQC.ILLUMINA_ADAPTERS and PrimerQC.PHIX_SEQUENCE.
ADAPTERS: dict[str, str] = {
    "TruSeq_Universal": "AGATCGGAAGAGC",
    "Nextera_Transposase": "CTGTCTCTTATACACATCT",
}
PHIX_SEQUENCE = "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCT"

_COMPLEMENT = str.maketrans(
    "ACGTUNRYSWKMBDHVacgtunryswkmbdhv",
    "TGCAANYRSWMKVHDBTGCAANYRSWMKVHDB",
)


def reverse_complement(sequence: str) -> str:
    """Reverse complement, IUPAC-aware."""
    return sequence.translate(_COMPLEMENT)[::-1]


def mismatch_budget(length: int, max_mismatches: int, error_rate: float) -> int:
    """Substitutions allowed for a primer of this length."""
    if length <= 0 or max_mismatches <= 0 or error_rate <= 0:
        return 0
    return max(0, min(max_mismatches, int(length * error_rate)))


# A/C/G/T as one bit each, so a match at a position is a bitwise AND rather than a set
# membership test. The primer matcher is the hot loop of the whole QC stage (PERF-1), so
# the per-base work is reduced to integer arithmetic over precomputed masks.
_BASE_BITS = {"A": 1, "C": 2, "G": 4, "T": 8, "U": 8}


def _mask(bases: frozenset[str]) -> int:
    return sum(_BASE_BITS.get(base, 0) for base in bases)


def _allowed(sequence: str) -> tuple[frozenset[str], ...]:
    return tuple(frozenset(IUPAC_ALLOWED.get(base, "ACGT")) for base in sequence.upper())


def _anchor(block: Sequence[frozenset[str]], min_length: int) -> str | None:
    """Exact string for a block, or None if it is ambiguous or too short."""
    if len(block) < min_length:
        return None
    bases = []
    for allowed in block:
        if len(allowed) != 1:
            return None
        bases.append(next(iter(allowed)))
    return "".join(bases)


def _longest_exact_run(block: Sequence[frozenset[str]], start: int) -> tuple[str, int] | None:
    """Longest run of unambiguous bases in a block, as (run, offset inside the primer)."""
    best: tuple[str, int] | None = None
    run_start: int | None = None
    for i in range(len(block) + 1):
        single = i < len(block) and len(block[i]) == 1
        if single:
            if run_start is None:
                run_start = i
        elif run_start is not None:
            length = i - run_start
            if best is None or length > len(best[0]):
                best = ("".join(next(iter(a)) for a in block[run_start:i]), start + run_start)
            run_start = None
    return best


def _fallback_anchors(allowed: tuple[frozenset[str], ...], budget: int) -> list[tuple[str, int]]:
    """Anchors for a pattern whose clean blocks are too short or degenerate.

    The primer is split into `budget + 1` blocks; at most `budget` can hold a
    substitution, so one block is always matched exactly. Take each block's longest
    exact run as an anchor, and accept the set only when every block yields one of at
    least `FALLBACK_ANCHOR_MIN`. Then the substitution-free block's run is present in
    any within-budget read, so no true hit is missed. If any block has no usable run
    the anchors cannot be guaranteed, and the pattern keeps the full scan.
    """
    size = max(1, -(-len(allowed) // (budget + 1)))
    blocks = [(start, allowed[start : start + size]) for start in range(0, len(allowed), size)]
    if len(blocks) < budget + 1:
        return []
    runs: list[tuple[str, int]] = []
    for start, block in blocks:
        run = _longest_exact_run(block, start)
        if run is None or len(run[0]) < FALLBACK_ANCHOR_MIN:
            return []
        runs.append(run)
    return runs


@dataclass(frozen=True)
class _Pattern:
    name: str
    variants: tuple[str, ...]
    orientation: str  # "forward" or "reverse"
    allowed: tuple[frozenset[str], ...]
    masks: tuple[int, ...]  # per-position base mask, for the bitwise score
    anchors: tuple[tuple[str, int], ...]  # (anchor, offset inside the primer)
    budget: int
    ordered: bool = False  # fallback anchors: score candidates in ascending offset


def _patterns(
    primer_set: Iterable[Primer],
    max_mismatches: int,
    error_rate: float = DEFAULT_ERROR_RATE,
) -> tuple[_Pattern, ...]:
    """Compile primers to patterns, collapsing entries that share a sequence."""
    groups: dict[str, list[Primer]] = {}
    for primer in primer_set:
        groups.setdefault(primer.seq.upper(), []).append(primer)

    patterns: list[_Pattern] = []
    for sequence, members in groups.items():
        budget = mismatch_budget(len(sequence), max_mismatches, error_rate)
        variants = tuple(member.name for member in members)
        for orientation, text in (("forward", sequence), ("reverse", reverse_complement(sequence))):
            allowed = _allowed(text)
            size = max(1, len(allowed) // (budget + 1))
            anchors = []
            for start in range(0, len(allowed), size):
                anchor = _anchor(allowed[start : start + size], DEFAULT_ANCHOR_MIN)
                if anchor:
                    anchors.append((anchor, start))
            ordered = False
            if not anchors:
                anchors = _fallback_anchors(allowed, budget)
                ordered = bool(anchors)
            patterns.append(
                _Pattern(
                    name=members[0].name,
                    variants=variants,
                    orientation=orientation,
                    allowed=allowed,
                    masks=tuple(_mask(bases) for bases in allowed),
                    anchors=tuple(anchors),
                    budget=budget,
                    ordered=ordered,
                )
            )
    return tuple(patterns)


class PatternIndex:
    """Anchor index over patterns, for cheap candidate lookup per window.

    Patterns are indexed by the first `k` bases of each anchor, and a candidate is
    confirmed with an exact substring test on the full anchor. Anchors may be longer
    than `k`, which happens whenever a primer is split into short blocks.
    """

    def __init__(self, patterns: Sequence[_Pattern], k: int = DEFAULT_ANCHOR_MIN):
        self.k = k
        self._by_prefix: dict[str, list[tuple[str, _Pattern]]] = {}
        self._unanchored: list[_Pattern] = []
        for pattern in patterns:
            if not pattern.anchors or any(len(anchor) < k for anchor, _ in pattern.anchors):
                # No anchor, or an anchor too short to index: a hit reachable only
                # through the short anchor would be missed by the prefix lookup, so
                # the pattern must stay a candidate for every window.
                self._unanchored.append(pattern)
                continue
            for anchor, _ in pattern.anchors:
                self._by_prefix.setdefault(anchor[:k], []).append((anchor, pattern))

    def candidates(self, window: str) -> list[_Pattern]:
        seen: set[int] = set()
        found: list[_Pattern] = []
        for position in range(len(window) - self.k + 1):
            for anchor, pattern in self._by_prefix.get(window[position : position + self.k], ()):
                if id(pattern) in seen:
                    continue
                if anchor in window:
                    seen.add(id(pattern))
                    found.append(pattern)
        found.extend(pattern for pattern in self._unanchored if id(pattern) not in seen)
        return found


def _text_masks(text: str) -> list[int]:
    """Per-position bitmask of a read. A base not in A/C/G/T (for example N) is 0, which
    matches nothing, so it counts as a mismatch, exactly as the set test did."""
    return [_BASE_BITS.get(char, 0) for char in text]


def _score(pattern: _Pattern, masks: Sequence[int], start: int) -> int | None:
    """Mismatch count for an alignment at `start`, or None if over budget."""
    mismatches = 0
    for offset, mask in enumerate(pattern.masks):
        if not (masks[start + offset] & mask):
            mismatches += 1
            if mismatches > pattern.budget:
                return None
    return mismatches


def match(
    pattern: _Pattern, text: str, masks: Sequence[int] | None = None
) -> tuple[int, int] | None:
    """Best (offset, mismatches) for pattern in text, or None within budget.

    `masks` is the read's base masks; a caller that scores many patterns against one
    fragment (the scanner) passes it once so it is built once, not once per pattern.
    """
    length = len(pattern.allowed)
    if length == 0 or len(text) < length:
        return None
    limit = len(text) - length
    if masks is None:
        masks = _text_masks(text)
    best: tuple[int, int] | None = None
    tried: set[int] = set()

    if pattern.anchors and pattern.ordered:
        starts: set[int] = set()
        for anchor, offset in pattern.anchors:
            position = text.find(anchor)
            while position != -1:
                start = position - offset
                if 0 <= start <= limit:
                    starts.add(start)
                position = text.find(anchor, position + 1)
        for start in sorted(starts):
            score = _score(pattern, masks, start)
            if score is not None:
                if score == 0:
                    return (start, 0)
                if best is None or score < best[1]:
                    best = (start, score)
    elif pattern.anchors:
        for anchor, offset in pattern.anchors:
            position = text.find(anchor)
            while position != -1:
                start = position - offset
                if 0 <= start <= limit and start not in tried:
                    tried.add(start)
                    score = _score(pattern, masks, start)
                    if score is not None:
                        if score == 0:
                            return (start, 0)
                        if best is None or score < best[1]:
                            best = (start, score)
                position = text.find(anchor, position + 1)
    else:
        for start in range(limit + 1):
            score = _score(pattern, masks, start)
            if score is not None:
                if score == 0:
                    return (start, 0)
                if best is None or score < best[1]:
                    best = (start, score)
    return best


def _primer_key(primer_set: Iterable[Primer]) -> tuple[tuple[str, str], ...]:
    """Hashable identity for a primer set: name and sequence, in order."""
    return tuple((primer.name, primer.seq.upper()) for primer in primer_set)


@lru_cache(maxsize=8)
def _compiled_index(
    key: tuple[tuple[str, str], ...],
    max_mismatches: int,
    error_rate: float,
) -> PatternIndex:
    """Compiled pattern index, reused across reads.

    Compiling the patterns is not read-dependent, so doing it per read costs time
    proportional to reads times primers. The key is the primer content, so a changed
    set compiles afresh. The returned index is read-only and shared safely.
    """
    primers = [Primer(name=name, seq=sequence) for name, sequence in key]
    return PatternIndex(_patterns(primers, max_mismatches, error_rate))


@dataclass(frozen=True)
class PrimerHit:
    """One primer occurrence in one read."""

    name: str
    orientation: str
    end: str
    offset: int
    mismatches: int
    anchored: bool
    length: int = 0
    variants: tuple[str, ...] = ()


def _is_anchored(end: str, offset: int, length: int, fragment_length: int, tolerance: int) -> bool:
    if end == "any":
        return False
    if end == "5prime":
        return offset <= tolerance
    return (fragment_length - (offset + length)) <= tolerance


def scan_read(
    sequence: str,
    index: PatternIndex,
    *,
    window: int = DEFAULT_WINDOW,
    anchor_tolerance: int = DEFAULT_ANCHOR_TOLERANCE,
    ends: Sequence[str] = ENDS,
) -> list[PrimerHit]:
    """Scan a read for primer hits at the requested ends.

    Hits are returned for any offset inside the window; `anchored` records whether
    the site sits within `anchor_tolerance` bases of the read end.
    """
    text = sequence.upper()
    hits: list[PrimerHit] = []
    for end in ends:
        if end == "5prime":
            fragment = text[:window]
        elif end == "3prime":
            fragment = text[-window:]
        else:  # "any": the whole sequence
            fragment = text
        if not fragment:
            continue
        masks = _text_masks(fragment)
        for pattern in index.candidates(fragment):
            found = match(pattern, fragment, masks)
            if found is not None:
                offset, mismatches = found
                length = len(pattern.allowed)
                hits.append(
                    PrimerHit(
                        name=pattern.name,
                        orientation=pattern.orientation,
                        end=end,
                        offset=offset,
                        mismatches=mismatches,
                        anchored=_is_anchored(end, offset, length, len(fragment), anchor_tolerance),
                        length=length,
                        variants=pattern.variants,
                    )
                )
    return hits


@dataclass(frozen=True)
class PrimerStat:
    """Per-primer detection summary for one file."""

    name: str
    direction: str
    reads_hit: int
    rate: float  # anchored within the mismatch budget
    exact_rate: float  # anchored with zero mismatches
    internal_rate: float  # matched, but away from the read end
    mean_mismatches: float
    variants: tuple[str, ...] = ()
    ends: tuple[str, ...] = ()


@dataclass(frozen=True)
class PrimerReport:
    """Per-file primer detection summary."""

    path: str
    reads_examined: int
    window: int
    max_mismatches: int
    anchor_tolerance: int
    stats: tuple[PrimerStat, ...]
    contamination: dict[str, float] = field(default_factory=dict)

    def detected(self, min_rate: float = 0.5) -> tuple[PrimerStat, ...]:
        """Primers anchored in at least `min_rate` of the examined reads."""
        return tuple(stat for stat in self.stats if stat.rate >= min_rate)

    @property
    def anchored_rate(self) -> float:
        """Share of reads with any primer site at a read end (max across primers)."""
        return max((stat.rate for stat in self.stats), default=0.0)

    @property
    def internal_rate(self) -> float:
        """Largest share of reads with a primer site away from the read ends."""
        return max((stat.internal_rate for stat in self.stats), default=0.0)

    @property
    def primer_state(self) -> str:
        """Whether reads still carry primers at their ends.

        'present' when sites are anchored, 'trimmed' when sites appear only inside
        the read (the signature of primers removed before this file), otherwise
        'absent'.
        """
        if self.anchored_rate >= 0.05:
            return "present"
        if self.internal_rate >= 0.10:
            return "trimmed"
        return "absent"

    @property
    def primer_names(self) -> tuple[str, ...]:
        return tuple(stat.name for stat in self.stats)

    @property
    def primer_ends(self) -> str:
        """Which read ends carry a primer. 'both', 'one' or 'none'.

        `primer_state` answers whether primers are still on the reads; this answers
        where. Measured on PRJEB21351: 1,110 of 1,783 runs had the 3' site at 77% and
        nothing above 5% at the 5' end, and the old report called all of them
        "present", which reads as a complete pair.
        """
        ends: set[str] = set()
        for stat in self.stats:
            if stat.rate >= DEFAULT_END_RATE:
                ends.update(stat.ends)
        if not ends:
            return "none"
        return "both" if {"5prime", "3prime"} <= ends else "one"

    def sites(self, *, min_overlap: float = 0.5) -> tuple[tuple[str, ...], ...]:
        """Primer names grouped by physical site, from their snapshot positions.

        A forward and a reverse entry whose positions overlap are one oligo seen on
        both strands, not two primers. On PRJEB21351, 909F (909-926) and 907R
        (907-926) each reported 69.8%, which a pair vote would read as two anchors
        when it is one.
        """
        groups: list[list[str]] = []
        spans: list[tuple[int, int] | None] = []
        for stat in self.stats:
            primer = get_primer(stat.name)
            span = _position_bounds(primer.position) if primer is not None else None
            if span is None and primer is not None:
                span = _position_bounds(primer.position or "")
            joined = False
            if span is not None:
                for index, existing in enumerate(spans):
                    if existing is None:
                        continue
                    low = max(span[0], existing[0])
                    high = min(span[1], existing[1])
                    overlap = high - low + 1
                    shorter = min(span[1] - span[0] + 1, existing[1] - existing[0] + 1)
                    if shorter > 0 and overlap >= min_overlap * shorter:
                        groups[index].append(stat.name)
                        joined = True
                        break
            if not joined:
                groups.append([stat.name])
                spans.append(span)
        return tuple(tuple(dict.fromkeys(group)) for group in groups)


def _position_bounds(position: str) -> tuple[int, int] | None:
    """E. coli bounds from a probeBase position string such as '907-926'."""
    text = (position or "").replace(" ", "")
    parts = text.split("-")
    if len(parts) != 2 or not all(part.isdigit() for part in parts):
        return None
    start, end = int(parts[0]), int(parts[1])
    return (start, end) if start <= end else (end, start)


def _contamination_frequencies(sequences: Sequence[str]) -> dict[str, float]:
    if not sequences:
        return {name: 0.0 for name in (*ADAPTERS, "PhiX")}
    hits = {name: 0 for name in ADAPTERS}
    hits["PhiX"] = 0
    for sequence in sequences:
        text = sequence.upper()
        reverse = reverse_complement(text)
        for name, adapter in ADAPTERS.items():
            if adapter in text or adapter in reverse:
                hits[name] += 1
        if PHIX_SEQUENCE in text or PHIX_SEQUENCE in reverse:
            hits["PhiX"] += 1
    total = len(sequences)
    return {name: count / total for name, count in hits.items()}


@dataclass
class _Accumulator:
    reads: int = 0
    hits: int = 0
    exact: int = 0
    internal: int = 0
    mismatches: int = 0
    ends: set[str] = field(default_factory=set)


def check_fastq(
    path: str | Path,
    *,
    primer_set: Sequence[Primer] | None = None,
    max_reads: int = DEFAULT_MAX_READS,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    error_rate: float = DEFAULT_ERROR_RATE,
    anchor_tolerance: int = DEFAULT_ANCHOR_TOLERANCE,
    contamination: bool = True,
) -> PrimerReport:
    """Scan a FASTQ file (plain or gzipped) and report primer detection rates."""
    chosen = tuple(primer_set) if primer_set is not None else snapshot_primers()
    default_scan = (
        primer_set is None
        and max_mismatches == DEFAULT_MAX_MISMATCHES
        and error_rate == DEFAULT_ERROR_RATE
    )
    index = (
        _default_index()
        if default_scan
        else _compiled_index(_primer_key(chosen), max_mismatches, error_rate)
    )
    directions = {primer.name.upper(): (primer.direction or "unknown") for primer in chosen}

    reads = 0
    accumulators: dict[str, _Accumulator] = {}
    variants: dict[str, tuple[str, ...]] = {}
    sampled: list[str] = []

    with dnaio.open(str(path)) as handle:
        for record in handle:
            if reads >= max_reads:
                break
            sequence = record.sequence.upper()
            reads += 1
            if contamination:
                sampled.append(sequence)
            best: dict[str, PrimerHit] = {}
            # The default set and budget share the memoised scan with the other checkers,
            # so one read is scored once for the primer check, the 16S check and trimming.
            hits = (
                _scan_default(sequence, window, anchor_tolerance, tuple(ENDS))
                if default_scan
                else scan_read(sequence, index, window=window, anchor_tolerance=anchor_tolerance)
            )
            for hit in hits:
                current = best.get(hit.name)
                # An anchored site is the evidence; an internal match is a fallback. Prefer
                # the anchored hit even when the internal one has fewer mismatches, or a
                # read whose 5' region happens to match better hides its own primer site.
                if current is None or (hit.anchored, -hit.mismatches) > (
                    current.anchored,
                    -current.mismatches,
                ):
                    best[hit.name] = hit
            for name, hit in best.items():
                stats = accumulators.setdefault(name, _Accumulator())
                variants.setdefault(name, hit.variants)
                if hit.anchored:
                    stats.hits += 1
                    stats.ends.add(hit.end)
                    stats.mismatches += hit.mismatches
                    if hit.mismatches == 0:
                        stats.exact += 1
                else:
                    stats.internal += 1

    primer_stats = tuple(
        PrimerStat(
            name=name,
            direction=directions.get(name.upper(), "unknown"),
            reads_hit=stats.hits,
            rate=stats.hits / reads if reads else 0.0,
            exact_rate=stats.exact / reads if reads else 0.0,
            internal_rate=stats.internal / reads if reads else 0.0,
            mean_mismatches=stats.mismatches / stats.hits if stats.hits else 0.0,
            variants=variants.get(name, (name,)),
            ends=tuple(sorted(stats.ends)),
        )
        for name, stats in sorted(
            accumulators.items(),
            key=lambda item: (-item[1].hits, -item[1].internal, item[0]),
        )
    )

    return PrimerReport(
        path=str(path),
        reads_examined=reads,
        window=window,
        max_mismatches=max_mismatches,
        anchor_tolerance=anchor_tolerance,
        stats=primer_stats,
        contamination=_contamination_frequencies(sampled) if contamination else {},
    )


def find_motifs(
    sequence: str,
    motifs: Sequence[tuple[str, str]],
    *,
    max_mismatches: int = 1,
    error_rate: float = DEFAULT_ERROR_RATE,
) -> list[str]:
    """Labels of motif sequences found anywhere in a sequence (not end-anchored).

    Used for position-independent signatures, where a conserved 16S motif inside the
    read is the evidence of interest.
    """
    motif_set = [Primer(name=label, seq=text) for label, text in motifs]
    index = _compiled_index(_primer_key(motif_set), max_mismatches, error_rate)
    labels: list[str] = []
    for hit in scan_read(sequence, index, ends=("any",)):
        for variant in hit.variants:
            if variant not in labels:
                labels.append(variant)
    return labels


@lru_cache(maxsize=1)
def _default_index() -> PatternIndex:
    """The compiled index for the packaged snapshot, built once (the default set)."""
    return _compiled_index(
        _primer_key(snapshot_primers()), DEFAULT_MAX_MISMATCHES, DEFAULT_ERROR_RATE
    )


@lru_cache(maxsize=16384)
def _scan_default(
    sequence: str, window: int, anchor_tolerance: int, ends: tuple[str, ...]
) -> tuple[PrimerHit, ...]:
    """Memoised scan with the default snapshot and default budget.

    A single read is scanned several times per run: the primer check, the 16S check, the
    structure and orientation checks, and trimming each look at the same sequence. The
    scan is pure in (sequence, window, tolerance, ends) for a fixed primer set, so the
    result is cached and the per-read cost is paid once.
    """
    return tuple(
        scan_read(
            sequence, _default_index(), window=window, anchor_tolerance=anchor_tolerance, ends=ends
        )
    )


def scan_sequence(
    sequence: str,
    *,
    primer_set: Sequence[Primer] | None = None,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    error_rate: float = DEFAULT_ERROR_RATE,
    anchor_tolerance: int = DEFAULT_ANCHOR_TOLERANCE,
    ends: Sequence[str] = ENDS,
) -> list[PrimerHit]:
    """Scan one sequence with a primer set, building the index internally.

    The default set and budget (the common case) go through a memoised path, because the
    same read is scanned by several stages; a custom set or budget scans directly.
    """
    if (
        primer_set is None
        and max_mismatches == DEFAULT_MAX_MISMATCHES
        and error_rate == DEFAULT_ERROR_RATE
    ):
        return list(_scan_default(sequence, window, anchor_tolerance, tuple(ends)))
    chosen = tuple(primer_set) if primer_set is not None else snapshot_primers()
    index = _compiled_index(_primer_key(chosen), max_mismatches, error_rate)
    return scan_read(sequence, index, window=window, anchor_tolerance=anchor_tolerance, ends=ends)


def detect_primers(
    sequence: str,
    *,
    primer_set: Sequence[Primer] | None = None,
    window: int = DEFAULT_WINDOW,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    error_rate: float = DEFAULT_ERROR_RATE,
    anchor_tolerance: int = DEFAULT_ANCHOR_TOLERANCE,
    anchored_only: bool = True,
) -> list[str]:
    """Names of known primers detected in a sequence (convenience wrapper)."""
    hits = scan_sequence(
        sequence,
        primer_set=primer_set,
        window=window,
        max_mismatches=max_mismatches,
        error_rate=error_rate,
        anchor_tolerance=anchor_tolerance,
    )
    ordered: list[str] = []
    for hit in hits:
        if anchored_only and not hit.anchored:
            continue
        if hit.name not in ordered:
            ordered.append(hit.name)
    return ordered
