"""Subfragment checker: map a primer pair to a 16S V-region.

Origin: workflow_16s/src/workflow_16s/infer/infer_region.py (V_REGIONS, PRIMERS,
EXPECTED_AMP) and upstream/sequences/analysis.py :: PrimerFinder.infer_region_from_primer_pairs
@ de25d93 (read-only).

Adopted:
- E. coli coordinate table for V1 to V9.
- Expected amplicon length ranges per region, used for cross-validation.
- The fallback coordinate table for widely used primers that our probeBase snapshot
  does not carry (515F, 341F, 338R, 1064R, B969F, BA1406R).

Adapted:
- Coordinates resolve from our primer snapshot first (the probeBase `pos` field),
  falling back to the table above.
- Region assignment is interval containment over E. coli coordinates, instead of the
  legacy pair-index lookup against a separate region map.

Dropped:
- The three other copies of the region table found in the tree, and the
  vsearch-alignment inference path (an engine can add it later as confirmation).
"""

from __future__ import annotations

from collections.abc import Sequence

from .primer_data import get as get_primer

# E. coli 16S coordinates (SILVA preserves the E. coli numbering via the ARB alignment).
V_REGIONS: dict[str, tuple[int, int]] = {
    "V1": (69, 99),
    "V2": (137, 242),
    "V3": (433, 497),
    "V4": (576, 682),
    "V5": (822, 879),
    "V6": (986, 1043),
    "V7": (1117, 1173),
    "V8": (1243, 1294),
    "V9": (1435, 1465),
}

FULL_16S = (8, 1542)

# Adopted from infer_region.PRIMERS; used only when the snapshot lacks the name.
FALLBACK_POSITIONS: dict[str, tuple[int, int]] = {
    "27F": (8, 27),
    "338R": (338, 357),
    "341F": (341, 357),
    "515F": (515, 534),
    "784F": (784, 802),
    "806R": (786, 806),
    "1064R": (1064, 1083),
    "B969F": (969, 985),
    "BA1406R": (1406, 1422),
}

# Expected amplicon length per region label (adopted from infer_region.EXPECTED_AMP).
EXPECTED_AMPLICON: dict[str, tuple[int, int]] = {
    "V1-V2": (300, 400),
    "V3": (150, 200),
    "V3-V4": (400, 500),
    "V4": (250, 350),
    "V5-V6": (250, 350),
    "V6-V8": (400, 500),
    "V9": (100, 150),
}

DEFAULT_TOLERANCE = 25


def primer_position(name: str) -> tuple[int, int] | None:
    """E. coli coordinates for a primer name, snapshot first, table second."""
    primer = get_primer(name)
    if primer is not None and primer.position:
        bounds = _parse_position(primer.position)
        if bounds is not None:
            return bounds
    return FALLBACK_POSITIONS.get(name.strip().upper())


def _parse_position(position: str) -> tuple[int, int] | None:
    """Parse a probeBase position string such as '521-540'."""
    parts = position.replace(" ", "").split("-")
    if len(parts) != 2 or not all(part.isdigit() for part in parts):
        return None
    start, end = int(parts[0]), int(parts[1])
    return (start, end) if start <= end else (end, start)


def region_for_positions(start: int, end: int, *, tolerance: int = 0) -> tuple[str, ...]:
    """Regions fully contained in the given E. coli interval."""
    low, high = (start, end) if start <= end else (end, start)
    return tuple(
        name
        for name, (region_start, region_end) in V_REGIONS.items()
        if region_start >= low - tolerance and region_end <= high + tolerance
    )


def primer_direction(names: Sequence[str]) -> str | None:
    """The shared direction of a primer set, when the snapshot states one for all of them.

    'forward', 'reverse', or None when the set is mixed or the direction is not recorded. A
    forward primer extends into the read ahead of it, a reverse one behind it, so the direction
    turns a single anchored end into a bounded region instead of an ambiguous guess.
    """
    directions: set[str] = set()
    for name in names:
        primer = get_primer(name)
        text = str(getattr(primer, "direction", "") or "").lower() if primer is not None else ""
        if text.startswith("forward"):
            directions.add("forward")
        elif text.startswith("reverse"):
            directions.add("reverse")
    return directions.pop() if len(directions) == 1 else None


def _single_primer_region(bounds: tuple[int, int], span: int, tolerance: int) -> str | None:
    """The region one end plus a read of `span` bases implies, when the direction is clear.

    A primer's orientation is not known from its position alone, so both directions are tried
    and the answer is taken only when exactly one direction yields exactly one region (or both
    agree on one). Anything ambiguous returns None, rather than a confident guess.
    """
    low, high = bounds
    forward = region_for_positions(low, low + span, tolerance=tolerance)
    reverse = region_for_positions(high - span, high, tolerance=tolerance)
    if len(forward) == 1 and not reverse:
        return forward[0]
    if len(reverse) == 1 and not forward:
        return reverse[0]
    if len(forward) == 1 and forward == reverse:
        return forward[0]
    return None


def identify_subfragment(
    primers: Sequence[str],
    *,
    tolerance: int = DEFAULT_TOLERANCE,
    max_span: int | None = None,
    allow_single: bool = False,
    read_length: int | None = None,
) -> str | None:
    """V-region label implied by a primer pair, for example 'V4' or 'V3-V4'.

    Returns None when fewer than two primers resolve to coordinates, when the
    spanned interval covers no defined V-region, or when `max_span` is given and
    the spanned interval is longer than it. `max_span` guards against pairing two
    incidental hits whose span could not fit inside the sequenced fragment.
    """
    resolved = [bounds for bounds in (primer_position(name) for name in primers) if bounds]
    if len(resolved) < 2:
        # One anchored primer and a read length still bound the amplicon, more weakly than a
        # pair. Used only when the caller opts in, and the evidence says so.
        if allow_single and len(resolved) == 1 and read_length:
            return _single_primer_region(resolved[0], int(read_length), tolerance)
        return None

    # Vote over every primer pair that fits inside the fragment, rather than taking min..max
    # over all of them. A run usually carries a few incidental primer hits far from the real
    # pair, and a global min..max span is then rejected by `max_span`, so the region came back
    # unknown even though the real pair was right there. The region a majority of plausible
    # pairs agree on wins; a tie goes to the narrower span, then the label.
    votes: dict[str, int] = {}
    spans: dict[str, int] = {}
    for index, first in enumerate(resolved):
        for second in resolved[index + 1 :]:
            low = min(first[0], second[0])
            high = max(first[1], second[1])
            span = high - low
            if max_span is not None and span > max_span:
                continue
            regions = region_for_positions(low, high, tolerance=tolerance)
            if not regions:
                continue
            # Collapse a contiguous span to the conventional label (for example V3-V4).
            label = regions[0] if len(regions) == 1 else f"{regions[0]}-{regions[-1]}"
            votes[label] = votes.get(label, 0) + 1
            spans[label] = min(spans.get(label, span), span)
    if votes:
        return max(votes, key=lambda label: (votes[label], -spans[label], label))
    # No pair fits, but a cluster of primers at one end (or a single one) plus the read length
    # still bounds the region. Used only when the caller opted in.
    if allow_single and read_length and resolved:
        low = min(bounds[0] for bounds in resolved)
        high = max(bounds[1] for bounds in resolved)
        span = int(read_length)
        direction = primer_direction(primers)
        if direction == "forward":
            regions = region_for_positions(low, low + span, tolerance=tolerance)
        elif direction == "reverse":
            regions = region_for_positions(high - span, high, tolerance=tolerance)
        else:
            return _single_primer_region((low, high), span, tolerance)
        if len(regions) == 1:
            return regions[0]
        return f"{regions[0]}-{regions[-1]}" if regions else None
    return None


def expected_amplicon(region: str) -> tuple[int, int] | None:
    """Expected amplicon length range for a region label."""
    return EXPECTED_AMPLICON.get(region)


def amplicon_length_ok(region: str, length: int, *, slack: int = 50) -> bool:
    """Whether an observed amplicon length is plausible for the region."""
    bounds = expected_amplicon(region)
    if bounds is None:
        return False
    low, high = bounds
    return (low - slack) <= length <= (high + slack)


def is_full_length(length: int, *, tolerance: int = 50) -> bool:
    """Whether a sequence spans close to the full 16S gene."""
    return (
        (FULL_16S[1] - FULL_16S[0] - tolerance) <= length <= (FULL_16S[1] - FULL_16S[0] + tolerance)
    )
