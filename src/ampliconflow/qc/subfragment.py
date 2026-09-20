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
- A single anchored primer (F or R) plus a read length that fits a region's expected
  amplicon still yields a call, at a lower confidence than a pair (see the confidence
  constants); the length check is what keeps a one-ended call honest.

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

# Direction of the widely used primers the snapshot does not carry, so a single anchored
# end can be turned into a bounded region instead of an ambiguous two-way guess. The
# suffix (F/R) is the convention; it is stated here rather than parsed from the name.
FALLBACK_DIRECTIONS: dict[str, str] = {
    "27F": "forward",
    "341F": "forward",
    "515F": "forward",
    "784F": "forward",
    "B969F": "forward",
    "338R": "reverse",
    "806R": "reverse",
    "1064R": "reverse",
    "BA1406R": "reverse",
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

# How far a primer pair's implied amplicon may sit from the fragment that was actually
# sequenced (the merged read length) and still be that library's pair. Merging trims the
# primers, so the observed length is a little shorter than the primer-to-primer span.
DEFAULT_OBSERVED_SLACK = 60

# Confidence of a subfragment call, by the basis of the call. A primer pair that fits
# inside the fragment is strong evidence; one anchored end plus a read length is weaker,
# and a direction the snapshot does not state is weaker still. The score travels with the
# call so a weaker call is visible rather than hidden behind an unqualified region label.
PAIR_CONFIDENCE = 0.9
SINGLE_PRIMER_CONFIDENCE = 0.6
SINGLE_PRIMER_UNKNOWN_DIRECTION_CONFIDENCE = 0.5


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
    turns a single anchored end into a bounded region instead of an ambiguous guess. Names the
    snapshot does not carry fall back to the stated convention (`FALLBACK_DIRECTIONS`).
    """
    directions: set[str] = set()
    for name in names:
        primer = get_primer(name)
        text = str(getattr(primer, "direction", "") or "").lower() if primer is not None else ""
        if not text:
            text = FALLBACK_DIRECTIONS.get(name.strip().upper(), "")
        if text.startswith("forward"):
            directions.add("forward")
        elif text.startswith("reverse"):
            directions.add("reverse")
    return directions.pop() if len(directions) == 1 else None


def _collapse(regions: Sequence[str]) -> str | None:
    """A contiguous span as its conventional label, for example V3-V4."""
    if not regions:
        return None
    return regions[0] if len(regions) == 1 else f"{regions[0]}-{regions[-1]}"


DEFAULT_LENGTH_SLACK = 50


def _length_fits(region: str, span: int, *, slack: int = DEFAULT_LENGTH_SLACK) -> bool:
    """Whether `span` fits the region's expected amplicon range, when one is defined.

    A region with no expected range cannot be checked, so it is not accepted on length.
    """
    bounds = EXPECTED_AMPLICON.get(region)
    if bounds is None:
        return False
    return (bounds[0] - slack) <= span <= (bounds[1] + slack)


def _regions_span(low: int, high: int, span: int, tolerance: int) -> tuple[str, ...]:
    """Regions inside [low, high] whose expected amplicon length admits `span`."""
    return tuple(
        region
        for region in region_for_positions(low, high, tolerance=tolerance)
        if _length_fits(region, span)
    )


def _coordinates(label: str) -> tuple[int, int] | None:
    """E. coli coordinates of a label, a region or a contiguous pair of them."""
    parts = label.split("-")
    if len(parts) == 1:
        bounds = V_REGIONS.get(parts[0])
        return bounds
    if len(parts) == 2:
        first, second = V_REGIONS.get(parts[0]), V_REGIONS.get(parts[1])
        if first and second:
            return (min(first[0], second[0]), max(first[1], second[1]))
    return None


def _region_from_one_window(
    window_low: int, window_high: int, span: int, tolerance: int, slack: int
) -> str | None:
    """The label a one-ended read covers, when that label is a fragment the read fits.

    A one-ended read covers part of its fragment, so the label is the region (or the
    contiguous pair) the window covers, and it is accepted only when the window sits inside
    that fragment's coordinates and the read length is consistent with its expected amplicon.
    Judging each region on its own rejected a real V3-V4 library: a 341F read of 460 bases
    covers V3 and V4, and neither region alone admits 460 bases, only the pair does. The
    result is the same label the primer pair gives, so one-ended and paired runs of one
    method land in the same cohort instead of splitting on how much of the fragment was read.
    """
    covered = region_for_positions(window_low, window_high, tolerance=tolerance)
    label = _collapse(covered)
    if not label:
        return None
    amplicon = EXPECTED_AMPLICON.get(label)
    if amplicon is None:
        return None
    # The read length is the check that keeps this honest: a fragment the read length cannot
    # belong to is not this library's fragment. The region sketch's own coordinates cannot be
    # used here, because the primer sits outside the region it amplifies (515F at 515, V4
    # sketched at 576-682), so a read that starts at its primer always begins "before" its region.
    if not (amplicon[0] - slack <= span <= amplicon[1] + slack):
        return None
    return label


def _region_from_one_end(
    bounds: tuple[int, int], span: int, tolerance: int, direction: str | None
) -> tuple[str | None, float]:
    """The region one anchored end and a read length imply, with its confidence.

    A known direction picks the end; an unknown one is accepted only when exactly one end
    yields regions (or both agree), so an unstated direction is never a coin flip. A region
    is kept only when the read covers it and its expected amplicon admits the read length,
    which is what makes a one-ended call honest. Returns `(None, 0.0)` when nothing resolves.
    """
    low, high = bounds
    slack = DEFAULT_LENGTH_SLACK
    forward = _region_from_one_window(low, low + span, span, tolerance, slack)
    reverse = _region_from_one_window(high - span, high, span, tolerance, slack)
    # A stated direction is evidence about the read, not a hint: a forward primer's read
    # extends forward, so when that end does not resolve, the other end is not the answer.
    # Falling through to it called a 150 bp 515F read "V3" off the reverse window.
    if direction == "forward":
        return (forward, SINGLE_PRIMER_CONFIDENCE) if forward else (None, 0.0)
    if direction == "reverse":
        return (reverse, SINGLE_PRIMER_CONFIDENCE) if reverse else (None, 0.0)
    if forward and not reverse:
        return forward, SINGLE_PRIMER_UNKNOWN_DIRECTION_CONFIDENCE
    if reverse and not forward:
        return reverse, SINGLE_PRIMER_UNKNOWN_DIRECTION_CONFIDENCE
    if forward and forward == reverse:
        return forward, SINGLE_PRIMER_UNKNOWN_DIRECTION_CONFIDENCE
    return None, 0.0


def identify_subfragment_scored(
    primers: Sequence[str],
    *,
    tolerance: int = DEFAULT_TOLERANCE,
    max_span: int | None = None,
    allow_single: bool = False,
    read_length: int | None = None,
    observed_length: int | None = None,
    observed_slack: int = DEFAULT_OBSERVED_SLACK,
) -> tuple[str | None, float]:
    """V-region label and a confidence for it, from a primer set.

    A pair that fits inside the fragment is the strong basis (`PAIR_CONFIDENCE`). One
    anchored end plus a read length is weaker and opt-in (`allow_single`): a known
    direction is `SINGLE_PRIMER_CONFIDENCE`, an unstated one is lower still. Returns
    `(None, 0.0)` when nothing resolves. `max_span` guards against pairing two incidental
    hits whose span could not fit inside the sequenced fragment.

    `observed_length` is the fragment that was actually sequenced (the merged read length).
    A pair whose span is nowhere near it is not this library's pair, however plausible it
    looks: measured on the Lawrencium run, a forward primer and a conserved-site reverse
    primer voted "V3" over the real "V3-V4" pair simply because its span was narrower.
    """
    resolved = [bounds for bounds in (primer_position(name) for name in primers) if bounds]
    direction = primer_direction(primers)
    if len(resolved) < 2:
        if allow_single and len(resolved) == 1 and read_length:
            return _region_from_one_end(resolved[0], int(read_length), tolerance, direction)
        return None, 0.0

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
            if observed_length is not None and abs(span - observed_length) > observed_slack:
                # the fragment that was sequenced says this pair is not the library's pair
                continue
            regions = region_for_positions(low, high, tolerance=tolerance)
            if not regions:
                continue
            label = _collapse(regions)
            if label is None:
                continue
            votes[label] = votes.get(label, 0) + 1
            spans[label] = min(spans.get(label, span), span)
    if votes:
        best = max(votes, key=lambda label: (votes[label], -spans[label], label))
        return best, PAIR_CONFIDENCE

    # No pair fits. One anchored end (or a cluster at one end) plus the read length still
    # bounds the region. Used only when the caller opted in, and the length must fit.
    if allow_single and read_length and resolved:
        low = min(bounds[0] for bounds in resolved)
        high = max(bounds[1] for bounds in resolved)
        return _region_from_one_end((low, high), int(read_length), tolerance, direction)
    return None, 0.0


def identify_subfragment(
    primers: Sequence[str],
    *,
    tolerance: int = DEFAULT_TOLERANCE,
    max_span: int | None = None,
    allow_single: bool = False,
    read_length: int | None = None,
) -> str | None:
    """V-region label implied by a primer set, for example 'V4' or 'V3-V4'.

    Returns None when fewer than two primers resolve to coordinates, when the spanned
    interval covers no defined V-region, or when `max_span` is given and the spanned
    interval is longer than it. A single primer is used only when `allow_single` is set
    and `read_length` fits the region's expected amplicon. Use
    `identify_subfragment_scored` when the confidence of the call matters.
    """
    label, _ = identify_subfragment_scored(
        primers,
        tolerance=tolerance,
        max_span=max_span,
        allow_single=allow_single,
        read_length=read_length,
    )
    return label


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
