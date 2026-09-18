"""Non-16S markers named in a run's own archive text.

A study's record sometimes says which marker it sequenced, and sometimes that is not 16S.
PRJNA188932 carries 12 chitinase amplicons beside 14 16S ones (11,084 of 79,808 reads), all
of them `library_strategy=AMPLICON`, so the strategy filter cannot separate them and the
region call has no region to give them. The text can separate them when it names the marker;
the reads have to when it does not.

Deliberately conservative: bare "its" is an ordinary English word, so only the numbered
spacers and the spelled-out name count. A marker named beside the words "16S" is not treated
as non-16S, because a 16S survey of chitinolytic communities is still a 16S survey.
"""

from __future__ import annotations

import re

# label -> patterns. Every pattern is anchored on a word boundary or a distinctive stem.
MARKERS: dict[str, tuple[str, ...]] = {
    "chitinase": (r"chitinas",),
    "ITS": (r"\bits[\s\-_]?[12]\b", r"internal transcribed spacer"),
    "18S": (r"\b18s\b",),
    "23S": (r"\b23s\b",),
    "nifH": (r"\bnif[\s\-_]?h\b",),
    "COI": (r"\bcoi\b", r"\bcox1\b", r"cytochrome c oxidase subunit i"),
    "rpoB": (r"\brpo[\s\-_]?b\b",),
    "mcrA": (r"\bmcr[\s\-_]?a\b",),
    "amoA": (r"\bamo[\s\-_]?a\b",),
    "nosZ": (r"\bnos[\s\-_]?z\b",),
    "nirK": (r"\bnir[\s\-_]?[ks]\b",),
    "cbbL": (r"\bcbb[\s\-_]?l\b",),
}

_COMPILED: dict[str, tuple[re.Pattern[str], ...]] = {
    label: tuple(re.compile(pattern, re.IGNORECASE) for pattern in patterns)
    for label, patterns in MARKERS.items()
}

_SIXTEEN_S = re.compile(r"\b16\s?s\b|small subunit|ssu rrna|\brrna gene\b", re.IGNORECASE)


def markers_from_text(text: str | None) -> list[str]:
    """Every non-16S marker the text names, in a stable label order."""
    if not text:
        return []
    return [
        label
        for label, patterns in _COMPILED.items()
        if any(pattern.search(text) for pattern in patterns)
    ]


def non_16s_marker(text: str | None) -> str | None:
    """The first non-16S marker the text names, or None.

    Returns None when the text also says "16S": the run declares 16S, so the marker word is
    describing the community, not the amplicon.
    """
    named = markers_from_text(text)
    if not named:
        return None
    if text and _SIXTEEN_S.search(text):
        return None
    return named[0]
