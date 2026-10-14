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
from dataclasses import dataclass

from ..errors import ConfigError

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
_SIXTEEN_STRICT = re.compile(r"\b16\s?s\b", re.IGNORECASE)


def markers_from_text(text: str | None) -> list[str]:
    """Every non-16S marker the text names, in a stable label order."""
    if not text:
        return []
    return [
        label
        for label, patterns in _COMPILED.items()
        if any(pattern.search(text) for pattern in patterns)
    ]


def foreign_marker(text: str | None, expected: str = "16S") -> str | None:
    """A marker the text names that is not `expected`, or None.

    So `--marker` decides which runs to drop before the download: a run whose own text names
    a different marker (18S beside a 16S study, chitinase beside 16S) is dropped. Text that
    also names the expected marker is left alone, because the marker word describes the
    community, not the amplicon.
    """
    if not text:
        return None
    named = list(markers_from_text(text))
    if expected == "16S":
        if _SIXTEEN_S.search(text):
            return None
        return named[0] if named else None
    if _SIXTEEN_STRICT.search(text) and "16S" not in named:
        named.append("16S")
    if expected in named:
        return None
    return named[0] if named else None


def non_16s_marker(text: str | None) -> str | None:
    """The first marker the text names that is not 16S, or None (kept for other callers)."""
    return foreign_marker(text, "16S")


# A marker's own rules, so the pipeline stops hard-coding 16S where it decides whether a
# library is usable. `evidence` is the order the caller tries: anchored primers first, then an
# alignment against a reference. `signature` says whether a conserved-motif signature exists
# for the marker in this codebase, which today is only 16S (`qc/identity.py`, E. coli
# numbering); ITS and COI are variable by design and have none, so their call rest on primers
# and a reference. `region_scheme` names how a span is described: E. coli V-regions for 16S,
# spacer spans for ITS, nothing nameable for COI and the functional genes. `reference` is the
# key in `refs.taxonomy.KNOWN` the marker's alignment should use, where one is registered.
@dataclass(frozen=True)
class MarkerRules:
    """What the pipeline is allowed to assume about one marker."""

    label: str
    evidence: tuple[str, ...]
    signature: bool
    region_scheme: str
    reference: str | None = None
    # The reference the taxonomy stage classifies against, where one exists.
    taxonomy_ref: str | None = None


RULES: dict[str, MarkerRules] = {
    "16S": MarkerRules(
        "16S",
        ("primer", "alignment", "signature"),
        True,
        "ecoli-vregion",
        "gsr-full",
        taxonomy_ref="silva",
    ),
    "ITS": MarkerRules(
        "ITS", ("primer", "alignment"), False, "its-spacer", reference="unite",
        taxonomy_ref="unite",
    ),
    "18S": MarkerRules("18S", ("primer", "alignment"), False, "ssu-vregion", taxonomy_ref="silva"),
    "23S": MarkerRules("23S", ("primer", "alignment"), False, "lsu-vregion"),
    "COI": MarkerRules("COI", ("primer", "alignment"), False, "none"),
    "chitinase": MarkerRules("chitinase", ("primer", "alignment"), False, "none"),
    "nifH": MarkerRules(
        "nifH", ("primer", "alignment"), False, "none", reference="nifh",
        taxonomy_ref="nifh",
    ),
    "rpoB": MarkerRules("rpoB", ("primer", "alignment"), False, "none"),
    "mcrA": MarkerRules(
        "mcrA", ("primer", "alignment"), False, "none", reference="mcra",
        taxonomy_ref="mcra",
    ),
    "amoA": MarkerRules(
        "amoA", ("primer", "alignment"), False, "none", reference="amoa",
        taxonomy_ref="amoa",
    ),
    "nosZ": MarkerRules(
        "nosZ", ("primer", "alignment"), False, "none", reference="nosz",
        taxonomy_ref="nosz",
    ),
    "nirK": MarkerRules("nirK", ("primer", "alignment"), False, "none"),
    "cbbL": MarkerRules("cbbL", ("primer", "alignment"), False, "none"),
}


def rules_for(label: str) -> MarkerRules | None:
    """The rules for a marker label, or None when the label is unknown."""
    return RULES.get(label)


def resolve_marker(label: str | None) -> MarkerRules:
    """The rules for a marker label, refusing a label the registry does not carry.

    `rules_for` returns None for an unknown label, which a caller that must name a marker
    (the CLI, the pipeline) cannot use: a silent None would read as "16S". None is the
    default marker.
    """
    if label is None:
        return RULES["16S"]
    rules = rules_for(label)
    if rules is None:
        raise ConfigError(f"unknown marker: {label!r} (registered: {', '.join(sorted(RULES))})")
    return rules
