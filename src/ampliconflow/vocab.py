"""A MIxS-lite controlled vocabulary for the sample environment (docs/metadata-plan.md).

MIxS names the environment with ENVO terms, but ENA carries free text. This maps a sample's
text to an ENVO term only when it is recognisable, and leaves everything else `unknown`: a wrong
environment label is worse than a missing one, and a value a query compares has to mean the same
thing in every study.

The labels were resolved against EBI OLS (`ontology=envo`, exact label match) on 2026-09-16, and
every IRI is kept beside its term so a consumer can follow it. A match is, in order: the exact
label, an alias from the table, or the longest whole-word phrase in the text. If two terms tie
for longest, the text is ambiguous and stays unknown; nothing is inferred from a substring
("airway" is not `air`).
"""

from __future__ import annotations

import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Term:
    """A controlled environment term and the ENVO IRI it was resolved to."""

    label: str
    iri: str

    @property
    def curie(self) -> str:
        """The compact id, e.g. ``ENVO:00001998``."""
        return self.iri.rsplit("/", 1)[-1].replace("_", ":", 1)


def _term(label: str, iri: str) -> Term:
    return Term(label, iri)


# label -> Term. Every IRI was returned by EBI OLS for that exact label on 2026-09-16
# (tests/test_vocab.py asserts they are ENVO and that every alias resolves).
TERMS: dict[str, Term] = {
    term.label: term
    for term in (
        _term("soil", "http://purl.obolibrary.org/obo/ENVO_00001998"),
        _term("forest soil", "http://purl.obolibrary.org/obo/ENVO_00002261"),
        _term("agricultural soil", "http://purl.obolibrary.org/obo/ENVO_00002259"),
        _term("sediment", "http://purl.obolibrary.org/obo/ENVO_00002007"),
        _term("marine sediment", "http://purl.obolibrary.org/obo/ENVO_03000033"),
        _term("lake sediment", "http://purl.obolibrary.org/obo/ENVO_00000546"),
        _term("mud", "http://purl.obolibrary.org/obo/ENVO_01000001"),
        _term("sand", "http://purl.obolibrary.org/obo/ENVO_01000017"),
        _term("rock", "http://purl.obolibrary.org/obo/ENVO_00001995"),
        _term("fresh water", "http://purl.obolibrary.org/obo/ENVO_00002011"),
        _term("sea water", "http://purl.obolibrary.org/obo/ENVO_00002149"),
        _term("drinking water", "http://purl.obolibrary.org/obo/ENVO_00003064"),
        _term("groundwater", "http://purl.obolibrary.org/obo/ENVO_01001004"),
        _term("lake", "http://purl.obolibrary.org/obo/ENVO_00000020"),
        _term("river", "http://purl.obolibrary.org/obo/ENVO_00000022"),
        _term("estuary", "http://purl.obolibrary.org/obo/ENVO_00000045"),
        _term("ocean", "http://purl.obolibrary.org/obo/ENVO_00000015"),
        _term("spring", "http://purl.obolibrary.org/obo/ENVO_00000027"),
        _term("hot spring", "http://purl.obolibrary.org/obo/ENVO_00000051"),
        _term("hydrothermal vent", "http://purl.obolibrary.org/obo/ENVO_00000215"),
        _term("glacier", "http://purl.obolibrary.org/obo/ENVO_00000133"),
        _term("snow", "http://purl.obolibrary.org/obo/ENVO_01000406"),
        _term("permafrost", "http://purl.obolibrary.org/obo/ENVO_00000134"),
        _term("desert", "http://purl.obolibrary.org/obo/ENVO_01001357"),
        _term("cave", "http://purl.obolibrary.org/obo/ENVO_00000067"),
        _term("air", "http://purl.obolibrary.org/obo/ENVO_00002005"),
        _term("biofilm", "http://purl.obolibrary.org/obo/ENVO_00002034"),
        _term("compost", "http://purl.obolibrary.org/obo/ENVO_00002170"),
        _term("manure", "http://purl.obolibrary.org/obo/ENVO_03501300"),
        _term("activated sludge", "http://purl.obolibrary.org/obo/ENVO_00002046"),
        _term("terrestrial biome", "http://purl.obolibrary.org/obo/ENVO_00000446"),
        _term("freshwater biome", "http://purl.obolibrary.org/obo/ENVO_00000873"),
        _term("marine biome", "http://purl.obolibrary.org/obo/ENVO_00000447"),
        _term("anthropogenic terrestrial biome", "http://purl.obolibrary.org/obo/ENVO_01000219"),
        _term("plant-associated environment", "http://purl.obolibrary.org/obo/ENVO_01001001"),
        _term("animal-associated environment", "http://purl.obolibrary.org/obo/ENVO_01001002"),
    )
}

# Spellings the archives actually use -> a label above. Host-associated text maps to the ENVO
# parent (it is an animal-associated environment); which tissue is not guessed from the word.
ALIASES: dict[str, str] = {
    "seawater": "sea water",
    "sea-water": "sea water",
    "marine water": "sea water",
    "salt water": "sea water",
    "freshwater": "fresh water",
    "fresh-water": "fresh water",
    "hot springs": "hot spring",
    "mangrove sediment": "sediment",
    "estuarine sediment": "sediment",
    "river sediment": "sediment",
    "stream sediment": "sediment",
    "gut": "animal-associated environment",
    "guts": "animal-associated environment",
    "feces": "animal-associated environment",
    "faeces": "animal-associated environment",
    "stool": "animal-associated environment",
    "skin": "animal-associated environment",
    "oral cavity": "animal-associated environment",
    "leaf": "plant-associated environment",
    "root": "plant-associated environment",
    "plant": "plant-associated environment",
}

_SPLIT = re.compile(r"[^0-9a-z]+")


def _norm(text: object) -> str:
    """Lowercase, collapse punctuation and whitespace, so 'Sea  Water' is 'sea water'."""
    return " ".join(_SPLIT.split(str(text).lower())).strip()


def canonical(text: object) -> Term | None:
    """The controlled term a piece of text is, or None when it is not recognisable.

    Exact label, then an alias, then the longest whole-word phrase. A tie between two terms of
    the same length is ambiguous and returns None.
    """
    key = _norm(text)
    if not key:
        return None
    if key in TERMS:
        return TERMS[key]
    if key in ALIASES:
        return TERMS[ALIASES[key]]
    hits = [
        label for label in TERMS if re.search(rf"(?<![0-9a-z]){re.escape(label)}(?![0-9a-z])", key)
    ]
    if not hits:
        return None
    longest = max(len(label) for label in hits)
    winners = [label for label in hits if len(label) == longest]
    return TERMS[winners[0]] if len(winners) == 1 else None


def match(*texts: object) -> Term | None:
    """The first of `texts` that is recognisable, so a caller can offer several candidates."""
    for text in texts:
        found = canonical(text)
        if found is not None:
            return found
    return None
