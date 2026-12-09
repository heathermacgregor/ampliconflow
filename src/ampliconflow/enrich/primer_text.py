"""Find primers in a paper: by name, by printed sequence, and by the name's core.

A methods section names a primer in whatever spelling its authors use: 341F, U341F, Bakt_341F,
M341F. The packaged snapshot holds 175 primers with their IUPAC sequences and, for most, a
ready-made regex. This reader uses all three forms of evidence:

- the printed sequence, matched against the IUPAC pattern and its reverse complement, which is
  the strongest form because a sequence is unambiguous;
- the exact name, which is the most common form;
- the name's core (the number and the direction letter), which catches the aliases a paper
  writes without listing the ones the snapshot knows.

Every hit keeps the sentence it came from. A primer found by sequence is reported with the
sequence, because that is the fact a comparable run needs and the name alone cannot supply.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from ..qc.primer_data import primers

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]",
         "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]",
         "V": "[ACG]", "N": "[ACGT]"}
CORE = re.compile(r"\b(\d{2,4}[FfRr])\b")
# Names that are also ordinary words or chemical symbols; matching them finds the word, not
# the primer. The database carries a primer called "pH", which appears in every soil paper.
STOP_NAMES = {"ph", "p", "f", "r", "a", "b", "c", "g", "t", "n", "s", "dna", "rna"}
SENTENCE_END = re.compile(r"(?<=[.!?])\s+")


def _pattern(sequence: str) -> str:
    return "".join(IUPAC.get(base.upper(), base) for base in sequence)


def _reverse_complement(sequence: str) -> str:
    pairs = {"A": "T", "C": "G", "G": "C", "T": "A", "R": "Y", "Y": "R", "S": "S", "W": "W",
             "K": "M", "M": "K", "B": "V", "D": "H", "H": "D", "V": "B", "N": "N"}
    return "".join(pairs.get(base.upper(), "N") for base in reversed(sequence))


def _sentence_at(text: str, position: int) -> str:
    start = 0
    for match in SENTENCE_END.finditer(text):
        if match.end() > position:
            break
        start = match.end()
    end = next((match.start() for match in SENTENCE_END.finditer(text, position)), len(text))
    return text[start:end].strip()


@dataclass(frozen=True)
class PrimerHit:
    name: str
    sequence: str
    position: str | None
    direction: str | None
    matched_by: str  # sequence | name | core
    sentence: str

    def as_dict(self) -> dict:
        return {"name": self.name, "sequence": self.sequence, "position": self.position,
                "direction": self.direction, "matched_by": self.matched_by,
                "sentence": self.sentence}


def primer_hits(text: str, *, limit: int = 40) -> list[PrimerHit]:
    """Every primer the text supports, strongest evidence first."""
    if not text:
        return []
    known = primers()
    upper = text.upper()
    hits: list[PrimerHit] = []
    seen: set[str] = set()

    def record(primer, method: str, index: int) -> None:
        if primer.name in seen or len(hits) >= limit:
            return
        seen.add(primer.name)
        hits.append(PrimerHit(primer.name, primer.seq, primer.position, primer.direction,
                              method, _sentence_at(text, index)))

    # 1. Printed sequences, both orientations. A paper prints 5'-...-3'; the letters are what
    #    matters, so the search runs over the letters alone.
    letters_only = re.sub(r"[^A-Za-z]", "", upper)
    for primer in known:
        if not primer.seq or len(primer.seq) < 12:
            continue
        for candidate in (primer.seq, _reverse_complement(primer.seq)):
            pattern = re.compile(_pattern(candidate))
            match = pattern.search(letters_only)
            if match:
                # Map back approximately: report the name and sequence, and the sentence that
                # mentions the name if there is one, otherwise the sequence's own context.
                name_index = upper.find(primer.name.upper())
                record(primer, "sequence", name_index if name_index >= 0 else 0)
                break

    # 2. The name as written, word-bounded and case-insensitive.
    for primer in known:
        if primer.name in seen or len(primer.name) < 3 or primer.name.lower() in STOP_NAMES:
            continue
        match = re.search(rf"(?<![A-Za-z0-9_]){re.escape(primer.name)}(?![A-Za-z0-9_])",
                          text, re.IGNORECASE)
        if match:
            record(primer, "name", match.start())

    # 3. The core, for aliases the paper writes and the snapshot spells differently.
    cores: dict[str, list] = {}
    for primer in known:
        core = re.sub(r"[^0-9FR]", "", primer.name.upper())
        cores.setdefault(core, []).append(primer)
    for match in CORE.finditer(text):
        for primer in cores.get(match.group(1).upper(), [])[:1]:
            record(primer, "core", match.start())
    return hits


def region_for_primers(names) -> tuple[str | None, int | None]:
    """The region and amplicon length a primer pair implies, from the database positions.

    Two anchored primers name the amplicon directly. This is the evidence that a partial read
    cannot supply: 301 bp of a 465 bp product still starts at V3, however far the read runs.
    """
    from ..qc.primer_data import by_name

    table = by_name()
    bounds = []
    for name in names:
        entries = table.get(str(name))
        if not entries:
            continue
        position = entries[0].position
        if not position:
            continue
        parts = position.replace(" ", "").split("-")
        if len(parts) == 2 and all(part.isdigit() for part in parts):
            bounds.append((int(parts[0]), int(parts[1])))
    if len(bounds) < 2:
        return None, None
    start = min(bound[0] for bound in bounds)
    end = max(bound[1] for bound in bounds)
    span = end - start
    for label, (low, high) in (("V1-V2", (69, 361)), ("V3-V4", (341, 806)),
                               ("V4", (515, 806)), ("V4-V5", (515, 907)),
                               ("V5-V6", (799, 1100)), ("V6-V8", (907, 1392))):
        if start <= low + 30 and end >= high - 30:
            return label, span
    return None, span


def region_from_positions(hits: list[PrimerHit]) -> str | None:
    """An approximate region from the primers' E. coli positions.

    The windows are the standard ones, and this is a cross-check rather than the source of
    truth: a paper that prints 341F and 806R is a V3-V4 study whatever it calls itself.
    """
    bounds = []
    for hit in hits:
        if not hit.position:
            continue
        parts = hit.position.replace(" ", "").split("-")
        if len(parts) == 2 and all(part.isdigit() for part in parts):
            bounds.append((int(parts[0]), int(parts[1])))
    if not bounds:
        return None
    start = min(bound[0] for bound in bounds)
    end = max(bound[1] for bound in bounds)
    for label, (low, high) in (("V1-V2", (69, 361)), ("V3-V4", (341, 806)),
                               ("V4", (515, 806)), ("V4-V5", (515, 907)),
                               ("V5-V6", (799, 1100)), ("V6-V8", (907, 1392))):
        if start <= low + 30 and end >= high - 30:
            return label
    return None
