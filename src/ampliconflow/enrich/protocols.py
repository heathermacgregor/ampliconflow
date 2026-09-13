"""What a paper says about how the data was made: kit, polymerase, platform, primers, and
where the samples were taken.

Only what the text states is taken, and every value carries provenance: the source
(`publication`), when it was fetched, which URL answered, and the sha256 of the payload it
was read from. Nothing is inferred from a name similarity; a kit that is not named stays
absent. This is the half of the enrichment the metadata plan calls publication-first
(docs/metadata-plan.md: primers "from reads, then publication, then archive metadata").

Coordinates are read as latitude/longitude pairs, in the decimal and the degrees-minutes
forms papers actually print, and are used as a study-level fallback when the archive
carries none (the release then records `geo_source: publication`).

Origin: the legacy tree's `protocol_extractor.py` and `protocol_citation_db.py`
(see PROVENANCE.md); rewritten compact, with the provenance the package requires.
"""

from __future__ import annotations

import hashlib
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from typing import Any

from pydantic import BaseModel

from ..metadata import PUBLICATION, Field, Provenance
from ..qc import primer_data

# Named things a paper prints. A value is taken only when its name is present verbatim.
KITS: dict[str, str] = {
    "extraction_kit": (
        r"dneasy\s+powersoil|powersoil\s+dna\s+isolation|powerlyzer\s+powersoil|"
        r"fastdna\s+spin|zymobiomics|nucleospin|magattract|"
        r"qiagen\s+dneasy|mobio\s+powersoil|purelink|wizard\s+genomic"
    ),
}
POLYMERASES: dict[str, str] = {
    "polymerase": r"kapa\s+hifi|phusion|q5\s+(?:high-fidelity|polymerase)|platinum\s+taq|accuprime|"
    r"hotstar\s+taq|taq\s+polymerase|proofreading",
}
PLATFORMS: dict[str, str] = {
    "platform": r"miseq|hiseq|novaseq|nextseq|ion\s+torrent|pacbio|minion|genome\s+analyzer|454",
}
REGION = re.compile(r"\b(V[1-9])\s*[-–]\s*(V[1-9])\b|\b(V[1-9])\b", re.IGNORECASE)
CYCLES = re.compile(r"\b(\d{2})\s*(?:pcr\s+)?cycles?\b", re.IGNORECASE)
LATLON_SECONDS = re.compile(
    r"(?P<latd>\d{1,3})\s*[\u00b0\u00ba]\s*"
    r"(?:(?P<latm>\d{1,2})\s*['\u2032\u2019]\s*)?"
    r"(?:(?P<lats>\d{1,2}(?:\.\d+)?)\s*[\"\u2033\u201d]\s*)?"
    r"(?P<lath>[NS])\s*[,;]?\s*"
    r"(?P<lond>\d{1,3})\s*[\u00b0\u00ba]\s*"
    r"(?:(?P<lonm>\d{1,2})\s*['\u2032\u2019]\s*)?"
    r"(?:(?P<lons>\d{1,2}(?:\.\d+)?)\s*[\"\u2033\u201d]\s*)?"
    r"(?P<lonh>[EW])",
    re.IGNORECASE,
)
LATLON_DMS = re.compile(
    r"(\d{1,3}(?:\.\d+)?)\s*°?\s*([NS])\s*[,;\s]+(\d{1,3}(?:\.\d+)?)\s*°?\s*([EW])",
    re.IGNORECASE,
)
LATLON_DECIMAL = re.compile(
    r"lat(?:itude)?\s*[:=]?\s*(-?\d{1,3}(?:\.\d+)?)\D{1,12}?lon(?:gitude)?\s*[:=]?\s*(-?\d{1,3}(?:\.\d+)?)",
    re.IGNORECASE,
)


# JATS section headings that mean "this is the methods". A paper that uses no sec-type
# still gets read: the heading is what we have.
METHOD_TYPES = ("methods", "materials", "materials|methods", "method")
METHOD_TITLES = re.compile(
    r"method|material|protocol|sampl|study site|site description|experimental design|"
    r"dna extraction|sequencing|library prep",
    re.IGNORECASE,
)
ABSTRACT_TYPES = ("abstract", "summary")


def methods_from_jats(xml: str) -> str:
    """The methods text of a JATS article, or "" when the article has none.

    Prefers sections the publisher typed (`sec-type="methods"`), then sections whose
    heading reads like methods. References, results and discussion are left out: a kit
    named in a reference is not this study's kit.
    """
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return ""

    def local(tag: str) -> str:
        return tag.rsplit("}", 1)[-1].lower()

    def text_of(element: ET.Element) -> str:
        return re.sub(r"\s+", " ", "".join(element.itertext())).strip()

    typed: list[str] = []
    titled: list[str] = []
    for section in root.iter():
        if local(section.tag) != "sec":
            continue
        kind = (section.get("sec-type") or "").lower().replace(" ", "")
        body = text_of(section)
        if not body:
            continue
        if kind in METHOD_TYPES:
            typed.append(body)
            continue
        title = ""
        for child in section:
            if local(child.tag) == "title":
                title = text_of(child)
                break
        if title and METHOD_TITLES.search(title):
            titled.append(body)
    if typed:
        return " ".join(typed)
    if titled:
        return " ".join(titled)
    return ""


class Coordinate(BaseModel):
    """A latitude/longitude pair the paper prints, with the text it came from."""

    latitude: float
    longitude: float
    snippet: str


@dataclass(frozen=True)
class _Match:
    value: Any
    snippet: str


def _clean(text: str) -> str:
    return re.sub(r"\s+", " ", text or "")


def _find(pattern: str, text: str) -> _Match | None:
    match = re.search(pattern, text, re.IGNORECASE)
    if match is None:
        return None
    start = max(0, match.start() - 30)
    return _Match(match.group(0).strip(), text[start : match.end() + 30].strip())


def _region(text: str) -> _Match | None:
    match = REGION.search(text)
    if match is None:
        return None
    if match.group(1) and match.group(2):
        value = f"{match.group(1).upper()}-{match.group(2).upper()}"
    else:
        value = match.group(3).upper()
    start = max(0, match.start() - 30)
    return _Match(value, text[start : match.end() + 30].strip())


def _spellings(name: str) -> set[str]:
    """The ways a text may print a primer name, from the name itself.

    Two conventions, both mechanical rather than guessed:

    - direction may come first (``R806`` for the snapshot's ``806R``);
    - a leading universality marker may be dropped (``U515F`` is printed ``515F``), which is
      how the 515F the papers use appears in the snapshot.

    Nothing else is derived: a name the snapshot does not carry in any of these forms is not
    matched, because mapping one primer name to another primer's sequence would be invention.
    """
    spellings = {name.lower()}
    stripped = name[1:].lower() if len(name) > 1 and name[0] in "Uu" else None
    if stripped and stripped[0].isdigit():
        spellings.add(stripped)  # U515F -> 515f
    for candidate in (name, stripped):
        if not candidate or len(candidate) < 2 or candidate[-1] not in "FRfr":
            continue
        head, tail = candidate[:-1], candidate[-1]
        if head.rstrip("-").isdigit():
            spellings.add((tail + head).lower())  # 806R -> r806
    return spellings


def _primers(text: str) -> _Match | None:
    """Primer names the text prints, matched against the packaged primer snapshot."""
    lowered = text.lower()
    found: list[str] = []
    for name in primer_data.by_name():
        if len(name) < 3:
            continue  # two-letter names are noise in prose
        if any(
            re.search(rf"(?<![a-z0-9]){re.escape(spelling)}(?![a-z0-9])", lowered)
            for spelling in _spellings(name)
        ):
            found.append(name)
    if not found:
        return None
    return _Match(sorted(set(found)), ", ".join(sorted(set(found))))


def extract_protocol(
    text: str,
    *,
    source_url: str | None = None,
    retrieved_at: str | None = None,
) -> dict[str, Field]:
    """The protocol fields a paper's text supports, each with provenance."""
    cleaned = _clean(text)
    if not cleaned:
        return {}
    payload_hash = hashlib.sha256(cleaned.encode("utf-8")).hexdigest()

    matches: dict[str, _Match | None] = {
        **{name: _find(pattern, cleaned) for name, pattern in KITS.items()},
        **{name: _find(pattern, cleaned) for name, pattern in POLYMERASES.items()},
        **{name: _find(pattern, cleaned) for name, pattern in PLATFORMS.items()},
        "subfragment": _region(cleaned),
        "primers": _primers(cleaned),
    }
    cycles = CYCLES.search(cleaned)
    if cycles is not None:
        matches["pcr_cycles"] = _Match(int(cycles.group(1)), cycles.group(0))

    fields: dict[str, Field] = {}
    for name, match in matches.items():
        if match is None:
            continue
        fields[name] = Field(
            name,
            match.value,
            Provenance(PUBLICATION, retrieved_at, payload_hash, source_url),
        )
    return fields


def extract_coordinates(text: str) -> list[Coordinate]:
    """Every latitude/longitude pair the text prints, in the order it prints them."""
    cleaned = _clean(text)
    found: list[Coordinate] = []
    seen: set[tuple[float, float]] = set()

    def add(latitude: float, longitude: float, snippet: str) -> None:
        key = (round(latitude, 4), round(longitude, 4))
        if key in seen or not (-90 <= latitude <= 90) or not (-180 <= longitude <= 180):
            return
        seen.add(key)
        found.append(Coordinate(latitude=latitude, longitude=longitude, snippet=snippet))

    def decimal(degrees: str, minutes: str | None, seconds: str | None, hemi: str) -> float:
        value = float(degrees)
        if minutes:
            value += float(minutes) / 60
        if seconds:
            value += float(seconds) / 3600
        return value * (-1 if hemi.upper() in ("S", "W") else 1)

    for match in LATLON_SECONDS.finditer(cleaned):
        add(
            decimal(match["latd"], match["latm"], match["lats"], match["lath"]),
            decimal(match["lond"], match["lonm"], match["lons"], match["lonh"]),
            match.group(0),
        )
    for match in LATLON_DMS.finditer(cleaned):
        latitude = float(match.group(1)) * (-1 if match.group(2).upper() == "S" else 1)
        longitude = float(match.group(3)) * (-1 if match.group(4).upper() == "W" else 1)
        add(latitude, longitude, match.group(0))
    for match in LATLON_DECIMAL.finditer(cleaned):
        add(float(match.group(1)), float(match.group(2)), match.group(0))
    return found
