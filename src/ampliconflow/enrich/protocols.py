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
    # The optional tail matters: "DNeasy PowerSoil Pro Kit" was being read as "DNeasy PowerSoil"
    # because the pattern stopped at the product family and dropped the variant that identifies it.
    "extraction_kit": (
        r"(?:qiagen\s+|mobio\s+)?dneasy\s+powersoil(?:\s+pro)?(?:\s+(?:dna\s+isolation\s+)?kit)?|"
        r"powersoil\s+dna\s+isolation\s+kit|powerlyzer\s+powersoil|"
        r"fastdna\s+spin\s+kit|zymobiomics|nucleospin|magattract|"
        r"qiagen\s+dneasy|purelink|wizard\s+genomic"
    ),
}
# Methods a paper states that are not a product name. Each is a different kind of decision, so each
# gets its own field rather than being folded into the kit.
EXTRACTION_METHOD: dict[str, str] = {
    "extraction_method": r"bead[- ]?beat(?:ing|er)|phenol[- ]chloroform|column[- ]based\s+extraction",
}
LIBRARY: dict[str, str] = {
    "library_kit": r"nextera\s+xt|truseq|kapa\s+hyper\s*prep|illumina\s+nextera",
}
DENOISER: dict[str, str] = {
    "denoiser": r"dada2|deblur|vsearch|qiime\s*2?|usearch",
}
# Sampling design and the soil properties a paper measures. These are not sequencing method, but they
# decide what the amplicon data can be compared with, so they belong in the same record.
SAMPLING: dict[str, str] = {
    "sampling_depth": (r"between\s+\d{1,3}\s+and\s+\d{1,3}\s*cm"
                       r"|\b\d{1,3}\s*(?:-|–|to)\s*\d{1,3}\s*cm\b"
                       r"|\b\d{1,3}\s*cm\s+(?:depth|deep)\b"),
    "sample_count": r"\bn\s*=\s*\d{1,4}\b|\b\d{1,4}\s+(?:soil\s+)?samples\b",
    "composite": r"composite\s+sample|pooled|mixed\s+thoroughly|homogeni[sz]ed",
    "storage": r"air[- ]dr(?:y|ied)|stored\s+at\s*(?:-?\s*80|4)\s*°?c|refrigerat\w+|freeze[- ]dried",
    "sieving": r"sieved\s*(?:to|through|at)?\s*(?:<\s*)?\d+(?:\.\d+)?\s*mm",
}
MEASUREMENTS: list[tuple[str, str]] = [
    ("pH", r"\bsoil\s+pH\b|\bpH\b"),
    ("electrical conductivity", r"\bEC\b|electrical\s+conductivity|electric\s+conductivity"),
    ("organic carbon", r"organic\s+carbon|organic\s+c\b|org\.?\s*c\b|organic\s+matter|\bSOC\b|\bTOC\b"),
    ("total nitrogen", r"total\s+nitrogen|total\s+n\b|\bTN\b|Kjeldahl"),
    ("CEC", r"cation\s+exchange\s+capacity|\bCEC\b"),
    ("texture", r"\bclay\b|\bsilt\b|\bsand\b|texture"),
    ("water content", r"water\s+content|moisture|gravimetric"),
    ("available phosphorus", r"available\s+phosphorus|Olsen\s+P|\bP2O5\b"),
    ("metals", r"\bAs\b|\bSb\b|\bCd\b|\bPb\b|\bCu\b|\bZn\b|\bNi\b|pseudo[- ]total|aqua\s+regia"),
    ("labile metals", r"labile\s+\(|water-soluble\s+and\s+readily\s+exchangeable|\(NH4\)2SO4|NH4OAc|CaCl2\s+extract"),
    ("enzyme activity", r"enzyme\s+activit|dehydrogenase|\bGLU\b|\bURE\b|\bTPF\b|phosphatase"),
]
# How a measured property was measured, found in the sentence that names it. A value without its
# procedure is not comparable with the same variable measured another way, which is the whole
# comparability argument applied to covariates rather than metals.
MEASUREMENT_METHODS: dict[str,str] = {
    "pH": r"in\s+water|CaCl2|KCl|1:2\.5|1:5|soil[- ]to[- ]solution|pH\s*meter",
    "electrical conductivity": r"1:2\.5|1:5|soil[- ]to[- ]water|dS\s*[·/]?\s*m|µS|EC\s*meter",
    "organic carbon": r"Walkley[- ]Black|dry\s+combustion|dichromate|elemental\s+analyser|CHNS?|LOI|loss\s+on\s+ignition",
    "total nitrogen": r"Kjeldahl|dry\s+combustion|Dumas|elemental\s+analyser|CHNS?",
    "CEC": r"ammonium\s+acetate|cobaltihexammine|BaCl2|sum\s+of\s+exchangeable",
    "texture": r"hydrometer|sedimentation|pipette\s+method|laser\s+diffraction|Bouyoucos",
    "water content": r"gravimetric|105\s*°?C|oven[- ]dr(?:y|ied)",
    "available phosphorus": r"Olsen|Bray|Mehlich|resin",
    # The reagent and the instrument are both part of how a metal value was obtained, so both are
    # collected: "reverse aqua regia, ICP-OES" says far more than "pseudo-total".
    "labile metals": r"\(NH4\)2SO4|NH4OAc|CaCl2|Wenzel",
    "metals": r"reverse\s+aqua\s+regia|aqua\s+regia|HNO3|HF\b|ICP[- ]MS|ICP[- ]OES|AAS|XRF|pseudo[- ]total",
    "enzyme activity": r"TPF|p-?nitrophenol|PNP|colorimetric|substrate\s+induced",
}
# The experiment itself: without it a reader cannot tell whether the release is a field survey or a
# six-month mesocosm, which changes what the amplicon data can mean.
EXPERIMENT: dict[str, str] = {
    "mesocosm_count": r"\b\d{1,3}\s+(?:mesocosms?|microcosms?|plots?)\b",
    "replicates": r"(?:two|three|four|five|six|\d)\s+replicates?|replicated\s+(?:two|three|four|five|six|\d)\s+times",
    "treatments": r"\b(?:two|three|four|five|six|seven|eight|nine|ten|\d{1,2})\s+treatments?\b",
    "storage": r"(?:air[- ]dried[^.]{0,60}|oven[- ]dried[^.]{0,40}|freeze[- ]dried[^.]{0,30}|frozen in liquid nitrogen[^.]{0,80}|kept at\s*(?:[-−]\s*80|[-−]\s*20)\s*°?C[^.]{0,40}|stored at\s*[-−]?\s*\d{1,2}\s*°?C[^.]{0,30}|preserved in\s*(?:2%\s*)?(?:formalin|ethanol|RNAlater)[^.]{0,30})",
    "library_kit": r"\b(?:Nextera XT|Nextera|TruSeq|KAPA HiFi|AccuPrime|Q5|Phusion)\b[^.]{0,40}",
    "reference_db": r"\b(?:SILVA|Greengenes|GTDB|UNITE|RDP)\s*(?:v|version)?\s*\d{2,3}(?:\.\d+)?",
    "classifier": r"\b(?:UCLUST|BLAST|RDP classifier|dada2 assignTaxonomy|QIIME2?\s*nb|naive Bayes|vsearch)\b",
    "confidence": r"confidence (?:threshold|level)?\s*of\s*\d{2}\s*%|minimum confidence threshold of\s*\d{2}\s*%",
    "target_gene": r"(?-i:\b(?:16S(?: rRNA)?(?: gene)?(?: V\d)?|18S(?: rRNA)?|ITS[12]?|rpoB|nifH|amoA|nosZ|pmoA)\b)",
    "pcr_conditions": r"(?:PCR|amplification)[^.]{0,120}(?:°C|cycles?)[^.]{0,80}",
    "platform_model": r"\b(?:Illumina\s+)?(?:MiSeq|HiSeq\s*\d*|NextSeq\s*\d*|NovaSeq\s*\d*|iSeq\s*\d*|PacBio\s+\w+|Sequel\s*\w*|MinION|Ion Torrent\s*\w*)\b",
    "sequencing_facility": r"(?:sequenced|sequencing was performed|library preparation and sequencing)[^.]{0,40}(?:at|by)\s+(?:the\s+)?(?:[A-Z][\w&.-]*\s){1,4}(?:University|Institute|Center|Centre|Laboratory|Lab|Hospital|Company|GmbH|Inc)",
    "read_config": r"(?:paired[- ]end|single[- ]end)[^.]{0,50}|\b2\s*[×x]\s*\d{2,3}\s*bp\b",
    "basecaller": r"\b(?:MiSeq Reporter|RTA\s*\d?\.?\d*|bcl2fastq\s*\d?\.?\d*|BaseSpace|Dorado|Guppy\s*\d?\.?\d*)\b",
    "replication": r"(?:three|four|five|six|seven|eight|nine|ten|\d{1,2})\s+(?:replicate|independent)\s+(?:plots?|samples?|mesocosms?|replicates?)",
    "incubation_duration": r"incubated\s+for\s+(?:a\s+total\s+)?(?:\d+|one|two|three|four|five|six)\s+months?"
                           r"|\b\d{1,2}\s+months?\s+of\s+incubation",
    "incubation_temperature": r"(?:room\s+temperature|kept\s+at|maintained\s+at)\s*\(?(\d{1,2})\s*°?C",
    "humidity": r"humidity\s*\(?(\d{1,3})\s*%|(\d{1,3})\s*%\s+(?:of\s+)?(?:WHC|water\s+holding)",
    "sampling_timepoints": r"after\s+\d+(?:\s*,\s*\d+)*(?:\s*,?\s*and\s+\d+)?\s*months?",
}
CLIMATE: dict[str, str] = {
    "mean_annual_temperature": r"average\s+annual\s+temperature\s+of\s+(?:around\s+)?\d{1,2}(?:\.\d+)?\s*°?C",
    "annual_precipitation": r"\d{1,4}\s*mm\s+(?:annual\s+)?precipitation|annual\s+precipitation\s+of\s+\d{1,4}\s*mm",
}
READ_LENGTH: dict[str, str] = {
    "read_length": r"2\s*[×x]\s*\d{2,3}\s*bp|\d{2,3}\s*bp\s+paired",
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
    r"(?P<lath>[NS])\s*(?:[,;]|[-\u2013\u2014]|and)?\s*"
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


AVAILABILITY_TITLE = re.compile(
    r"data availability|availability of data|data and code|code availability|accession",
    re.IGNORECASE,
)


def _plain(element: ET.Element) -> str:
    return re.sub(r"\s+", " ", "".join(element.itertext())).strip()


def article_facts(xml: str) -> ArticleFacts:
    """The methods, captions, tables, links and supplement pointers of a JATS article.

    Only what the XML holds is returned. Tables are kept as printed (label, caption,
    columns, rows) because a site or sample table is often the sample metadata a paper
    never put in ENA; captions are kept separately from the methods so a caller can tell
    which text a value came from. Anything the article points at but this reader does not
    fetch is named in `unread`.
    """
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return ArticleFacts()

    def local(tag: str) -> str:
        return tag.rsplit("}", 1)[-1].lower()

    captions: list[str] = []
    tables: list[TableCapture] = []
    links: list[str] = []
    supplements: list[str] = []
    supplement_links: list[str] = []
    availability: str | None = None

    for element in root.iter():
        kind = local(element.tag)
        if kind == "fig":
            for child in element.iter():
                if local(child.tag) == "caption":
                    text = _plain(child)
                    if text:
                        captions.append(text)
        elif kind == "table-wrap":
            tables.append(_table(element, local))
        elif kind == "ext-link":
            href = element.get("{http://www.w3.org/1999/xlink}href") or element.get("href")
            value = (href or _plain(element)).strip()
            if value:
                links.append(value)
        elif kind == "supplementary-material" or kind == "inline-supplementary-material":
            # PMC wraps the file in `inline-supplementary-material` with the href on that
            # element (measured 2026-11-10: spectrum.01543-22-s0001.pdf). Scanning only
            # `supplementary-material` found the caption and lost the file.
            value = _plain(element)
            if value:
                supplements.append(value)
            for attribute, href in (element.attrib or {}).items():
                if local(attribute) == "href" and href and href not in supplement_links:
                    supplement_links.append(href)
        elif kind == "media":
            # A JATS `supplementary-material` often holds only the link text ("Click here for
            # additional data file.") while the file itself is a `media` element elsewhere in
            # the document, so media hrefs are collected wherever they sit (2026-09-19: the
            # in-element scan found none of them and every article read "not fetched").
            for attribute, href in (element.attrib or {}).items():
                if local(attribute) == "href" and href and href not in supplement_links:
                    supplement_links.append(href)

    for section in root.iter():
        if local(section.tag) != "sec":
            continue
        title = ""
        for child in section:
            if local(child.tag) == "title":
                title = _plain(child)
                break
        if title and AVAILABILITY_TITLE.search(title):
            availability = _plain(section)
            break

    facts = ArticleFacts(
        methods=methods_from_jats(xml),
        captions=captions,
        tables=tables,
        links=sorted(set(links)),
        supplements=supplements,
        supplement_links=sorted(dict.fromkeys(supplement_links)),
        data_availability=availability,
    )
    if supplements:
        facts.unread.append(f"supplementary files ({len(supplements)}): not fetched")
    return facts


def _table(element: ET.Element, local) -> TableCapture:
    """One JATS table-wrap as label, caption, columns and rows."""
    label = caption = None
    columns: list[str] = []
    rows: list[list[str]] = []
    for child in element.iter():
        kind = local(child.tag)
        if kind == "label" and label is None:
            label = _plain(child) or None
        elif kind == "caption" and caption is None:
            caption = _plain(child) or None
        elif kind == "tr":
            cells = [_plain(cell) for cell in child if local(cell.tag) in ("th", "td")]
            if not cells:
                continue
            header = any(local(cell.tag) == "th" for cell in child)
            if header and not columns:
                columns = cells
            else:
                rows.append(cells)
    return TableCapture(label=label, caption=caption, columns=columns, rows=rows)


_METHOD_HEADING = re.compile(
    r"(?im)^[\s\d.]*\b(materials?\s+and\s+methods?|methods?|methodology|experimental\s+procedures?)\b.*$"
)
_END_HEADING = re.compile(
    r"(?im)^[\s\d.]*\b(results?|discussion|conclusions?|references|acknowledg\w*|"
    r"data\s+availability|supplementary\s+(?:information|material)|funding|"
    r"author\s+contributions?)\b.*$"
)


def methods_from_text(text: str) -> str:
    """The methods section of a plain-text article (usually a PDF), or "" when none.

    A PDF has no section markup, so the heading is looked for by its words: the first
    methods-like heading opens the section, and the next common heading closes it. When
    there is no closing heading the rest of the text is taken (capped), and when there is no
    opening heading the reader is told "" rather than handed the whole article as methods.
    """
    if not text:
        return ""
    start = _METHOD_HEADING.search(text)
    if not start:
        return ""
    rest = text[start.end() :]
    end = _END_HEADING.search(rest)
    body = rest[: end.start()] if end else rest[:20000]
    return re.sub(r"\s+", " ", body).strip()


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
    source: str = "text"  # methods | caption | abstract


class TableCapture(BaseModel):
    """A table the article itself carries, kept as it is printed."""

    label: str | None = None
    caption: str | None = None
    columns: list[str] = []
    rows: list[list[str]] = []


class ArticleFacts(BaseModel):
    """Everything in the XML we can read mechanically, besides the prose.

    ``unread`` names what the article points at but this reader does not fetch (the
    supplementary files), so a caller can see the gap instead of assuming coverage.
    """

    methods: str = ""
    captions: list[str] = []
    tables: list[TableCapture] = []
    links: list[str] = []
    supplements: list[str] = []
    supplement_links: list[str] = []
    data_availability: str | None = None
    unread: list[str] = []


@dataclass(frozen=True)
class _Match:
    value: Any
    snippet: str


PRIMES = str.maketrans({"\u2032": "'", "\u2033": '"', "\u2019": "'", "\u201d": '"',
                         "\u201c": '"', "\u00a0": " "})


def _clean(text: str) -> str:
    """Collapse whitespace and normalise typographic primes, which papers use for degrees."""
    return re.sub(r"\s+", " ", (text or "").translate(PRIMES))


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
        **{name: _find(pattern, cleaned) for name, pattern in EXTRACTION_METHOD.items()},
        **{name: _find(pattern, cleaned) for name, pattern in LIBRARY.items()},
        **{name: _find(pattern, cleaned) for name, pattern in DENOISER.items()},
        **{name: _find(pattern, cleaned) for name, pattern in READ_LENGTH.items()},
        **{name: _find(pattern, cleaned) for name, pattern in SAMPLING.items()},
        **{name: _find(pattern, cleaned) for name, pattern in EXPERIMENT.items()},
        **{name: _find(pattern, cleaned) for name, pattern in CLIMATE.items()},
        "subfragment": _region(cleaned),
        "primers": _primers(cleaned),
    }

    # The list of measured variables comes from the same sentence scan that finds their methods, so a
    # variable is only listed when a sentence actually reports measuring it. Scanning patterns alone
    # listed "organic carbon" for a paper that measured dissolved organic carbon.
    measured = [item["variable"] for item in measurement_details(cleaned)]
    if measured:
        matches["measured_variables"] = _Match(measured, ", ".join(measured))

    # Two values read better as the number they are about than as the fragment around it.
    for name in ("humidity", "incubation_temperature"):
        match = matches.get(name)
        if match is not None:
            digits = re.search(r"\d{1,3}", str(match.value))
            if digits:
                unit = "%" if name == "humidity" else " °C"
                matches[name] = _Match(f"{digits.group(0)}{unit}", match.snippet)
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
            Provenance(PUBLICATION, retrieved_at, payload_hash, source_url, match.snippet),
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


def measurement_details(text: str) -> list[dict]:
    """Each measured property with the sentence that names it and, if stated, how it was measured.

    The sentence is the unit because a paper writes "Soil pH was measured in water (1:2.5)" as prose,
    not in a table: taking the whole sentence keeps the method attached to the variable.
    """
    cleaned = _clean(text)
    sentences = re.split(r"(?<=[.!?])\s+", cleaned)
    out: list[dict] = []
    for variable, pattern in MEASUREMENTS:
        method_pattern = MEASUREMENT_METHODS.get(variable)
        chosen = None
        fallback = None
        for sentence in sentences:
            if not re.search(pattern, sentence, re.IGNORECASE):
                continue
            if variable == "organic carbon" and re.search(r"dissolved\s+organic", sentence, re.IGNORECASE):
                continue  # DOC is a different pool from soil organic carbon
            if method_pattern:
                found = re.findall(method_pattern, sentence, re.IGNORECASE)
            else:
                found = []
            if found:
                seen: list[str] = []
                for token in found:
                    token = token.strip()
                    if token and token.lower() not in {t.lower() for t in seen}:
                        seen.append(token)
                chosen = (sentence, ", ".join(seen))
                break
            if fallback is None:
                fallback = (sentence, None)
        if chosen or fallback:
            sentence, method = chosen or fallback
            # A property read from soil is not the same quantity read from water, and "pH" alone
            # hides which one it was. The medium is part of the name.
            label = variable
            if variable == "pH":
                label = "soil pH" if re.search(r"soil\s+pH", sentence, re.IGNORECASE) else "pH"
            out.append({"variable": label, "method": method, "sentence": sentence[:400]})
    return out


WORD_START = re.compile(r"^[A-Za-z0-9]")
WORD_END = re.compile(r"[A-Za-z0-9]$")


def trim_snippet(snippet: str, text: str) -> str:
    """Cut a snippet back to whole words and mark the cut with an ellipsis.

    A snippet taken from a fixed window starts and ends mid-word ("osm collected", "in-ho"), which
    reads as a typo rather than a quote. The section is located in the source, then trimmed to whole
    words with an explicit ellipsis where text continues.
    """
    clean = _clean(snippet or "")
    if not clean:
        return ""
    haystack = _clean(text)
    index = haystack.lower().find(clean.lower())
    if index < 0:
        return clean
    prefix = "…" if index > 0 and haystack[index - 1].isalnum() else ""
    suffix = ""
    end_index = index + len(clean)
    if end_index < len(haystack) and haystack[end_index].isalnum():
        suffix = "…"
    body = clean
    if prefix:
        body = body.split(" ", 1)[1] if " " in body else body
    if suffix:
        body = body.rsplit(" ", 1)[0] if " " in body else body
    return f"{prefix}{body}{suffix}"


def verify(fields: dict, text: str) -> tuple[dict, list[str]]:
    """Keep only the fields whose snippet really occurs in the source text.

    This is the reliability step for anything read out of prose: an extracted value is kept when the
    sentence it claims to come from is present verbatim, and dropped otherwise. A model or a regex can
    both invent a plausible value; neither can invent a sentence that is already in the document.
    """
    haystack = _clean(text).lower()
    kept: dict = {}
    dropped: list[str] = []
    for name, field in fields.items():
        snippet = (getattr(field.provenance, "snippet", None) or "").strip()
        if isinstance(field.value, list):
            # A list field carries several names ("806R, U515F"); its snippet is assembled, so the
            # members are checked one by one rather than the join.
            members = [_clean(str(v)).lower() for v in field.value if str(v).strip()]
            def _present(member: str) -> bool:
                if member in haystack:
                    return True
                core = re.sub(r"^[a-z]+", "", member)  # "u515f" is the paper's "515F" with a prefix
                return bool(core) and core in haystack
            if members and all(_present(m) for m in members):
                kept[name] = field
            else:
                dropped.append(name)
            continue
        if not snippet:
            dropped.append(name)
            continue
        if _clean(snippet).lower() in haystack:
            kept[name] = field
        else:
            dropped.append(name)
    return kept, dropped
