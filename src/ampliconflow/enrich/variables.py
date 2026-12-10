"""Recognise soil and environment variables in a captured table, whatever they are called.

The metal panel was a special case of a general problem: a table column named `SOM`, `TOC`, `C org`
or `organic carbon` all mean the same variable, and a table with pH, clay and CEC carries covariates
that matter as much as metals. The map below is the whole mechanism, kept small on purpose: a
synonym list and a unit test, no schema registry.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from dataclasses import dataclass

SYNONYMS: dict[str, tuple[str, ...]] = {
    "pH": ("ph", "ph h2o", "ph(cacl2)", "ph cacl2", "ph value", "soil ph", "ph water"),
    "organic carbon": ("oc", "soc", "toc", "organic carbon", "organic c", "c org", "corg",
                       "total organic carbon", "carbon content"),
    "total nitrogen": ("tn", "n total", "total n", "total nitrogen", "nitrogen", "n content"),
    "cn ratio": ("c/n", "c:n", "cn ratio", "c n ratio"),
    "clay": ("clay", "clay content", "clay %", "clay fraction"),
    "silt": ("silt", "silt content", "silt %"),
    "sand": ("sand", "sand content", "sand %"),
    "cec": ("cec", "cation exchange capacity", "c.e.c", "cation exchange"),
    "carbonate": ("caco3", "carbonate", "calcareous", "caco3 equivalent"),
    "phosphorus": ("p", "tp", "total p", "phosphorus", "available p", "olsen p"),
    "potassium": ("k", "tk", "potassium", "exchangeable k"),
    "temperature": ("temperature", "temp", "temp c", "temperature c"),
    "moisture": ("moisture", "water content", "gravimetric water", "swc"),
    "depth": ("depth", "depth cm", "horizon depth"),
    "electrical conductivity": ("ec", "electrical conductivity", "conductivity"),
    "sulphate": ("so4", "so42-", "sulfate", "sulphate"),
    "iron": ("fe", "iron", "fe2+", "fe3+", "total fe"),
    "magnesium": ("mg", "magnesium", "mg2+", "exchangeable mg"),
    "calcium": ("ca", "calcium", "ca2+", "exchangeable ca"),
    "dissolved organic carbon": ("doc", "dissolved organic carbon", "dissolved organic c"),
    "dissolved organic nitrogen": ("don", "dissolved organic nitrogen"),
    "bulk density": ("bd", "bulk density", "bulk density g cm-3"),
    "water holding capacity": ("whc", "water holding capacity"),
    "nitrate": ("no3", "no3-n", "nitrate", "nitrate n", "no3-"),
    "ammonium": ("nh4", "nh4-n", "ammonium", "ammonium n", "nh4+"),
    "sulphate": ("so4", "so4-s", "sulphate", "sulfate", "so42-", "so4 2-"),
    "phosphate": ("po4", "phosphate", "po4-p"),
    "chloride": ("cl", "chloride", "cl-"),
    "bicarbonate": ("hco3", "bicarbonate"),
    "base saturation": ("bs", "base saturation", "base saturation %"),
    "loss on ignition": ("loi", "loss on ignition"),
    "salinity": ("salinity", "ec sat", "electrical conductivity sat"),
}

# Any element symbol, so a column for Sb or V is recognised without being listed by name. The
# qualifier after it ("tot", "ext", "available") is kept, because it is the operational class.
ELEMENTS = {
    "Al", "Sb", "As", "Ba", "Be", "Bi", "B", "Cd", "Ca", "Cr", "Co", "Cu", "Fe", "Pb", "Li", "Mg",
    "Mn", "Hg", "Mo", "Ni", "K", "Na", "P", "Se", "Si", "Ag", "Sr", "S", "Sn", "Ti", "Tl", "U",
    "V", "Zn", "Zr", "Th", "Cs", "Rb", "Sc", "Ga", "Ge", "In", "Te", "W", "Y", "La", "Ce", "Nd",
    # non-metals and halogens, needed to read a formula like CaCO3 or Fe2O3
    "H", "C", "N", "O", "F", "Cl", "Br", "I",
}
# Greedy to the last closing paren, so a nested unit like "cmol( +) kg-1" survives.
UNIT = re.compile(r"\((.*)\)\s*$")

# Operational methods named in a header. A column called "DTPA Cu" carries both the analyte and how
# it was recovered, and the recovery is half the meaning of the number.
METHODS = {
    "aqua regia": ("aqua regia", "pseudo-total"),
    "epa 3051": ("EPA 3051", "pseudo-total"),
    "hf": ("HF total", "total"),
    "xrf": ("XRF", "total"),
    "edta": ("EDTA", "extractable"),
    "dtpa": ("DTPA", "extractable"),
    "mehlich-3": ("Mehlich-3", "extractable"),
    "mehlich 3": ("Mehlich-3", "extractable"),
    "cacl2": ("CaCl2", "extractable"),
    "bcr": ("BCR", "extractable"),
    "olsen": ("Olsen", "extractable"),
    "dgt": ("DGT", "labile"),
    "icp-ms": ("ICP-MS", "instrument"),
    "icp-oes": ("ICP-OES", "instrument"),
    "aas": ("AAS", "instrument"),
}


def method_of(name: str) -> tuple[str, str] | None:
    """(method, class) when the header names how the value was obtained, else None."""
    text = str(name).lower()
    for token, pair in METHODS.items():
        if token in text:
            return pair
    return None


CHEMISTRY: dict[str, dict] = {}


def _load_vocabulary() -> None:
    """Load the ChEBI-backed vocabulary once, if the file shipped with the package is present."""
    global CHEMISTRY
    if CHEMISTRY:
        return
    path = Path(__file__).resolve().parents[1] / "data" / "chemistry_vocabulary.json"
    try:
        CHEMISTRY = json.loads(path.read_text(encoding="utf-8")).get("terms", {})
    except Exception:  # noqa: BLE001 - the built-in map still works without it
        CHEMISTRY = {}
# A strict number: optional sign, digits, optional decimal part, optional exponent. Units and percent
# are stripped only when they trail the number, because "22 %" is unambiguous and "59," is not.
STRICT = re.compile(r"^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")
TRAILING = re.compile(r"^([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*(%|percent)?$")


def chem(name: str) -> dict | None:
    """The ChEBI record for a header that names a chemical species, else None."""
    _load_vocabulary()
    cleaned = " ".join(str(name).lower().replace("_", " ").split())
    cleaned = UNIT.sub("", cleaned).strip(" .:")
    for token in (cleaned, cleaned.replace("-n", "").replace("-p", "").replace("-s", "")):
        if token in CHEMISTRY:
            return CHEMISTRY[token]
    for term, record in CHEMISTRY.items():
        if term in cleaned or (record.get("formula") and record["formula"].lower() in cleaned):
            return record
    return None


def canon(name: str) -> str | None:
    """The canonical variable for a column header, or None when it is not a known variable."""
    cleaned = " ".join(str(name).lower().replace("_", " ").split())
    cleaned = UNIT.sub("", cleaned).strip(" .:")
    for variable, names in SYNONYMS.items():
        if cleaned in names:
            return variable
    for variable, names in SYNONYMS.items():
        if any(cleaned.startswith(n) or n in cleaned for n in names if len(n) > 2):
            return variable
    return None


ELEMENT_START = re.compile(r"^\s*(%s)\b" % "|".join(sorted(ELEMENTS, key=len, reverse=True)))


def element_of(name: str) -> str | None:
    """The element symbol a column starts with, or None. "Sb tot (mg kg-1)" -> "Sb"."""
    match = ELEMENT_START.match(str(name))
    return match.group(1) if match else None


FORMULA = re.compile(r"^(?:[A-Z][a-z]?\d*){2,}$")


def formula_of(name: str) -> str | None:
    """A chemical formula the header starts with: "CaCO3", "Fe2O3", "H2SO4".

    Every part must be a real element symbol, so "CEC" or "SOC" are not mistaken for formulas.
    """
    token = str(name).strip().split()[0] if str(name).strip() else ""
    token = token.rstrip("+-")
    if not token or not FORMULA.match(token):
        return None
    if not re.search(r"\d", token):
        return None  # "SOC" and "CEC" are acronyms, not formulas; a formula carries a subscript

    parts = re.findall(r"[A-Z][a-z]?\d*", token)
    symbols = [re.match(r"[A-Z][a-z]?", part).group(0) for part in parts]
    if len(symbols) < 2 or not all(sym in ELEMENTS for sym in symbols):
        return None
    return token


def unit_of(name: str) -> str | None:
    match = UNIT.search(str(name))
    return match.group(1).strip() if match else None


def parse_number(cell: str) -> float | None:
    """A float when the cell is a clean number, None when OCR or the table made it ambiguous.

    No repair is attempted. "59," beside a pH column could be 5.9, 59, or a stray comma, and a guess
    that enters a chemistry table is worse than a blank.
    """
    text = str(cell).strip().replace("\u2212", "-").replace("\u2013", "-")
    match = TRAILING.match(text)
    if not match:
        return None
    number = match.group(1)
    if not STRICT.match(number):
        return None
    try:
        return float(number)
    except ValueError:
        return None


PLUS_MINUS = re.compile(r"\s*(?:±|\+/-|\+-)\s*")
NUMBER = re.compile(r"^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")
# Soil tables hang significance letters off a value ("7.47 ± 0.04c", "0.02 ± 0.00 e") and write
# thousands with a comma ("21,552"). Both are formatting, not damage.
MARKER = re.compile(r"^([+-]?\d+(?:\.\d+)?)([a-z]{1,3})$")
THOUSANDS = re.compile(r"^[+-]?\d{1,3}(?:,\d{3})+(?:\.\d+)?$")


def _number(token: str) -> float | None:
    """A float from a table token, tolerating a thousands comma and a significance marker."""
    token = token.strip()
    if THOUSANDS.match(token):
        token = token.replace(",", "")
    marker = MARKER.match(token)
    if marker:
        token = marker.group(1)
    if not NUMBER.match(token):
        return None
    try:
        return float(token)
    except ValueError:
        return None
UNIT_TOKEN = re.compile(r"^[A-Za-z%µ°][A-Za-z0-9%µ°^*/·.\- ]*$")


@dataclass(frozen=True)
class Measurement:
    value: float
    uncertainty: float | None = None
    unit: str | None = None


def parse_measurement(cell: str) -> Measurement | None:
    """Value, optional ± uncertainty, optional unit, from one cell.

    "6.4 ± 0.2" and "14.2 cmol/kg" are real measurements, so they parse. What does not parse is
    anything ambiguous: a bare "±", a unit where the value should be, or the comma OCR leaves in
    place of a decimal point.
    """
    text = (str(cell).strip().replace("\u2212", "-").replace("\u2013", "-"))
    if not text:
        return None
    head, separator, tail = text.partition("±")
    if not separator:
        for token in ("+/-", "+-"):
            head, separator, tail = text.partition(token)
            if separator:
                break
    tokens = head.split(maxsplit=1)
    if not tokens:
        return None
    value = _number(tokens[0])
    if value is None:
        return None
    unit = tokens[1].strip() if len(tokens) > 1 else None
    uncertainty = None
    if separator:
        rest = tail.strip()
        if not rest:
            return None
        rest_tokens = rest.split(maxsplit=1)
        uncertainty = _number(rest_tokens[0])
        if uncertainty is None:
            return None
        if len(rest_tokens) > 1:
            unit = rest_tokens[1].strip()
    if unit is not None and not UNIT_TOKEN.match(unit):
        return None
    return Measurement(value=value, uncertainty=uncertainty,
                       unit=unit.replace(" ", "") if unit else None)


@dataclass(frozen=True)
class VariableColumn:
    variable: str
    header: str
    unit: str | None
    values: tuple[str, ...]
    rejected: int = 0
    kind: str = "variable"
    flag: str | None = None
    method: str | None = None
    method_class: str | None = None
    chebi_id: str | None = None

    @property
    def known(self) -> bool:
        """True when the header was recognised as a soil variable, element or formula."""
        return self.kind in ("variable", "element", "formula")

    @property
    def measurements(self) -> list[Measurement]:
        out: list[Measurement] = []
        for value in self.values:
            parsed = parse_measurement(value)
            if parsed is not None:
                out.append(parsed)
        return out

    @property
    def numeric(self) -> list[float]:
        """Only the values that parse cleanly; the rest are counted in `rejected`."""
        out: list[float] = []
        for value in self.values:
            parsed = parse_number(value)
            if parsed is not None:
                out.append(parsed)
        return out


def variable_columns(columns: list[str], rows: list[list[str]]) -> list[VariableColumn]:
    """Every numeric column of one captured table, named when it is a known variable.

    A column whose values parse as measurements is kept even when its name is unfamiliar, because a
    table of numbers is data whether or not the header is in the synonym list. `known` says which it
    is, so a caller can restrict to recognised soil variables or take everything.
    """
    out: list[VariableColumn] = []
    for index, header in enumerate(columns):
        method = method_of(header)
        # A header can name a method and an analyte together ("DTPA Cu", "Mehlich-3 K"), so the
        # analyte is resolved from the header with the method token removed.
        name_only = str(header)
        if method:
            for token in METHODS:
                if token in str(header).lower():
                    name_only = re.sub(re.escape(token), "", name_only, flags=re.IGNORECASE)
                    break
        variable = canon(name_only) or canon(header)
        kind = "variable" if variable else None
        element = element_of(name_only) if not variable else None
        if element:
            stripped = UNIT.sub("", str(name_only)).lower().replace(element.lower(), "", 1)
            qualifier = " ".join(stripped.replace("_", " ").split())
            variable = f"element {element}" + (f" ({qualifier})" if qualifier else "")
            kind = "element"
        if not variable:
            formula = formula_of(header)
            if formula:
                variable = f"formula {formula}"
                kind = "formula"
        if not variable:
            clean_header = " ".join(str(header).lower().replace("_", " ").split())
            # Spreadsheet artefacts and unnamed columns are not data; they would otherwise arrive as
            # "column 1" and be presented as if someone had measured it.
            if not clean_header or re.fullmatch(r"(column|col|unnamed|field|variable)\s*\d*", clean_header):
                continue
            variable = clean_header
            kind = "unclassified"
        values = tuple(row[index] for row in rows if index < len(row))
        parsed = [v for v in values if parse_measurement(v) is not None]
        if len(parsed) < 3:
            # Not enough numbers to be a measurement column. It is still reported, flagged, so a
            # caller can see that the table held something it did not understand.
            if any(str(v).strip() for v in values):
                out.append(VariableColumn(variable=variable, header=header, unit=unit_of(header),
                                          values=values, rejected=0,
                                          kind="label",
                                          flag="not enough numeric values to be a measurement"))
            continue
        rejected = sum(1 for v in values if str(v).strip() and parse_measurement(v) is None)
        species = chem(header)
        out.append(VariableColumn(variable=variable, header=header, unit=unit_of(header),
                                  chebi_id=(species or {}).get("chebi_id"),
                                  values=values, rejected=rejected, kind=kind,
                                  method=method[0] if method else None,
                                  method_class=method[1] if method else None,
                                  flag=None if kind in ("variable", "element", "formula")
                                  else "unrecognised header, parsed as numbers"))
    return out
