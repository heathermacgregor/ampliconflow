"""Recognise soil and environment variables in a captured table, whatever they are called.

The metal panel was a special case of a general problem: a table column named `SOM`, `TOC`, `C org`
or `organic carbon` all mean the same variable, and a table with pH, clay and CEC carries covariates
that matter as much as metals. The map below is the whole mechanism, kept small on purpose: a
synonym list and a unit test, no schema registry.
"""

from __future__ import annotations

import re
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
}
UNIT = re.compile(r"\(([^)]{1,24})\)")
# A strict number: optional sign, digits, optional decimal part, optional exponent. Units and percent
# are stripped only when they trail the number, because "22 %" is unambiguous and "59," is not.
STRICT = re.compile(r"^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")
TRAILING = re.compile(r"^([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*(%|percent)?$")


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
    """Every column that names a known variable, with its values, from one captured table."""
    out: list[VariableColumn] = []
    for index, header in enumerate(columns):
        variable = canon(header)
        if not variable:
            continue
        values = tuple(row[index] for row in rows if index < len(row))
        parsed = [v for v in values if parse_measurement(v) is not None]
        if len(parsed) < 3:
            continue
        rejected = sum(1 for v in values if str(v).strip() and parse_measurement(v) is None)
        out.append(VariableColumn(variable=variable, header=header, unit=unit_of(header),
                                  values=values, rejected=rejected))
    return out
