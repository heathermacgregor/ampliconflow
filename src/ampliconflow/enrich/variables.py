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


@dataclass(frozen=True)
class VariableColumn:
    variable: str
    header: str
    unit: str | None
    values: tuple[str, ...]


def variable_columns(columns: list[str], rows: list[list[str]]) -> list[VariableColumn]:
    """Every column that names a known variable, with its values, from one captured table."""
    out: list[VariableColumn] = []
    for index, header in enumerate(columns):
        variable = canon(header)
        if not variable:
            continue
        values = tuple(row[index] for row in rows if index < len(row))
        numeric = [v for v in values if re.fullmatch(r"-?\d+(\.\d+)?", str(v).strip())]
        if len(numeric) < 3:
            continue
        out.append(VariableColumn(variable=variable, header=header, unit=unit_of(header),
                                  values=values))
    return out
