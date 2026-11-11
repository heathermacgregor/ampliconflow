"""Build the chemistry vocabulary from ChEBI instead of typing names by hand.

ChEBI is EMBL-EBI's open chemical ontology: every entry carries an identifier, a formula, a charge
and a definition. A table header saying "NO3-N" should be resolvable to nitrate because the ontology
says so, not because someone added a string to a list.

Writes `src/ampliconflow/data/chemistry_vocabulary.json`, which `enrich/variables.py` reads. Run it
again when the term list grows; the output is committed so the pipeline never needs the network.
"""

from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

SEARCH = "https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?term={term}&size=5"
OUT = Path(__file__).resolve().parents[1] / "src" / "ampliconflow" / "data" / "chemistry_vocabulary.json"

TERMS = [
    "nitrate", "nitrite", "ammonium", "ammonia", "sulfate", "sulfite", "phosphate",
    "hydrogen phosphate", "chloride", "fluoride", "bromide", "bicarbonate", "carbonate",
    "silicate", "silica", "iron(2+)", "iron(3+)", "manganese(2+)", "zinc(2+)", "copper(2+)",
    "cadmium(2+)", "lead(2+)", "nickel(2+)", "cobalt(2+)", "chromium(3+)", "chromate",
    "arsenate", "arsenite", "mercury(2+)", "molybdate", "borate", "selenate", "selenite",
    "uranyl", "aluminium(3+)", "calcium(2+)", "magnesium(2+)", "potassium(1+)", "sodium(1+)",
    "dissolved organic carbon", "humic acid", "fulvic acid", "citrate", "oxalate", "acetate",
]


def search(term: str, *, timeout: float = 20.0) -> dict | None:
    url = SEARCH.format(term=urllib.parse.quote(term))
    try:
        with urllib.request.urlopen(url, timeout=timeout) as response:
            payload = json.loads(response.read())
    except Exception as error:  # noqa: BLE001 - a missing term is not a failed build
        print(f"  {term}: {type(error).__name__}")
        return None
    results = payload.get("results") or []
    if not results:
        return None
    best = results[0].get("_source") or {}
    return {
        "term": term,
        "chebi_id": best.get("chebi_accession"),
        "name": best.get("name"),
        "formula": best.get("formula"),
        "charge": best.get("charge"),
        "definition": best.get("definition"),
        "mass": best.get("mass"),
    }


def main() -> int:
    entries = {}
    for term in TERMS:
        record = search(term)
        if record:
            entries[term] = record
            print(f"{term:28s} -> {record['chebi_id']} {record['formula']} ({record['charge']:+d})"
                  if isinstance(record["charge"], int) else f"{term} -> {record['chebi_id']}")
        time.sleep(0.3)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps({"source": "ChEBI (EMBL-EBI), es_search", "terms": entries},
                              indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{len(entries)} of {len(TERMS)} terms written to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
