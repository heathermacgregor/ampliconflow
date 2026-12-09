"""Follow a methods sentence that points at another paper.

"DNA was extracted as described in Krause et al. (2022)" is a method statement with no method
in it. The record should not read as if the method were unknown, and it should not guess what
the other paper said either. So the reference is resolved, the cited paper is fetched when it
is open access, the same rules read it, and the chain is written down:

    sentence in the study's paper -> reference entry -> cited paper's sentence -> value

Nothing is copied without that chain, because a value from a second paper may describe a
different experiment. What the trace gives is a lead with evidence attached.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

DEFERRAL = re.compile(
    r"(?i)(as described|described in|described by|according to|following the (?:protocol|method)|"
    r"as in |modified from|described previously|described elsewhere|protocol of|see ref)")
CITATION = re.compile(r"([A-Z][A-Za-z\-']{2,})\s*(?:et al\.?)?\s*[,(]?\s*((?:19|20)\d{2})")
CITATION_NUMBER = re.compile(r"\[(\d{1,3})(?:\s*[,;]\s*\d{1,3})*\]")
SUPPLEMENT = re.compile(r"(?i)supplementary\s+(table|figure|method|material)s?\s*([S\d]*)")
DOI = re.compile(r"\b(10\.\d{4,9}/[-._;()/:A-Za-z0-9]+)\b")
EPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EPMC_FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"


def references(text: str) -> list[dict]:
    """The reference list, each entry with its first author, year and DOI when printed.

    The list is the last "References" heading, because the first is usually a citation of a
    heading elsewhere. Entries are numbered; the numbers and the line breaks PDF extraction
    leaves behind are stripped before parsing.
    """
    from ampliconflow.enrich.paper_rules import clean

    lowered = text.lower()
    index = lowered.rfind("references")
    if index < 0:
        index = lowered.rfind("bibliography")
    if index < 0:
        return []
    tail = clean(text[index:])
    # Keep the printed number instead of renumbering: a paraphrase of the list must not shift
    # every citation by one.
    parts = re.split(r"\s(\d{1,3})\.\s", tail)
    numbered = [(int(parts[i]), parts[i + 1]) for i in range(1, len(parts) - 1, 2)]
    out = []
    for number, entry in numbered:
        entry = " ".join(entry.split())
        if len(entry) < 40 or not re.search(r"\b(?:19|20)\d{2}\b", entry):
            continue
        year = re.search(r"\b(?:19|20)\d{2}\b", entry)
        author = re.match(r"(?:\[\d+\]|\d+\.\s)?([A-Z][A-Za-z\-']+)", entry)
        if not year or not author:
            continue
        doios = DOI.findall(entry)
        out.append({"author": author.group(1), "year": year.group(0),
                    "doi": doios[0] if doios else None, "entry": entry[:400],
                    "number": number})
    return out


def deferred_methods(text: str) -> list[dict]:
    """Sentences that state a method by pointing at another paper."""
    from ampliconflow.enrich.paper_rules import clean

    out = []
    for sentence in re.split(r"(?<=[.!?])\s+", clean(text)):
        if not DEFERRAL.search(sentence):
            continue
        if not re.search(r"(?i)\b(extract|amplif|sequenc|pcr|library|protocol|method|"
                         r"denois|analys|process)", sentence):
            continue
        citations = CITATION.findall(sentence)
        numbers = CITATION_NUMBER.findall(sentence)
        supplement = SUPPLEMENT.search(sentence)
        if not citations and not numbers and not supplement:
            continue
        joined = [author + " " + year for author, year in citations]
        out.append({"sentence": sentence, "citations": joined,
                    "numbers": [int(number) for number in numbers],
                    "supplement": supplement.group(0) if supplement else None})
    return out


def resolve(reference: list[dict], author: str, year: str) -> dict | None:
    for entry in reference:
        if entry["author"].lower() == author.lower() and entry["year"] == year:
            return entry
    return None


def fetch_by_doi(doi: str) -> tuple[str | None, str | None]:
    """The open-access full text for a DOI, through Europe PMC."""
    query = urllib.parse.quote('DOI:"' + doi + '"')
    url = f"{EPMC_SEARCH}?query={query}&format=json&pageSize=1"
    try:
        with urllib.request.urlopen(url, timeout=60) as response:
            payload = json.loads(response.read())
    except Exception:
        return None, "search failed"
    results = (payload.get("resultList") or {}).get("result") or []
    for record in results:
        if record.get("pmcid") and record.get("isOpenAccess") == "Y":
            try:
                with urllib.request.urlopen(
                        EPMC_FULLTEXT.format(pmcid=record["pmcid"]), timeout=90) as response:
                    xml = response.read().decode("utf-8", "replace")
            except Exception:
                return None, "full text fetch failed"
            text = re.sub(r"<[^>]+>", " ", xml)
            return " ".join(text.split()), record["pmcid"]
    return None, "no open-access full text"


def title_of(entry: str) -> str | None:
    """The title inside a reference entry.

    Most entries read "Author A, Author B, Author C et al. Title. Journal Year;vol:pages", so
    the title is what follows "et al." and ends at the first full stop. Entries without that
    marker are left alone rather than guessed at.
    """
    match = re.search(r"et al\.?\s+(.+?)\.(?:\s|$)", entry)
    if not match:
        return None
    title = match.group(1).strip(" .;,")
    return title if len(title.split()) >= 4 else None


def fetch_by_title(title: str) -> tuple[str | None, str | None]:
    """The open-access full text for a title, when the reference prints no DOI."""
    words = " ".join(title.split()[:12])
    query = urllib.parse.quote(f'TITLE:"{words}" AND OPEN_ACCESS:Y')
    url = f"{EPMC_SEARCH}?query={query}&format=json&pageSize=3"
    try:
        with urllib.request.urlopen(url, timeout=60) as response:
            payload = json.loads(response.read())
    except Exception:
        return None, "search failed"
    for record in (payload.get("resultList") or {}).get("result") or []:
        if record.get("pmcid"):
            try:
                with urllib.request.urlopen(
                        EPMC_FULLTEXT.format(pmcid=record["pmcid"]), timeout=90) as response:
                    xml = response.read().decode("utf-8", "replace")
            except Exception:
                return None, "full text fetch failed"
            return " ".join(re.sub(r"<[^>]+>", " ", xml).split()), record["pmcid"]
    return None, "no open-access full text"


def trace(text: str, *, fetch: bool = True, limit: int = 10) -> dict:
    refs = references(text)
    deferred = deferred_methods(text)
    chains = []
    for item in deferred[:limit]:
        if item.get("supplement"):
            chains.append({"sentence": item["sentence"], "citation": item["supplement"],
                           "target": "supplement", "resolved": None})
            continue
        for number in item.get("numbers") or []:
            entry = next((row for row in refs if row["number"] == number), None)
            chain = {"sentence": item["sentence"], "citation": f"[{number}]",
                     "target": "reference", "reference": entry["entry"] if entry else None,
                     "doi": entry["doi"] if entry else None, "resolved": bool(entry),
                     "fetch": None}
            if fetch and not chain["doi"] and chain["reference"]:
                title = title_of(chain["reference"])
                if title:
                    cited_text, pmcid = fetch_by_title(title)
                    chain["fetch"] = {"pmcid": pmcid, "chars": len(cited_text or ""),
                                      "by": "title"}
                    if cited_text:
                        from ampliconflow.enrich.paper_rules import rule_fields

                        fields = rule_fields(cited_text)
                        chain["cited_fields"] = {name: value
                                                 for name, (value, _) in fields.items()}
                    chains.append(chain)
                    continue
            if fetch and chain["doi"]:
                cited_text, pmcid = fetch_by_doi(chain["doi"])
                chain["fetch"] = {"pmcid": pmcid, "chars": len(cited_text or "")}
                if cited_text:
                    from ampliconflow.enrich.paper_rules import rule_fields

                    fields = rule_fields(cited_text)
                    chain["cited_fields"] = {name: value for name, (value, _) in fields.items()}
            chains.append(chain)
        for citation in item["citations"]:
            author, year = citation.rsplit(" ", 1)
            entry = resolve(refs, author, year)
            chain = {"sentence": item["sentence"], "citation": citation,
                     "reference": entry["entry"] if entry else None,
                     "doi": entry["doi"] if entry else None, "fetch": None}
            if fetch and not chain["doi"] and chain["reference"]:
                title = title_of(chain["reference"])
                if title:
                    cited_text, pmcid = fetch_by_title(title)
                    chain["fetch"] = {"pmcid": pmcid, "chars": len(cited_text or ""),
                                      "by": "title"}
                    if cited_text:
                        from ampliconflow.enrich.paper_rules import rule_fields

                        fields = rule_fields(cited_text)
                        chain["cited_fields"] = {name: value
                                                 for name, (value, _) in fields.items()}
                    chains.append(chain)
                    continue
            if fetch and chain["doi"]:
                cited_text, pmcid = fetch_by_doi(chain["doi"])
                chain["fetch"] = {"pmcid": pmcid, "chars": len(cited_text or "")}
                if cited_text:
                    from ampliconflow.enrich.paper_rules import rule_fields
                    from ampliconflow.enrich.primer_text import primer_hits

                    fields = rule_fields(cited_text)
                    chain["cited_fields"] = {name: value for name, (value, _) in fields.items()}
                    chain["cited_primers"] = [hit.name for hit in primer_hits(cited_text)][:8]
            chains.append(chain)
    return {"references": len(refs), "deferred": len(deferred), "chains": chains}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("--text", type=Path, default=None)
    parser.add_argument("--no-fetch", action="store_true")
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    study = args.release.name.split("-")[0]
    text_path = args.text or args.release / "metadata" / "raw" / study / "fulltext_oa.txt"
    if not text_path.exists():
        print(json.dumps({"status": "no_text", "study": study}))
        return 1
    result = trace(text_path.read_text(errors="replace"), fetch=not args.no_fetch)
    result["study"] = study
    out = args.out or args.release / "metadata" / f"{study}.paper-trace.json"
    out.write_text(json.dumps(result, indent=1) + "\n")
    print("references {}, deferred {}, chains {}".format(
        result["references"], result["deferred"], len(result["chains"])))
    for chain in result["chains"][:6]:
        print("  {} -> {} {}".format(chain.get("citation"), chain.get("doi") or
                                     chain.get("target"), chain.get("fetch")))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
