#!/usr/bin/env python3
"""Measure the publication finder's coverage against a small, labelled benchmark.

Each row names a study and, when one exists, the paper that published it (the oracle).
The finder runs exactly as the pipeline does (no full text, no supplements, no review),
and the study title is read from ENA, so the harness exercises the real path. A row with
an oracle counts as a hit when that DOI or PMID is among the papers returned. A row with
no oracle is a control: any paper it returns is a lead, and its count is the false-positive
signal.

    python tools/coverage.py [--benchmark tools/coverage_benchmark.json]

The oracle is curated by hand from the archives and an accession search, so it is small and
honest rather than exhaustive; grow the file to make the numbers mean more.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ampliconflow.cache import MetadataCache  # noqa: E402
from ampliconflow.enrich.publications import PublicationFinder  # noqa: E402
from ampliconflow.sources.raw import RawStore  # noqa: E402

ENA_PORTAL = "https://www.ebi.ac.uk/ena/portal/api/search"


def ena_title(finder: PublicationFinder, accession: str) -> str | None:
    """The study title ENA carries, the way the pipeline reads it."""
    text, _ = finder._get(
        ENA_PORTAL,
        {"result": "study", "query": f'study_accession="{accession}"', "fields": "study_title",
         "format": "json", "limit": 1},
    )
    try:
        rows = json.loads(text)
    except ValueError:
        return None
    return rows[0].get("study_title") if rows else None


def matched(found, oracle: str) -> object | None:
    wanted = oracle.strip().lower()
    for publication in found:
        known = {
            (publication.doi or "").lower(),
            (publication.id or "").lower(),
            (publication.pmcid or "").lower(),
            (publication.id or "").rsplit("/", 1)[-1].lower(),
        }
        if wanted in known:
            return publication
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    default_benchmark = Path(__file__).with_name("coverage_benchmark.json")
    parser.add_argument("--benchmark", default=str(default_benchmark))
    parser.add_argument("--scratch", default=None, help="cache/raw directory (default: a temp dir)")
    args = parser.parse_args()

    import tempfile

    scratch = Path(args.scratch) if args.scratch else Path(tempfile.mkdtemp(prefix="coverage-"))
    finder = PublicationFinder(
        cache=MetadataCache(scratch / "cache"), raw=RawStore(scratch / "raw")
    )
    rows = json.loads(Path(args.benchmark).read_text())

    hits = with_paper = controls = leads_in_controls = 0
    print(f"{'accession':<16} {'hit':<4} {'oracle':<28} {'match':<10} sources")
    print("-" * 92)
    for row in rows:
        accession = row["accession"]
        oracle = row.get("paper")
        title = ena_title(finder, accession)
        found = finder.find(title=title, accession=accession, full_text=False, supplements=False)
        sources = ",".join(sorted({publication.source for publication in found})) or "-"
        if oracle:
            with_paper += 1
            hit = matched(found, oracle)
            if hit:
                hits += 1
            print(
                f"{accession:<16} {'yes' if hit else 'no':<4} {oracle:<28} "
                f"{(hit.match if hit else '-'):<10} {sources}"
            )
        else:
            controls += 1
            leads_in_controls += len(found) + len(finder.candidates)
            print(f"{accession:<16} {'-':<4} {'(control)':<28} {'-':<10} {sources}")

    print("-" * 92)
    recall = (hits / with_paper) if with_paper else 0.0
    print(
        f"recall {hits}/{with_paper} = {recall:.0%}   "
        f"controls {controls}, leads on controls {leads_in_controls}   "
        f"failures {len(finder.failures)}"
    )
    for failure in finder.failures:
        print("  warn:", failure)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
