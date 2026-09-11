"""Survey ENA portal columns: what exists, and how often each is filled.

- The available columns come from the portal's `returnFields` endpoint, per result type.
- The fill counts come from `search` rows for a spread of studies, pooled per result type.

Writes docs/metadata-coverage.md.

Usage: .venv/bin/python tools/survey_columns.py [accession ...] [--limit N] [--out FILE]
"""

from __future__ import annotations

import argparse
from pathlib import Path

from ampliconflow.sources.ena import ENASource

PROJECTS = [
    "PRJNA851447",  # ampliconflow W1 (our own study page)
    "PRJEB2206",
    "PRJEB21351",  # France RMQS soil
    "PRJDB37667",  # soil 16S (the DRR751721 pair)
    "PRJDB14400",  # mock community (DRR409460)
    "PRJNA702201",  # CALeDNA multi-marker eDNA
    "PRJDB1919",  # marine 18S (DRR014055)
    "PRJEB55296",  # marine plankton, mixed markers
    "PRJDB42977",  # mouse gut 16S
    "PRJNA715505",
]
RESULTS = ("read_run", "sample")

EMPTY = {
    None,
    "",
    "na",
    "n/a",
    "null",
    "not applicable",
    "not collected",
    "not provided",
    "missing",
    "unknown",
    "restricted access",
}


def available_fields(source: ENASource, result: str) -> list[str]:
    url = f"{source.portal_url}/returnFields"
    response = source.client.get(url, params={"result": result, "format": "json"})
    response.raise_for_status()
    payload = response.json()
    return [item["columnId"] for item in payload if "columnId" in item]


def fetch_rows(
    source: ENASource, result: str, accession: str, fields: list[str], limit: int
) -> list[dict] | None:
    url = f"{source.portal_url}/search"
    params = {
        "result": result,
        "query": f"study_accession={accession}",
        "fields": ",".join(fields),
        "format": "json",
        "limit": limit,
    }
    response = source.client.get(url, params=params)
    if response.status_code != 200:
        return None
    payload = response.json()
    return payload if isinstance(payload, list) else [payload]


def is_filled(value: object) -> bool:
    return str(value).strip().lower() not in EMPTY


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("projects", nargs="*", default=PROJECTS)
    parser.add_argument("--limit", type=int, default=200, help="Rows sampled per study")
    parser.add_argument("--out", default="docs/metadata-coverage.md")
    args = parser.parse_args()

    source = ENASource(store="/tmp/ampliconflow/survey-raw")
    lines = ["# ENA portal column survey", "", f"{len(args.projects)} studies.", ""]

    for result in RESULTS:
        fields = available_fields(source, result)
        pooled: list[dict] = []
        per_study: list[tuple[str, int]] = []
        for accession in args.projects:
            rows = fetch_rows(source, result, accession, fields, args.limit)
            if rows is None:
                per_study.append((accession, -1))
                continue
            per_study.append((accession, len(rows)))
            pooled.extend(rows)

        lines.append(f"## `{result}`: {len(fields)} available columns")
        lines.append("")
        lines.append(
            "rows per study: "
            + ", ".join(f"{acc} {count if count >= 0 else 'NA'}" for acc, count in per_study)
        )
        lines.append("")
        lines.append(f"pooled rows: {len(pooled)}")
        lines.append("")
        lines.append("| column | filled | rate |")
        lines.append("|---|---|---|")
        counts = {field: 0 for field in fields}
        for row in pooled:
            for key, value in row.items():
                if key in counts and is_filled(value):
                    counts[key] += 1
        total = len(pooled) or 1
        for field, count in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])):
            lines.append(f"| {field} | {count} | {count / total:.0%} |")
        lines.append("")

    output = "\n".join(lines)
    Path(args.out).write_text(output)
    print(output)


if __name__ == "__main__":
    main()
