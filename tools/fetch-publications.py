#!/usr/bin/env python3
"""Fetch the papers for a list of studies, one study at a time, resumably.

Why this exists: `ampflow enrich publications` is a per-study step the batch worker runs on
the compute task, but the fetch is network work (Europe PMC, OpenAlex, Crossref, the
publisher APIs) and a compute node without egress just logs "enrich failed (continuing)".
Running it here, on a node that has egress and the API keys, fills the same store the
pipeline reads, so a release carries the paper linkage whether or not the worker could
reach the literature.

Two things matter for the hit rate:

- **The title.** An accession alone rarely resolves: measured on thar, PRJEB107172 with no
  title returned nothing, and the same command with the ENA study title resolved. So the
  title (and the centre) is fetched from ENA once per study and cached beside the list.
- **Resumability.** An artifact is a skip, so a re-run after an interruption continues. Note
  that an empty artifact is also a skip: a study whose paper does not exist stays empty, and
  a later run will not re-search it (delete the artifact to force a fresh search).

Usage (in the ampliconflow env):
    python tools/fetch-publications.py                    # ~/amplicon/release_01.txt
    LIST=~/amplicon/smoke.txt python tools/fetch-publications.py
Env: LIST, AMPLICONFLOW_ROOT, TITLES, PUBLOG
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

LIST = Path(os.environ.get("LIST", os.path.expanduser("~/amplicon/release_01.txt")))
ROOT = Path(os.environ.get("AMPLICONFLOW_ROOT", os.path.expanduser("~/.local/share/ampliconflow")))
ARTIFACTS = ROOT / "publications"
TITLES = Path(os.environ.get("TITLES", os.path.expanduser("~/amplicon/study_titles.tsv")))
LOG = Path(os.environ.get("PUBLOG", os.path.expanduser("~/amplicon/publications.log")))
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
# The ENA sample metadata is required, not optional: it is the only side that says what a
# paper's per-sample row is about. --no-link-samples skips it (faster, linkage-free).
LINK_SAMPLES = "--no-link-samples" not in sys.argv
# Link the artifacts already on disk to the archive's samples, without searching the
# literature again: the search is the slow, rate-limited half, and the tables it found are
# stored in the artifact. This is how a pass that ran before the flag gets its links.
RELINK = "--relink" in sys.argv


def accessions() -> list[str]:
    """Study accessions from the list, in order, comments and blanks dropped."""
    out: list[str] = []
    for line in LIST.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            out.append(line.split()[0])
    return out


def title_from_ena(accession: str) -> str:
    """The ENA study title, retried; one query per study (a comma list returns HTTP 400)."""
    query = urllib.parse.urlencode(
        {
            "result": "study",
            "accession": accession,
            "fields": "study_accession,study_title,center_name",
            "format": "tsv",
        }
    )
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f"{ENA}?{query}", timeout=60) as response:
                rows = response.read().decode().splitlines()
            return rows[1].split("\t")[1] if len(rows) > 1 and "\t" in rows[1] else ""
        except Exception:  # noqa: BLE001 - a transient ENA failure is not fatal here
            time.sleep(3 * (attempt + 1))
    return ""


def load_titles() -> dict[str, str]:
    known: dict[str, str] = {}
    if TITLES.exists():
        for line in TITLES.read_text().splitlines():
            if "\t" in line:
                accession, title = line.split("\t", 1)
                known[accession] = title
    return known


def artifact_summary(artifact: Path) -> tuple[int, dict]:
    """How many papers were found, and how the link to the study's samples went."""
    try:
        payload = json.loads(artifact.read_text())
    except Exception:  # noqa: BLE001 - a half-written artifact counts as nothing found
        return 0, {}
    return len(payload.get("publications") or []), (payload.get("link") or {})


def relink_only(accessions_: list[str]) -> int:
    """Link stored artifacts to the archive's samples, per sample, without re-searching."""
    from ampliconflow.enrich.linking import link_artifact
    from ampliconflow.sources.ena import ENASource

    source = ENASource()
    total = 0
    for accession in accessions_:
        path = ARTIFACTS / f"{accession}.json"
        if not path.exists():
            print(f"{accession} no artifact", flush=True)
            continue
        artifact = json.loads(path.read_text())
        supplement_tables = (artifact.get("supplement") or {}).get("tables") or []
        article_tables = (artifact.get("article") or {}).get("tables") or []
        samples = source.sample_rows(accession)
        if not samples:
            print(f"{accession} no ENA samples", flush=True)
            continue
        artifact["samples"], artifact["link"] = link_artifact(artifact, samples)
        path.write_text(json.dumps(artifact, indent=2) + "\n")
        link = artifact["link"]
        print(
            f"{accession} tables={len(supplement_tables)}+{len(article_tables)} "
            f"samples={len(samples)} linked={link['linked']} {link['strategies']} "
            f"unmatched_samples={len(link['unmatched_samples'])} "
            f"unmatched_rows={len(link['unmatched_rows'])}",
            flush=True,
        )
        total += link["linked"]
    print(f"DONE studies={len(accessions_)} links={total}", flush=True)
    return 0


def main() -> int:
    accs = accessions()
    if RELINK:
        return relink_only(accs)
    titles = load_titles()
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    skipped = hit = failed = total_linked = 0
    print(f"list: {LIST} ({len(accs)} studies)  artifacts: {ARTIFACTS}", flush=True)
    for index, accession in enumerate(accs, 1):
        artifact = ARTIFACTS / f"{accession}.json"
        if artifact.exists():
            skipped += 1
            continue
        if not titles.get(accession):
            titles[accession] = title_from_ena(accession)
            with TITLES.open("a") as handle:
                handle.write(f"{accession}\t{titles[accession]}\n")
        command = [sys.executable, "-m", "ampliconflow.cli", "enrich", "publications", accession]
        if titles[accession]:
            command += ["--title", titles[accession]]
        if LINK_SAMPLES:
            # Required, not optional: without the archive's own sample metadata there is
            # nothing to link a paper's rows to, and the paper is only half the value.
            command += ["--ena-samples"]
        started = time.time()
        done = subprocess.run(command, capture_output=True, text=True)
        elapsed = time.time() - started
        count, link = artifact_summary(artifact)
        if done.returncode == 0:
            hit += 1 if count else 0
        else:
            failed += 1
        linked = link.get("linked") or 0
        if linked:
            total_linked += linked
        line = (
            f"{index}/{len(accs)} {accession} papers={count} linked={linked}"
            f"{' ' + str(link.get('strategies')) if link.get('strategies') else ''} {elapsed:.0f}s"
            f"{'' if done.returncode == 0 else f' EXIT={done.returncode}'}"
        )
        print(line, flush=True)
        with LOG.open("a") as handle:
            handle.write(line + "\n")
    print(f"DONE studies={len(accs)} skipped={skipped} searched={len(accs) - skipped} "
          f"with-papers={hit} sample-links={total_linked} failed={failed}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
