#!/usr/bin/env python3
"""Build a SINTAX amoA reference from NCBI Nucleotide.

Usage: build_amoa_reference.py OUTPUT.fasta [--max-records N] [--term TERM]

Searches NCBI for records carrying an amoA gene, fetches the GenBank records, and writes one
SINTAX record per amoA CDS:

    >accession;tax=k:...,p:...,c:...,o:...,f:...,g:...,s:...

The lineage comes from the record taxonomy annotation, the sequence from the amoA CDS
(Biopython extracts the join/complement). Only ammonia monooxygenase subunit A is taken;
pmoA (methane) and amoB/amoC are skipped.
"""

from __future__ import annotations

import argparse
import http.client
import io
import json
import re
import time
import urllib.parse
import urllib.request

from Bio import SeqIO

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DEFAULT_TERM = "amoA[Gene] AND srcdb_refseq[prop]"
RANKS = "kpcofgs"
COMMA = chr(44)


def _get(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "ampliconflow/build-amoa"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=120) as handle:
                return handle.read().decode("utf-8", "replace")
        except http.client.IncompleteRead as exc:
            partial = getattr(exc, "partial", b"") or b""
            if partial:
                return partial.decode("utf-8", "replace")
        except Exception:
            pass
        time.sleep(3 * (attempt + 1))
    return ""


def esearch(term: str, max_records: int) -> list[str]:
    url = (
        f"{EUTILS}/esearch.fcgi?db=nuccore&retmax={max_records}&retmode=json"
        f"&term={urllib.parse.quote(term)}"
    )
    return json.loads(_get(url))["esearchresult"]["idlist"]


def efetch_gb(ids: list[str]) -> str:
    # curl, not urllib: the GenBank response is chunked and urllib short-reads it, which
    # silently truncates the last record of a batch (2026-10-07).
    import os
    import subprocess
    import tempfile

    url = f"{EUTILS}/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&id={COMMA.join(ids)}"
    handle = tempfile.NamedTemporaryFile(suffix=".gb", delete=False)
    path = handle.name
    handle.close()
    for attempt in range(4):
        code = subprocess.run(["curl", "-s", "-m", "240", "-o", path, url]).returncode
        if code == 0 and os.path.getsize(path) > 0:
            break
        time.sleep(3 * (attempt + 1))
    with open(path, encoding="utf-8", errors="replace") as source:
        text = source.read()
    os.unlink(path)
    return text


def is_amoA(feature) -> bool:
    gene = (feature.qualifiers.get("gene") or [""])[0].lower()
    product = " ".join(feature.qualifiers.get("product") or []).lower()
    if gene.startswith("pmoa"):
        return False
    return gene.startswith("amoa") or "ammonia monooxygenase subunit a" in product


def tax_string(lineage: list[str]) -> str:
    ranks = [f"{RANKS[i] if i < len(RANKS) else chr(115)}:{name}" for i, name in enumerate(lineage)]
    return COMMA.join(ranks)


def records(text: str):
    """Yield GenBank records, stopping at a truncated tail rather than raising."""
    parser = SeqIO.parse(io.StringIO(text), "genbank")
    while True:
        try:
            yield next(parser)
        except StopIteration:
            return
        except Exception:
            return


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--max-records", type=int, default=3000)
    parser.add_argument("--term", default=DEFAULT_TERM)
    parser.add_argument("--chunk", type=int, default=100)
    parser.add_argument("--min-length", type=int, default=300)
    args = parser.parse_args()

    ids = esearch(args.term, args.max_records)
    print(f"{len(ids)} records to fetch")
    written = 0
    with open(args.output, "w") as out:
        for start in range(0, len(ids), args.chunk):
            text = efetch_gb(ids[start : start + args.chunk])
            for record in records(text):
                lineage = list(record.annotations.get("taxonomy") or [])
                if not lineage:
                    continue
                tax = tax_string(lineage)
                index = 0
                for feature in record.features:
                    if feature.type != "CDS" or not is_amoA(feature):
                        continue
                    try:
                        seq = str(feature.extract(record.seq))
                    except Exception:
                        continue
                    if len(seq) < args.min_length:
                        continue
                    index += 1
                    identifier = record.id if index == 1 else f"{record.id}_{index}"
                    out.write(f">{identifier};tax={tax}\n{seq}\n")
                    written += 1
            print(f"  {min(start + args.chunk, len(ids))}/{len(ids)}; written {written}")
            time.sleep(0.4)
    print(f"{written} amoA sequences written to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
