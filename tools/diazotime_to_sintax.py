#!/usr/bin/env python3
"""Convert a DiazoTIME nifHDK nucleotide FASTA to SINTAX.

Usage: diazotime_to_sintax.py INPUT.fna[.gz] OUTPUT.fasta

DiazoTIME headers carry a GTDB r214 lineage after the sequence id, separated by a hyphen:

    >GB_GCA_000017645-CP000781.1_145-d__Bacteria;p__Pseudomonadota;c__...

The taxonomy stage reads SINTAX (>id;tax=d:Bacteria,p:...), so the GTDB x__ prefixes
become x: and the ranks are joined by commas. Empty ranks are dropped.
"""

from __future__ import annotations

import gzip
import re
import sys

_SPLIT = re.compile(r"-d__")
_RANKS = set("dpcofgs")


def convert_header(header: str) -> str | None:
    body = header.rstrip("\n").lstrip(">")
    match = _SPLIT.search(body)
    if not match:
        return None
    seq_id = body[: match.start()]
    taxonomy = body[match.start() + 1 :]
    ranks = []
    for rank in taxonomy.split(";"):
        rank = rank.strip()
        if len(rank) < 3 or rank[1:3] != "__":
            continue
        letter = rank[0]
        name = rank[3:].strip()
        if letter in _RANKS and name:
            ranks.append(f"{letter}:{name}")
    if not ranks:
        return None
    return f">{seq_id};tax={chr(44).join(ranks)}\n"


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__)
        return 2
    src, dst = argv[1], argv[2]
    opener = gzip.open if src.endswith(".gz") else open
    kept = 0
    with opener(src, "rt") as handle, open(dst, "w") as out:
        emit = False
        for line in handle:
            if line.startswith(">"):
                converted = convert_header(line)
                emit = converted is not None
                if emit:
                    out.write(converted)
                    kept += 1
            elif emit:
                out.write(line)
    print(f"{kept} sequences written to {dst}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
