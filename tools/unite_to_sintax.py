#!/usr/bin/env python3
"""Convert a UNITE general-release FASTA to the sintax layout the pipeline reads.

UNITE headers carry the taxonomy in one of two shapes:

    >SH0100010.10FU|k__Fungi;p__Ascomycota;c__Sordariomycetes;...
    >AB123456;k__Fungi;p__Basidiomycota;...

The pipeline's reference reader (`refs/taxonomy.py`) accepts either `;tax=` or a rank
string with `k__`/`p__`/... tokens. This script writes the second form explicitly:

    >SH0100010.10FU;tax=k:Fungi,p:Ascomycota,c:Sordariomycetes,...

Usage:
    unite_to_sintax.py unite.fasta unite.sintax.fasta [--udb unite.sintax.udb]

With --udb it also builds the vsearch UDB, which is what the taxonomy stage uses.
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

RANK_LETTERS = {"k": "k", "d": "k", "p": "p", "c": "c", "o": "o", "f": "f", "g": "g", "s": "s"}
RANK_FIELDS = re.compile(r"[|\s]+")


def ranks_from_header(header: str) -> str | None:
    """The `k__..;p__..` string inside a UNITE header, or None."""
    if ";tax=" in header:
        return header.split(";tax=", 1)[1].strip()
    for field in RANK_FIELDS.split(header.strip()):
        if ";" in field and "__" in field:
            return field.strip()
    return None


def to_sintax(ranks: str) -> str:
    parts = []
    for piece in ranks.split(";"):
        piece = piece.strip()
        if len(piece) > 3 and piece[1:3] == "__" and piece[0].lower() in RANK_LETTERS:
            parts.append(f"{RANK_LETTERS[piece[0].lower()]}:{piece[3:]}")
    return ",".join(parts)


def identifier(header: str) -> str:
    """The record id. UNITE headers look like `UDB016649|k__Fungi;...|SH184509.07FU`,
    so prefer the Species Hypothesis token when one is present."""
    text = header.strip().split(";tax=", 1)[0]
    for field in re.split(r"[|\s]+", text):
        field = field.strip()
        if re.fullmatch(r"SH\d+(\.\d+)?FU", field):
            return field
    first = text.split(";", 1)[0].strip()
    if first and "__" not in first:
        return first
    field = re.split(r"[|\s]+", text)[0]
    if ";" in field and "__" in field:
        return "unite"
    return field.strip() or "unite"


def convert(src: Path, dst: Path) -> tuple[int, int]:
    written = skipped = 0
    with src.open("rt", encoding="utf-8", errors="replace") as fh, dst.open("wt") as out:
        header = None
        seq: list[str] = []

        def flush() -> None:
            nonlocal written, skipped
            if header is None:
                return
            ranks = ranks_from_header(header)
            tax = to_sintax(ranks) if ranks else ""
            if not tax or not seq:
                skipped += 1
                return
            out.write(f">{identifier(header)};tax={tax}\n{''.join(seq)}\n")
            written += 1

        for line in fh:
            if line.startswith(">"):
                flush()
                header = line[1:].rstrip("\n")
                seq = []
            else:
                seq.append(line.strip())
        flush()
    return written, skipped


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("--udb", type=Path, default=None, help="also build the vsearch UDB here")
    args = p.parse_args(argv)

    written, skipped = convert(args.source, args.dest)
    print(f"wrote {written} records, skipped {skipped} without a readable taxonomy -> {args.dest}")
    if args.udb is not None:
        vsearch = shutil.which("vsearch")
        if vsearch is None:
            print("vsearch not on PATH; cannot build the UDB", file=sys.stderr)
            return 1
        subprocess.run([vsearch, "--makeudb_usearch", str(args.dest), "--output", str(args.udb)],
                       check=True)
        print(f"built {args.udb}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
