#!/usr/bin/env python3
"""Convert a DADA2-format taxon reference FASTA to SINTAX.

Usage: dada2_to_sintax.py INPUT.fasta OUTPUT.fasta

A DADA2 reference carries the lineage as the header with unprefixed ranks separated by
semicolons (Kingdom;Phylum;Class;Order;Family;Genus;Species;). SINTAX wants prefixed ranks
(k:/p:/c:/o:/f:/g:/s:) and a sequence id, so the last non-empty field is used as the id
(accessions such as U57340) and the ranks take the usual letters.
"""

from __future__ import annotations

import sys

_LETTERS = "kpcofgs"


def convert_header(header: str, index: int) -> str | None:
    fields = [field.strip() for field in header.rstrip("\n").lstrip(">").split(";")]
    while fields and not fields[-1]:
        fields.pop()
    if len(fields) < 2:
        return None
    identifier = fields[-1] if fields[-1] else f"seq{index}"
    ranks = fields[:-1]
    prefix = []
    for position, name in enumerate(ranks):
        letter = _LETTERS[position] if position < len(_LETTERS) else "s"
        prefix.append(f"{letter}:{name}")
    return f">{identifier};tax={chr(44).join(prefix)}\n"


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        print(__doc__)
        return 2
    src, dst = argv[1], argv[2]
    kept = 0
    with open(src) as handle, open(dst, "w") as out:
        emit = False
        index = 0
        for line in handle:
            if line.startswith(">"):
                index += 1
                converted = convert_header(line, index)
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
