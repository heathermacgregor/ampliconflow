"""Orient reads that arrive as one file but contain both strands.

A submission can be a single FASTQ per run in which some reads begin at the forward primer
and others begin at the reverse primer, because the submitter concatenated R1 and R2. Denoised
as it stands, a read and its reverse complement become two different sequences, and the table
gains an artefact that looks like biological variation.

This does the minimum defensible thing: reads starting with a reverse primer are
reverse-complemented, reads starting with a forward primer are left alone, and anything else
is counted as unoriented rather than guessed at. The result is a true single-end fragment
library, which is what the submission actually is.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path

import dnaio

from .primer_data import by_name

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N", "R": "Y", "Y": "R", "S": "S",
              "W": "W", "K": "M", "M": "K", "B": "V", "D": "H", "H": "D", "V": "B"}
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]",
         "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]",
         "V": "[ACG]", "N": "[ACGT]"}


@dataclass
class Orientation:
    reads: int
    forward: int
    flipped: int
    unoriented: int

    def as_dict(self) -> dict:
        return {"reads": self.reads, "forward": self.forward, "flipped": self.flipped,
                "unoriented": self.unoriented}


def _reverse_complement(sequence: str) -> str:
    return "".join(COMPLEMENT.get(base.upper(), "N") for base in reversed(sequence))


def _patterns(names) -> tuple[list[str], list[str]]:
    table = by_name()
    forward, reverse = [], []
    for name in names:
        entries = table.get(str(name))
        if not entries:
            continue
        primer = entries[0]
        pattern = primer.legacy.get("regex") if isinstance(primer.legacy, dict) else None
        if not pattern:
            pattern = "".join(IUPAC.get(base.upper(), base) for base in primer.seq)
        target = forward if str(primer.direction or "").lower().startswith("forward") else reverse
        target.append(pattern)
    return forward, reverse


def reversed_share(source: str | Path, *, forward_patterns: list[str],
                   reverse_patterns: list[str], sample: int = 2000) -> float:
    """The share of reads that start at the reverse primer, from a small sample.

    Writing an oriented copy of a 200 MB file to find out that nothing needed flipping costs
    minutes and disk. A sample answers the question first.
    """
    import re

    forward = [re.compile(pattern, re.IGNORECASE) for pattern in forward_patterns]
    reverse = [re.compile(pattern, re.IGNORECASE) for pattern in reverse_patterns]
    seen = flipped = 0
    with dnaio.open(str(source)) as handle:
        for record in handle:
            seen += 1
            head = record.sequence[:40]
            if any(pattern.match(head) for pattern in reverse) and not any(
                    pattern.match(head) for pattern in forward):
                flipped += 1
            if seen >= sample:
                break
    return flipped / seen if seen else 0.0


def orient_file(
    source: str | Path,
    destination: str | Path,
    *,
    forward_patterns: list[str],
    reverse_patterns: list[str],
    window: int = 40,
    max_reads: int | None = None,
) -> Orientation:
    """Rewrite a file with every read in the forward orientation, counting what changed."""
    import re

    forward = [re.compile(pattern, re.IGNORECASE) for pattern in forward_patterns]
    reverse = [re.compile(pattern, re.IGNORECASE) for pattern in reverse_patterns]
    reads = forward_hits = flipped = unoriented = 0
    out = gzip.open(destination, "wt")
    try:
        with dnaio.open(str(source)) as handle:
            for record in handle:
                if max_reads is not None and reads >= max_reads:
                    break
                reads += 1
                head = record.sequence[:window]
                if any(pattern.match(head) for pattern in forward):
                    forward_hits += 1
                    sequence, qualities = record.sequence, record.qualities
                elif any(pattern.match(head) for pattern in reverse):
                    flipped += 1
                    sequence = _reverse_complement(record.sequence)
                    qualities = record.qualities[::-1] if record.qualities else record.qualities
                else:
                    unoriented += 1
                    sequence, qualities = record.sequence, record.qualities
                out.write(f"@{record.name}\n{sequence}\n+\n{qualities or ''}\n")
    finally:
        out.close()
    return Orientation(reads=reads, forward=forward_hits, flipped=flipped,
                       unoriented=unoriented)


def patterns_for(names) -> tuple[list[str], list[str]]:
    return _patterns(names)
