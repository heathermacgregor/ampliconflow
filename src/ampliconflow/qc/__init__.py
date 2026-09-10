"""QC checkers: target gene, primers, subfragment. The gate before heavy steps.

Import surface:
- `check_primers(path, ...)`   per-file primer detection report (qc.primers)
- `check_16s_reads(path, ...)` per-file 16S content report (qc.gene)
- `check_16s(sequence, ...)`   per-sequence verdict with evidence (qc.gene)
- `identify_subfragment([...])` V-region implied by a primer pair (qc.subfragment)
"""

from __future__ import annotations

from . import gene, primers, subfragment
from .gene import GeneReport, check_16s, verdict
from .gene import check_fastq as check_16s_reads
from .primer_data import Primer
from .primer_data import primers as primer_set
from .primers import (
    PrimerHit,
    PrimerReport,
    PrimerStat,
    detect_primers,
    mismatch_budget,
    reverse_complement,
    scan_sequence,
)
from .primers import check_fastq as check_primers
from .subfragment import (
    EXPECTED_AMPLICON,
    V_REGIONS,
    amplicon_length_ok,
    expected_amplicon,
    identify_subfragment,
    primer_position,
)

__all__ = [
    "EXPECTED_AMPLICON",
    "V_REGIONS",
    "GeneReport",
    "Primer",
    "PrimerHit",
    "PrimerReport",
    "PrimerStat",
    "amplicon_length_ok",
    "check_16s",
    "check_16s_reads",
    "check_primers",
    "detect_primers",
    "expected_amplicon",
    "gene",
    "identify_subfragment",
    "mismatch_budget",
    "primer_position",
    "primer_set",
    "primers",
    "reverse_complement",
    "scan_sequence",
    "subfragment",
    "verdict",
]
