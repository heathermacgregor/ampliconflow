"""QC checkers: target gene, primers, subfragment. The gate before heavy steps.

Import surface:
- `check_primers(path, ...)`   per-file primer detection report (qc.primers)
- `check_16s_reads(path, ...)` per-file 16S content report (qc.gene)
- `check_16s(sequence, ...)`   per-sequence verdict with evidence (qc.gene)
- `identify_subfragment([...])` V-region implied by a primer pair (qc.subfragment)
"""

from __future__ import annotations

from . import gene, primers, subfragment
from .cohorts import (
    CohortReport,
    cohort_report,
    evidence_lines,
    group_by_method,
    table_groups,
    group_ids,
    method_key,
)
from .fingerprint import FingerprintReport
from .fingerprint import fingerprint as read_fingerprint
from .gate import Check, GateResult, Thresholds, evaluate
from .gene import GeneReport, check_16s, verdict
from .gene import check_fastq as check_16s_reads
from .identity import (
    IdentityCall,
    SignatureReport,
    conserved_motifs,
    identity_call,
    signature_report,
)
from .instrument import InstrumentReport, infer_instrument
from .merge import MergeStats, merge_file, merge_pair
from .orientation import OrientationReport, orientation_report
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
from .reads import ReadStats, read_stats
from .structure import StructureReport, structure_report
from .subfragment import (
    EXPECTED_AMPLICON,
    V_REGIONS,
    amplicon_length_ok,
    expected_amplicon,
    identify_subfragment,
    primer_position,
)
from .trim import TrimResult, TrimStats, TrimValidation, trim_file, trim_read, validate_trimming

__all__ = [
    "EXPECTED_AMPLICON",
    "V_REGIONS",
    "GeneReport",
    "IdentityCall",
    "Check",
    "CohortReport",
    "FingerprintReport",
    "GateResult",
    "InstrumentReport",
    "MergeStats",
    "OrientationReport",
    "Primer",
    "PrimerHit",
    "PrimerReport",
    "PrimerStat",
    "ReadStats",
    "SignatureReport",
    "StructureReport",
    "TrimResult",
    "TrimStats",
    "TrimValidation",
    "Thresholds",
    "amplicon_length_ok",
    "check_16s",
    "check_16s_reads",
    "check_primers",
    "cohort_report",
    "conserved_motifs",
    "detect_primers",
    "evaluate",
    "expected_amplicon",
    "evidence_lines",
    "fingerprint",
    "read_fingerprint",
    "gene",
    "group_by_method",
    "group_ids",
    "identify_subfragment",
    "identity_call",
    "infer_instrument",
    "mismatch_budget",
    "method_key",
    "merge",
    "merge_file",
    "merge_pair",
    "orientation_report",
    "primer_position",
    "primer_set",
    "primers",
    "read_stats",
    "reverse_complement",
    "scan_sequence",
    "signature_report",
    "structure_report",
    "subfragment",
    "trim_file",
    "trim_read",
    "validate_trimming",
    "verdict",
]
