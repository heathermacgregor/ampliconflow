"""QC statistics for the sample metadata.

Every released sample carries the statistics behind its verdict, so a consumer can
re-apply their own thresholds instead of trusting a boolean. The column list is fixed
here and written by `publish/release.py` into `samples.parquet`.

Design rule (2026-09-23): the statistics are copied, never recomputed. A missing value
stays missing rather than becoming a zero, so a gap is visible.
"""

from __future__ import annotations

import json
from pathlib import Path

QC_STAT_COLUMNS: tuple[str, ...] = (
    "qc_reads_examined",
    "qc_length_median",
    "qc_length_min",
    "qc_length_max",
    "qc_n_rate",
    "qc_q30_rate",
    "qc_mean_quality",
    "qc_identity_call",
    "qc_identity_method",
    "qc_identity_rate",
    "qc_primer_state",
    "qc_phix_rate",
    "qc_adapter_worst_rate",
    "qc_poly_g_rate",
    "qc_region",
    "qc_region_confidence",
    "qc_method_group",
    "qc_read_source",
    "qc_trim_status",
    "qc_trim_reason",
    "qc_trim_reads_changed",
    "qc_trim_residual_rate",
    "qc_trim_q30_rate",
    "qc_trim_n_rate",
    "qc_trim_reads",
    "qc_disposition",
    "qc_disposition_reason",
)


def _get(container: object, *names: str):
    """First present, non-None value among `names` in a mapping."""
    if not isinstance(container, dict):
        return None
    for name in names:
        if name in container and container[name] is not None:
            return container[name]
    return None


def read_qc_report(path: str | Path) -> dict:
    """Read one per-run QC report, tolerating the shapes we have written over time."""
    try:
        return json.loads(Path(path).read_text())
    except Exception:
        return {}


def _read_source(report) -> str | None:
    """The kind of file the engine read, from the path or the recorded label."""
    if not isinstance(report, dict):
        return None
    recorded = report.get("engine_input") or report.get("read_source")
    if recorded:
        name = str(recorded)
        for kind in ("merged", "trimmed", "filtered"):
            if f".{kind}.fastq" in name:
                return kind
        if "reads" in name and "fastq" in name:
            return "raw"
        return str(recorded)
    return None


def qc_stats_from(report: dict, verdict: object | None = None) -> dict:
    """The QC statistics for one sample, from its run's report and verdict.

    Keys are exactly `QC_STAT_COLUMNS`. Anything absent stays None.
    """
    reads = _get(report, "reads") or {}
    decision = report.get("trim_decision") if isinstance(report, dict) else None
    identity = _get(report, "identity") or {}
    primer = _get(report, "primer") if isinstance(report.get("primer"), dict) else None
    contamination = _get(report, "contamination") or {}
    adapter_worst = None
    if isinstance(contamination, dict):
        rates = [v for k, v in contamination.items() if k != "PhiX" and isinstance(v, (int, float))]
        adapter_worst = max(rates) if rates else None

    def vget(name, default=None):
        return getattr(verdict, name, default) if verdict is not None else default

    return {
        "qc_reads_examined": _get(reads, "reads_examined"),
        "qc_length_median": _get(reads, "length_median"),
        "qc_length_min": _get(reads, "length_min"),
        "qc_length_max": _get(reads, "length_max"),
        "qc_n_rate": _get(reads, "n_rate"),
        "qc_q30_rate": _get(reads, "q30_rate"),
        "qc_mean_quality": _get(reads, "mean_quality"),
        "qc_identity_call": _get(identity, "call"),
        "qc_identity_method": _get(identity, "method"),
        "qc_identity_rate": _get(identity, "rate"),
        "qc_primer_state": _get(report, "primer_state")
        or (_get(primer, "state") if isinstance(primer, dict) else None),
        "qc_phix_rate": contamination.get("PhiX") if isinstance(contamination, dict) else None,
        "qc_adapter_worst_rate": adapter_worst,
        "qc_poly_g_rate": _get(report, "poly_g_rate", "polyG_rate"),
        "qc_region": vget("subfragment"),
        "qc_region_confidence": vget("subfragment_confidence"),
        "qc_method_group": vget("method_group"),
        # What happened at the trim stage, and which file the engine went on to read. A
        # missing trim block used to be indistinguishable from a deliberate skip; these
        # columns make the difference readable from the release alone.
        "qc_read_source": _read_source(report),
        "qc_trim_status": decision.get("status") if decision else None,
        "qc_trim_reason": decision.get("reason") if decision else None,
        "qc_trim_reads_changed": decision.get("reads_changed") if decision else None,
        "qc_trim_residual_rate": decision.get("residual_primer_rate") if decision else None,
        "qc_trim_q30_rate": decision.get("q30_after") if decision else None,
        "qc_trim_n_rate": decision.get("n_rate_after") if decision else None,
        "qc_trim_reads": decision.get("reads_after") if decision else None,
        "qc_disposition": None,
        "qc_disposition_reason": None,
    }
