"""Warnings for run options that will produce poor output (docs/config-plan.md).

Defaults and presets keep a run honest; this catches the cases where a chosen option
trades quality away. A warning never changes behaviour by itself: the CLI prints it, and
`--strict` turns it into a refusal.
"""

from __future__ import annotations

from dataclasses import dataclass

from . import resources


@dataclass(frozen=True)
class Warning:
    code: str
    level: str  # "warn" or "high"
    message: str


def warnings_for(settings, machine: resources.Machine | None = None) -> list[Warning]:
    """Quality warnings for a settings bundle, checked against the machine."""
    machine = machine or resources.detect()
    out: list[Warning] = []

    if settings.max_reads < 200:
        out.append(
            Warning(
                "QC001",
                "high",
                f"max_reads={settings.max_reads} is too few to estimate rates; use 200 or more",
            )
        )
    if settings.min_marker_rate < 0.3:
        out.append(
            Warning(
                "QC002",
                "warn",
                f"min_marker_rate={settings.min_marker_rate}: a run of another marker "
                "could pass the gate",
            )
        )
    if settings.phix_fail > 0.05:
        out.append(
            Warning(
                "QC003",
                "high",
                f"phix_fail={settings.phix_fail}: heavy PhiX contamination would be tolerated",
            )
        )
    if settings.adapter_warn > 0.15:
        out.append(
            Warning(
                "QC004",
                "warn",
                f"adapter_warn={settings.adapter_warn}: adapter-laden runs would still pass",
            )
        )
    if settings.q30_warn < 0.5:
        out.append(
            Warning(
                "QC005",
                "warn",
                f"q30_warn={settings.q30_warn}: poor-quality runs would still pass",
            )
        )
    if not settings.do_trim:
        out.append(
            Warning(
                "TR001",
                "high",
                "trim disabled: primers and adapters stay in the reads and bias the table",
            )
        )
    if settings.min_feature_size > 10:
        out.append(
            Warning(
                "TB001",
                "warn",
                f"min_feature_size={settings.min_feature_size}: rare ASVs will be discarded",
            )
        )
    if settings.table_mode == "otu" and settings.cluster_identity < 0.90:
        out.append(
            Warning(
                "TB002",
                "warn",
                f"cluster_identity={settings.cluster_identity}: OTUs will be very coarse",
            )
        )
    if settings.engine and not settings.taxonomy_ref:
        out.append(
            Warning(
                "TB003",
                "warn",
                "engine set but no taxonomy_ref: the table will carry no taxonomy",
            )
        )
    if settings.sintax_cutoff < 0.7:
        out.append(
            Warning(
                "TB004",
                "warn",
                f"sintax_cutoff={settings.sintax_cutoff}: low-confidence assignments kept",
            )
        )
    if settings.threads > machine.cores:
        out.append(
            Warning(
                "RS001",
                "warn",
                f"threads={settings.threads} exceeds {machine.cores} cores: oversubscription",
            )
        )
    if settings.jobs > machine.cores:
        out.append(
            Warning(
                "RS002",
                "warn",
                f"jobs={settings.jobs} exceeds {machine.cores} cores: oversubscription",
            )
        )
    return out


def has_high(warnings: list[Warning]) -> bool:
    return any(warning.level == "high" for warning in warnings)
