"""Post-release QC: what the released files themselves say about their own quality.

The per-run QC answers "was this file good enough to keep". This answers the question a
consumer of a release actually has: "is this table fit to analyse, and what should I know
before I do". It runs from the release artefacts only, so it can be computed retroactively
for any release, and it runs before the downstream analyses rather than being buried in
their footnotes.

Every check returns a status: pass, warn, fail, or not_recorded when the release predates
the field. not_recorded is a warning, not a pass: a release that cannot say whether its
reads were trimmed has not demonstrated that they were.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

STATUSES = ("pass", "warn", "fail", "not_recorded")


@dataclass
class Check:
    name: str
    status: str
    detail: str

    def as_dict(self) -> dict:
        return {"check": self.name, "status": self.status, "detail": self.detail}


@dataclass
class ReleaseQC:
    checks: list[Check] = field(default_factory=list)

    @property
    def verdict(self) -> str:
        if any(check.status == "fail" for check in self.checks):
            return "fail"
        if any(check.status in ("warn", "not_recorded") for check in self.checks):
            return "warn"
        return "pass"

    @property
    def counts(self) -> dict:
        out = {status: 0 for status in STATUSES}
        for check in self.checks:
            out[check.status] += 1
        return out

    def as_dict(self) -> dict:
        return {"verdict": self.verdict, "counts": self.counts,
                "checks": [check.as_dict() for check in self.checks]}


def _read_parquet(path: Path) -> pd.DataFrame | None:
    try:
        return pd.read_parquet(path) if path.exists() else None
    except Exception:
        return None


def _share(numerator: float, denominator: float) -> float:
    return float(numerator) / float(denominator) if denominator else 0.0


def release_qc(context) -> ReleaseQC:
    """Run every post-release check against the release the context was built from."""
    qc = ReleaseQC()
    root = Path(context.release)
    samples = context.samples
    counts = np.asarray(context.counts, dtype=float)
    n_samples, n_features = counts.shape

    qc.checks.append(Check(
        "matrix_present", "pass" if n_samples and n_features else "fail",
        f"{n_samples} samples x {n_features} features"))

    depth = counts.sum(axis=1)
    minimum = float(depth.min()) if depth.size else 0.0
    median = float(np.median(depth)) if depth.size else 0.0
    empty = int((depth <= 0).sum())
    status = "fail" if empty else ("warn" if minimum < 1000 else "pass")
    qc.checks.append(Check(
        "per_sample_depth", status,
        f"median {median:,.0f} reads, minimum {minimum:,.0f}, {empty} sample(s) with no reads; "
        f"a sample below 1,000 reads carries little signal"))

    # Taxonomy coverage: a feature with no phylum is a feature every figure will bucket as
    # unassigned, and a high share means the reference or the region was wrong for the data.
    phyla = [str((context.taxonomy.get(feature) or {}).get("phylum") or "") for feature in
             context.features]
    known = sum(1 for value in phyla
                if value and value.lower() not in ("nan", "none", "unassigned", "unclassified"))
    share = _share(known, len(phyla))
    status = "fail" if share < 0.5 else ("warn" if share < 0.8 else "pass")
    qc.checks.append(Check(
        "taxonomy_coverage", status,
        f"{share:.1%} of features carry a phylum ({known} of {len(phyla)})"))

    features = _read_parquet(root / "features.parquet")
    if features is not None:
        # Organelles and control-prevalence contaminants are marked by publish. A release
        # built before those columns existed cannot speak to either, and says so.
        if "organelle" in features.columns:
            organelle = features["organelle"].fillna("").astype(str)
            named = organelle[organelle != ""]
            qc.checks.append(Check(
                "organelles",
                "pass" if named.empty else "warn",
                f"{len(named)} feature(s) marked as organelles"
                + (f": {', '.join(f'{k} {v}' for k, v in named.value_counts().items())}"
                   if not named.empty else "")))
        else:
            qc.checks.append(Check(
                "organelles", "not_recorded",
                "the release predates the organelle column, so mitochondrial and chloroplast "
                "features cannot be identified from it"))
        if "flagged_contaminant" in features.columns:
            flagged = int(features["flagged_contaminant"].fillna(False).astype(bool).sum())
            qc.checks.append(Check(
                "contaminant_flags", "pass" if flagged == 0 else "warn",
                f"{flagged} feature(s) flagged by the control-prevalence rule; flagged, not "
                f"removed"))
        else:
            qc.checks.append(Check(
                "contaminant_flags", "not_recorded",
                "no control-prevalence flags in this release"))
    else:
        qc.checks.append(Check(
            "organismal_screening", "not_recorded",
            "no features.parquet, so organelles and contaminant flags cannot be checked"))

    runs = _read_parquet(root / "runs.parquet")
    if runs is not None and "trim_status" in runs.columns:
        statuses = runs["trim_status"].fillna("").astype(str)
        counts_by_status = statuses[statuses != ""].value_counts().to_dict()
        failed = counts_by_status.get("failed", 0)
        untrimmed = sum(value for name, value in counts_by_status.items()
                        if name.startswith("skipped") or name == "not_needed")
        status = "fail" if failed else ("warn" if untrimmed else "pass")
        qc.checks.append(Check(
            "primer_trimming", status,
            ", ".join(f"{name} {value}" for name, value in sorted(counts_by_status.items()))
            + ("" if counts_by_status else "no run states recorded")))
    else:
        qc.checks.append(Check(
            "primer_trimming", "not_recorded",
            "the release predates the per-run trim record, so it cannot say which runs were "
            "trimmed; re-run it to populate this"))

    if runs is not None and "read_source" in runs.columns:
        sources = runs["read_source"].fillna("").astype(str)
        sources = sources[sources != ""].value_counts().to_dict()
        mixed = len(sources) > 1
        qc.checks.append(Check(
            "read_source", "warn" if mixed else "pass",
            ", ".join(f"{name} {value}" for name, value in sorted(sources.items()))
            + ("; a mixture of trimmed and raw inputs is a batch effect" if mixed else "")))
    else:
        qc.checks.append(Check(
            "read_source", "not_recorded",
            "no per-run read source; a mixed input cannot be detected from this release"))

    # Auditability: without the row-to-sample mapping, a table row cannot be tied to a sample.
    mapping = root / "tables" / "sample_index.tsv"
    qc.checks.append(Check(
        "sample_index", "pass" if mapping.exists() else "fail",
        "tables/sample_index.tsv present" if mapping.exists()
        else "tables/sample_index.tsv missing: rows cannot be tied to samples"))

    checksums = root / "checksums.txt"
    qc.checks.append(Check(
        "checksums", "pass" if checksums.exists() else "warn",
        "checksums.txt present" if checksums.exists()
        else "no checksums.txt, so the files cannot be verified after transfer"))

    # A metadata column that can group the samples is what makes the analyses possible at all.
    groupings = 0
    for name in samples.columns:
        values = [str(value) for value in samples[name].tolist()
                  if str(value) not in ("", "nan", "None")]
        if len(values) != len(samples):
            continue
        levels = len(set(values))
        if 2 <= levels <= 12 and min(values.count(level) for level in set(values)) >= 5:
            groupings += 1
    qc.checks.append(Check(
        "grouping_columns", "pass" if groupings else "warn",
        f"{groupings} metadata column(s) usable as a grouping factor"))

    if runs is not None and "target_gene" in runs.columns:
        genes = sorted({str(value) for value in runs["target_gene"].dropna().unique()})
        qc.checks.append(Check(
            "marker_consistency", "warn" if len(genes) > 1 else "pass",
            f"target gene(s): {', '.join(genes) if genes else 'not recorded'}"))
    return qc


def write_release_qc(context, out_dir: str | Path | None = None) -> tuple[Path, Path]:
    """Write `qc_report.md` and `qc_report.json` beside the release."""
    root = Path(out_dir) if out_dir else Path(context.release)
    root.mkdir(parents=True, exist_ok=True)
    qc = release_qc(context)
    payload = {"dataset": getattr(Path(context.release), "name", str(context.release)),
               "samples": int(context.n_samples), "features": int(context.n_features),
               **qc.as_dict()}
    json_path = root / "qc_report.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    lines = ["# Post-release QC", "",
             f"Verdict: **{qc.verdict}** "
             f"({qc.counts['pass']} pass, {qc.counts['warn']} warn, "
             f"{qc.counts['fail']} fail, {qc.counts['not_recorded']} not recorded)", ""]
    for check in qc.checks:
        lines.append(f"- **{check.name}** ({check.status}): {check.detail}")
    lines.append("")
    markdown_path = root / "qc_report.md"
    markdown_path.write_text("\n".join(lines), encoding="utf-8")
    return markdown_path, json_path
