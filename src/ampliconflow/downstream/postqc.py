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

STATUSES = ("pass", "warn", "fail", "not_recorded", "not_applicable")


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


def taxonomy_by_group(features: pd.DataFrame | None) -> dict[str, dict]:
    """Assistant: assignment rate per method group.

    Averaging a good group with a bad one hides both. A group where most features have no
    phylum is not a taxonomy problem in the study, it is a group that should not be read as
    community data.
    """
    if features is None or "phylum" not in features.columns:
        return {}
    group_column = "method_group" if "method_group" in features.columns else None
    if group_column is None:
        return {}
    out: dict[str, dict] = {}
    for group, block in features.groupby(group_column):
        if not isinstance(group, str) or not group:
            continue
        total = len(block)
        known = int(block["phylum"].notna().sum())
        out[group] = {"features": total, "with_phylum": known,
                      "share": round(known / total, 4) if total else 0.0}
    return out


def _floats(values) -> list[float]:
    """Numbers from a table column, skipping the holes a release legitimately carries.

    `value == value` was the only guard, which filters NaN and lets None through; a release
    built from a stage-suffixed run had None in `qc_trim_reads` and the whole post-release QC
    died on `float(None)`.
    """
    out: list[float] = []
    for value in values:
        if value is None or isinstance(value, bool):
            continue
        if isinstance(value, (int, float)):
            if value == value:
                out.append(float(value))
            continue
        text = str(value).strip()
        if not text:
            continue
        try:
            out.append(float(text))
        except ValueError:
            continue
    return out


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
    group_features = _read_parquet(root / "features.parquet")
    groups = taxonomy_by_group(group_features)
    bad_groups = {name: row for name, row in groups.items() if row["share"] < 0.2}
    if groups:
        detail = "; ".join(f"{name} {row['share']:.0%} of {row['features']} features"
                           for name, row in sorted(groups.items()))
        qc.checks.append(Check(
            "taxonomy_by_group", "fail" if bad_groups else "pass",
            detail + (f"; {len(bad_groups)} group(s) are mostly unassigned and should not be "
                      f"read as community data" if bad_groups else "")))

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
    if mapping.exists():
        qc.checks.append(Check("sample_index", "pass", "tables/sample_index.tsv present"))
    else:
        # Say whether the mapping could be reconstructed, because that decides whether the
        # release needs a rebuild or only a repaired file.
        detail = "tables/sample_index.tsv missing: rows cannot be tied to samples"
        table = sorted((root / "tables").glob("*.parquet"))
        if table and samples is not None:
            try:
                long = pd.read_parquet(table[0], columns=["sample_index"])
                low, high = int(long["sample_index"].min()), int(long["sample_index"].max())
                detail += (f"; the table indexes {low}..{high} against {len(samples)} samples, "
                           f"so the mapping cannot be reconstructed and the release needs a "
                           f"rebuild")
            except Exception:
                pass
        qc.checks.append(Check("sample_index", "fail", detail))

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
    qc.checks.extend(extended_checks(context))
    # Region splits are the ones a reader cannot see and cannot undo: a study appears as
    # several method groups because a handful of runs were assigned a different subfragment.
    # This check makes the split visible per release and says whether it was balanced.
    runs_table = _read_parquet(root / "runs.parquet")
    if runs_table is not None and {"method_group", "region"} <= set(runs_table.columns):
        by_group = runs_table.groupby("method_group").size()
        regions = {str(value) for value in runs_table["region"].dropna().unique()}
        if len(by_group) > 1 and len(regions) > 1:
            total = int(by_group.sum())
            small = {str(label): int(count) for label, count in by_group.items()
                     if count < 5 or count / total < 0.15}
            qc.checks.append(Check(
                "region_split",
                "warn" if small else "pass",
                (f"{len(by_group)} method groups over {total} runs, unbalanced: "
                 + ", ".join(f"{label} {count}" for label, count in small.items())
                 + "; the split is by an inferred region and needs a rebuild")
                if small else
                f"{len(by_group)} method groups, every group large enough to compare"))

    import os

    try:
        if os.environ.get("AMPFLOW_QC_FAST") == "1":
            # Corpus-wide runs do not need a permutation scan per release; a census answers
            # which checks fail, not how large one batch effect is.
            raise RuntimeError("fast mode: batch scan skipped")
        from .batches import batch_scan

        scan = batch_scan(context)
        if scan.get("available"):
            flagged = scan.get("unreported") or []
            qc.checks.append(Check(
                "batch_scan", "warn" if flagged else "pass",
                (f"{len(flagged)} unreported technical split(s) explain at least "
                 f"{scan['threshold_r2']:.0%} of the Aitchison dissimilarity: "
                 + ", ".join(f"{row['candidate']} R2 {row['r2']:.3f}" for row in flagged[:4]))
                if flagged else
                "no technical split explains a material share of the community structure"))
        else:
            qc.checks.append(Check("batch_scan", "not_recorded",
                                   scan.get("reason", "not available")))
    except Exception as error:  # pragma: no cover - a scan failure must not hide the rest
        qc.checks.append(Check("batch_scan", "not_recorded",
                               f"the batch scan could not run: {type(error).__name__}: {error}"))

    # Metadata is not an afterthought: every grouping the analyses use comes from it.
    try:
        from .metadata_qc import metadata_checks

        for item in metadata_checks(context):
            qc.checks.append(Check(item["check"], item["status"], item["detail"]))
    except Exception as error:  # pragma: no cover - a metadata failure must not hide the rest
        qc.checks.append(Check("metadata_qc", "not_recorded",
                               f"metadata checks could not run: {type(error).__name__}: {error}"))
    return qc




def _read_lengths(root: Path) -> list[int]:
    """ASV lengths from the released FASTA files, one per method group."""
    import gzip

    lengths: list[int] = []
    for path in sorted((root / "sequences").glob("*.fasta.gz")):
        with gzip.open(path, "rt") as handle:
            for line in handle:
                if line.startswith(">"):
                    continue
                lengths.append(len(line.strip()))
    for path in sorted((root / "sequences").glob("*.fasta")):
        for line in path.read_text().splitlines():
            if not line.startswith(">"):
                lengths.append(len(line.strip()))
    return lengths


def _good_coverage(counts: np.ndarray) -> np.ndarray:
    """Good's coverage per sample.

    The estimator is 1 - singletons/total. On DADA2 output singletons are already removed,
    so this is an upper bound and the check says so rather than reporting a flattering number
    as if it were measured.
    """
    totals = counts.sum(axis=1)
    singletons = (counts == 1).sum(axis=1)
    return np.where(totals > 0, 1.0 - singletons / np.maximum(totals, 1), 0.0)


def _batch_effect(root: Path, context) -> Check:
    """How much of the community structure a preparation split explains."""
    try:
        from .permutation import permanova
        from .spieceasi import clr
    except Exception as error:  # pragma: no cover - numeric stack missing
        return Check("batch_effect", "not_recorded", f"could not be computed: {error}")
    runs = _read_parquet(root / "runs.parquet")
    if runs is None:
        return Check("batch_effect", "not_recorded", "no runs.parquet to find a split in")
    candidates = []
    for column in ("qc_identity_method", "qc_primer_state", "read_source", "instrument_model"):
        if column in runs.columns:
            values = [str(value) for value in runs[column].fillna("").tolist()]
            if len(set(values)) > 1 and "" not in set(values):
                candidates.append((column, values))
    if not candidates:
        return Check("batch_effect", "pass", "no preparation split recorded across runs")
    column, values = candidates[0]
    # One value per sample, in the sample order the counts use.
    per_sample = {}
    for run, value in zip(runs["run_accession"].astype(str), values, strict=False):
        sample = str(runs.loc[runs["run_accession"].astype(str) == run, "sample_accession"].iloc[0])
        per_sample.setdefault(sample, value)
    labels = [per_sample.get(str(sample)) for sample in context.samples["sample_accession"].astype(str)]
    if len(set(labels)) < 2 or any(label is None for label in labels):
        return Check("batch_effect", "not_recorded",
                     f"{column} could not be mapped onto every sample")
    try:
        matrix = clr(np.asarray(context.counts, dtype=float))
        distances = np.zeros((matrix.shape[0], matrix.shape[0]))
        for index in range(matrix.shape[0]):
            distances[index] = np.linalg.norm(matrix - matrix[index], axis=1)
        result = permanova(distances, labels, permutations=99)
    except Exception as error:  # pragma: no cover - numeric failure is not a QC verdict
        return Check("batch_effect", "not_recorded", f"could not be computed: {error}")
    r2 = float(result.r_squared)
    status = "warn" if r2 >= 0.10 else "pass"
    return Check(
        "batch_effect", status,
        f"{column} splits the runs and explains R2 {r2:.3f} of the Aitchison dissimilarity "
        f"(p {result.p_value}); a split this large should be a covariate, not a curiosity")


def _replicate_concordance(context) -> Check:
    """Within-group repeatability, when the release records a replicate grouping."""
    columns = [name for name in context.samples.columns
               if any(word in str(name).lower() for word in
                      ("replicate", "replicate_group", "sample_label"))]
    if not columns:
        return Check("inter_replicate_concordance", "not_recorded",
                     "no replicate column, so repeatability cannot be estimated")
    column = columns[0]
    values = [str(value) for value in context.samples[column].tolist()]
    counts: dict[str, int] = {}
    for value in values:
        counts[value] = counts.get(value, 0) + 1
    groups = [value for value, size in counts.items() if size >= 2 and value not in ("", "nan")]
    if not groups:
        return Check("inter_replicate_concordance", "not_recorded",
                     f"{column} has no repeated level with two or more samples")
    try:
        from .spieceasi import clr

        matrix = clr(np.asarray(context.counts, dtype=float))
        within, between = [], []
        for left in range(matrix.shape[0]):
            for right in range(left + 1, matrix.shape[0]):
                distance = float(np.linalg.norm(matrix[left] - matrix[right]))
                (within if values[left] == values[right] else between).append(distance)
    except Exception as error:  # pragma: no cover
        return Check("inter_replicate_concordance", "not_recorded", f"could not be computed: {error}")
    if not within:
        return Check("inter_replicate_concordance", "not_recorded",
                     f"{column} has no within-replicate pair")
    ratio = float(np.mean(within)) / float(np.mean(between)) if between else 0.0
    status = "pass" if ratio <= 0.8 else ("warn" if ratio <= 1.0 else "fail")
    return Check(
        "inter_replicate_concordance", status,
        f"within {column} mean distance {np.mean(within):.3f} against between "
        f"{np.mean(between):.3f} (ratio {ratio:.2f}); above 1.0 replicates differ more from "
        f"each other than from other groups")


def extended_checks(context) -> list[Check]:
    """The checks that need the release artefacts, not just the count matrix."""
    root = Path(context.release)
    out: list[Check] = []
    samples = context.samples
    counts = np.asarray(context.counts, dtype=float)
    manifest = {}
    try:
        manifest = json.loads((root / "manifest.json").read_text())
    except Exception:
        manifest = {}
    processing = (manifest.get("processing") or {}) if isinstance(manifest, dict) else {}

    # Read quality and length: the release records QC statistics per sample, and the ASV
    # lengths stand in for read length because the reads themselves are not released.
    if "qc_q30_rate" in samples.columns:
        q30 = _floats(samples["qc_q30_rate"].tolist())
        if q30:
            low = sum(1 for value in q30 if value < 0.7)
            out.append(Check(
                "read_quality", "warn" if low else "pass",
                f"Q30 median {np.median(q30):.3f}, {low} of {len(q30)} sample(s) below 0.70; "
                f"per-sequence quality scores need the reads, which a release does not carry"))
    else:
        out.append(Check("read_quality", "not_recorded",
                         "no per-sample Q30 in the release"))

    lengths = _read_lengths(root)
    if lengths:
        out.append(Check(
            "read_length", "pass",
            f"ASV length median {np.median(lengths):.0f} bp, {min(lengths)} to {max(lengths)} "
            f"bp across {len(lengths)} sequences"))
    elif "qc_length_median" in samples.columns:
        values = _floats(samples["qc_length_median"].tolist())
        out.append(Check("read_length", "pass" if values else "not_recorded",
                         f"median read length {np.median(values):.0f} bp" if values
                         else "no length recorded"))
    else:
        out.append(Check("read_length", "not_recorded", "no sequences and no length column"))

    depth = counts.sum(axis=1)
    if depth.size:
        p10, median, p90 = np.percentile(depth, [10, 50, 90])
        spread = float(p90 - p10) / float(median) if median else 0.0
        out.append(Check(
            "depth_distribution", "warn" if spread > 2.0 else "pass",
            f"P10 {p10:,.0f}, median {median:,.0f}, P90 {p90:,.0f} reads; spread "
            f"{spread:.2f} of the median"))

    if "qc_trim_reads" in samples.columns:
        after = _floats(samples["qc_trim_reads"].tolist())
        if after:
            out.append(Check(
                "post_quality_read_count", "pass",
                f"{sum(after):,.0f} reads after trimming and quality filtering across "
                f"{len(after)} sample(s)"))
    else:
        out.append(Check(
            "post_quality_read_count", "not_recorded",
            "the release predates the post-trim read count"))

    method = processing.get("chimera_method")
    rate = processing.get("chimera_rate")
    if method:
        status = "warn" if isinstance(rate, float) and rate > 0.10 else "pass"
        out.append(Check(
            "chimera_removal", status,
            f"{method}" + (f", {rate:.2%} of features removed as chimeric" if
                           isinstance(rate, (int, float)) else "")))
    else:
        out.append(Check("chimera_removal", "not_recorded",
                         "the manifest does not record a chimera method, so removal cannot be "
                         "confirmed"))

    coverage = _good_coverage(counts)
    if coverage.size:
        median = float(np.median(coverage))
        out.append(Check(
            "goods_coverage", "warn" if median < 0.90 else "pass",
            f"median {median:.3f}; computed as 1 - singletons/total, and DADA2 removes "
            f"singletons, so this is an upper bound"))

    confidence_columns = [name for name in
                          ("domain_confidence", "phylum_confidence", "class_confidence",
                           "order_confidence", "family_confidence", "genus_confidence",
                           "species_confidence") if name in samples.columns]
    features = _read_parquet(root / "features.parquet")
    if features is not None:
        confidence_columns = [name for name in confidence_columns if name in features.columns]
    if confidence_columns and features is not None:
        parts = []
        for name in confidence_columns:
            values = features[name].dropna().astype(float)
            if values.empty:
                continue
            weak = float((values < 0.8).mean())
            parts.append(f"{name.replace('_confidence', '')} median {values.median():.3f}, "
                         f"{weak:.0%} below 0.8")
        out.append(Check("classification_confidence", "pass" if parts else "not_recorded",
                         "; ".join(parts) if parts else "no confidence values stored"))
    else:
        out.append(Check(
            "classification_confidence", "not_recorded",
            "no per-rank confidence columns in features.parquet"))

    if features is not None and "phylum" in features.columns:
        total = len(features)
        unknown_phylum = features["phylum"].isna().sum()
        unknown_genus = (features["genus"].isna().sum()
                         if "genus" in features.columns else 0)
        share = float(unknown_phylum) / total if total else 0.0
        out.append(Check(
            "unclassified_fraction", "warn" if share > 0.2 else "pass",
            f"{share:.1%} of features have no phylum, "
            f"{float(unknown_genus) / total:.1%} no genus"))

    if features is not None and "flagged_contaminant" in features.columns:
        flagged = int(features["flagged_contaminant"].fillna(False).astype(bool).sum())
        out.append(Check(
            "decontamination", "pass",
            f"control-prevalence rule (decontam-style) flagged {flagged} feature(s); SCRuB and "
            f"MBDecoda are not implemented, so their correction is not available"))
    else:
        out.append(Check(
            "decontamination", "not_recorded",
            "no contaminant flags; SCRuB and MBDecoda are not implemented"))

    if "is_control" in samples.columns:
        controls = int(samples["is_control"].fillna(False).astype(bool).sum())
        out.append(Check(
            "controls", "pass" if controls else "warn",
            f"{controls} control sample(s) in the release"
            if controls else "no sample is labelled a control; contamination cannot be estimated"))
    else:
        out.append(Check("controls", "not_recorded", "no control label in the release"))

    out.append(_batch_effect(root, context))
    out.append(_replicate_concordance(context))

    reference = processing.get("reference") or processing.get("comparability_reference")
    out.append(Check(
        "reference_bias", "not_recorded" if not reference else "warn",
        "no reference-based bias correction model is applied; the taxonomy reference is "
        f"recorded as {Path(str(reference)).name}" if reference
        else "no reference recorded, so bias cannot even be attributed"))

    temperature_columns = [name for name in samples.columns
                           if "anneal" in str(name).lower() or "temperature" in str(name).lower()]
    out.append(Check(
        "annealing_temperature",
        "not_recorded" if not temperature_columns else "pass",
        "no annealing temperature in the metadata; a mismatch can only be seen through the "
        "primer state and the region call" if not temperature_columns
        else f"recorded in {temperature_columns[0]}"))

    out.append(Check(
        "doppelganger_bias", "not_recorded",
        "16S copy-number and intragenomic variation are not modelled, so a genus-level "
        "assignment is not corrected for them"))

    instruments = " ".join(str(value) for value in
                           (samples.get("instrument_model", []) if hasattr(samples, "get") else []))
    long_read = any(word in instruments.upper() for word in ("PACBIO", "SEQUEL", "NANOPORE", "MINION"))
    if long_read:
        median_length = float(np.median(lengths)) if lengths else 0.0
        out.append(Check(
            "long_read", "pass" if median_length > 1000 else "warn",
            f"long-read platform; median sequence length {median_length:.0f} bp, merging is "
            f"skipped and taxonomy is full-length"))
    else:
        out.append(Check("long_read", "not_applicable",
                         "short-read platform; long-read checks do not apply"))
    return out


def _plain_summary(qc: ReleaseQC, context) -> list[str]:
    """The verdict in sentences a reader who is not a bioinformatician can act on."""
    lines = []
    failed = [check for check in qc.checks if check.status == "fail"]
    warned = [check for check in qc.checks if check.status == "warn"]
    missing = [check for check in qc.checks if check.status == "not_recorded"]
    if not failed:
        lines.append("The release is internally consistent enough to analyse.")
    else:
        lines.append(f"The release cannot be trusted as shipped: {len(failed)} check(s) failed.")
    if failed:
        lines.append("Failed: " + "; ".join(f"{check.name} ({check.detail})" for check in failed)
                     + ".")
    if warned:
        lines.append(f"{len(warned)} thing(s) are worth reading before you interpret a result: "
                     + ", ".join(check.name for check in warned) + ".")
    if missing:
        lines.append(f"{len(missing)} check(s) could not be answered because the release predates "
                     f"the field: " + ", ".join(check.name for check in missing) + ". "
                     "A rebuild would populate them.")
    depth = next((check for check in qc.checks if check.name == "per_sample_depth"), None)
    if depth and depth.status == "pass":
        lines.append("Every sample has enough reads for the diversity measures to mean something.")
    return lines


def qc_figures(context, qc: ReleaseQC, out_dir: str | Path) -> dict:
    """Three panels: how deep the samples are, how good the reads are, what splits the data."""
    from .plots import bars_panel, histogram_panel, write_panels

    root = Path(out_dir)
    panels = {}
    counts = np.asarray(context.counts, dtype=float)
    depth = counts.sum(axis=1)
    panels["qc_depth"] = histogram_panel(
        depth, title_text="Reads per sample", x_label="Reads", threshold=1000,
        threshold_label="1,000 read floor")
    samples = context.samples
    if "qc_q30_rate" in samples.columns:
        q30 = _floats(samples["qc_q30_rate"].tolist())
        if q30:
            panels["qc_quality"] = histogram_panel(
                q30, title_text="Share of bases at Q30 or better", x_label="Q30 share",
                threshold=0.7, threshold_label="0.70 warning line")
    # Region splits are the ones a reader cannot see and cannot undo: a study appears as
    # several method groups because a handful of runs were assigned a different subfragment.
    # This check makes the split visible per release and says whether it was balanced.
    runs_table = _read_parquet(root / "runs.parquet")
    if runs_table is not None and {"method_group", "region"} <= set(runs_table.columns):
        by_group = runs_table.groupby("method_group").size()
        regions = {str(value) for value in runs_table["region"].dropna().unique()}
        if len(by_group) > 1 and len(regions) > 1:
            total = int(by_group.sum())
            small = {str(label): int(count) for label, count in by_group.items()
                     if count < 5 or count / total < 0.15}
            qc.checks.append(Check(
                "region_split",
                "warn" if small else "pass",
                (f"{len(by_group)} method groups over {total} runs, unbalanced: "
                 + ", ".join(f"{label} {count}" for label, count in small.items())
                 + "; the split is by an inferred region and needs a rebuild")
                if small else
                f"{len(by_group)} method groups, every group large enough to compare"))

    import os

    try:
        if os.environ.get("AMPFLOW_QC_FAST") == "1":
            # Corpus-wide runs do not need a permutation scan per release; a census answers
            # which checks fail, not how large one batch effect is.
            raise RuntimeError("fast mode: batch scan skipped")
        from .batches import batch_scan

        scan = batch_scan(context)
        rows = scan.get("candidates") or []
        if rows:
            top = rows[:8]
            panels["qc_batch"] = bars_panel(
                [row["candidate"] for row in top], [row["r2"] for row in top],
                title_text="What splits the samples", x_label="Share of dissimilarity explained",
                threshold=scan.get("threshold_r2"),
                highlight={row["candidate"] for row in scan.get("unreported") or []})
    except Exception:
        pass
    return write_panels(root, panels)


def release_qc_light(root: str | Path) -> ReleaseQC:
    """The checks that need no count matrix.

    A corpus scan should not load a 93k-feature table to ask whether a file exists. This reads
    the small artefacts only: samples, features, runs and the summary. The depth check falls
    back to the summary's own read counts, and the checks that genuinely need the matrix are
    reported as not_recorded rather than guessed.
    """
    root = Path(root)
    qc = ReleaseQC()
    samples = pd.read_parquet(root / "samples.parquet")
    features = _read_parquet(root / "features.parquet")
    runs = _read_parquet(root / "runs.parquet")
    summary = {}
    try:
        summary = json.loads((root / "summary.json").read_text())
    except Exception:
        summary = {}
    counts = summary.get("counts") or {}
    n_samples = int(counts.get("samples") or len(samples))
    n_features = int(counts.get("features") or 0)
    source = "summary.json"
    if not n_features:
        # A release can lack summary.json and still carry a good table. Counting rows from the
        # parquet metadata is cheap and does not load the matrix.
        table = sorted((root / "tables").glob("*.parquet"))
        if table:
            try:
                import pyarrow.parquet as pq

                rows = pq.ParquetFile(table[0]).metadata.num_rows
                n_features = int(rows)
                source = f"{table[0].name} metadata"
            except Exception:
                pass
    qc.checks.append(Check(
        "matrix_present", "pass" if n_features and n_samples else "fail",
        f"{n_samples} samples, {n_features:,} count rows ({source})"))

    depths = summary.get("reads_per_sample") or {}
    values = _floats(depths.values()) if isinstance(depths, dict) else []
    if values:
        empty = sum(1 for value in values if value <= 0)
        qc.checks.append(Check(
            "per_sample_depth", "fail" if empty else ("warn" if min(values) < 1000 else "pass"),
            f"median {np.median(values):,.0f} reads, minimum {min(values):,.0f} (from summary)"))
    else:
        qc.checks.append(Check("per_sample_depth", "not_recorded",
                               "no per-sample read counts in the summary"))

    if features is not None and "phylum" in features.columns:
        known = int(features["phylum"].notna().sum())
        share = known / len(features) if len(features) else 0.0
        qc.checks.append(Check(
            "taxonomy_coverage", "fail" if share < 0.5 else ("warn" if share < 0.8 else "pass"),
            f"{share:.1%} of features carry a phylum"))
        groups = taxonomy_by_group(features)
        bad = {name: row for name, row in groups.items() if row["share"] < 0.2}
        if groups:
            detail = "; ".join(f"{name} {row['share']:.0%} of {row['features']} features"
                               for name, row in sorted(groups.items()))
            qc.checks.append(Check(
                "taxonomy_by_group", "fail" if bad else "pass",
                detail + (f"; {len(bad)} group(s) are mostly unassigned and should not be "
                          f"read as community data" if bad else "")))
    else:
        qc.checks.append(Check("taxonomy_coverage", "not_recorded", "no features.parquet"))

    if features is not None and "organelle" in features.columns:
        named = features["organelle"].fillna("").astype(str)
        named = named[named != ""]
        qc.checks.append(Check("organelles", "pass" if named.empty else "warn",
                               f"{len(named)} feature(s) marked as organelles"))
    if features is not None and "flagged_contaminant" in features.columns:
        flagged = int(features["flagged_contaminant"].fillna(False).astype(bool).sum())
        qc.checks.append(Check("contaminant_flags", "pass" if flagged == 0 else "warn",
                               f"{flagged} feature(s) flagged by the control-prevalence rule"))

    if runs is not None and "trim_status" in runs.columns:
        statuses = runs["trim_status"].fillna("").astype(str)
        counts_by_status = statuses[statuses != ""].value_counts().to_dict()
        untrimmed = sum(value for name, value in counts_by_status.items()
                        if name.startswith("skipped") or name == "not_needed")
        qc.checks.append(Check("primer_trimming", "warn" if untrimmed else "pass",
                               ", ".join(f"{k} {v}" for k, v in sorted(counts_by_status.items()))))
    if runs is not None and "read_source" in runs.columns:
        sources = runs["read_source"].fillna("").astype(str).value_counts().to_dict()
        qc.checks.append(Check("read_source", "warn" if len(sources) > 1 else "pass",
                               ", ".join(f"{k} {v}" for k, v in sorted(sources.items()))))

    mapping = root / "tables" / "sample_index.tsv"
    qc.checks.append(Check("sample_index", "pass" if mapping.exists() else "fail",
                           "tables/sample_index.tsv present" if mapping.exists()
                           else "tables/sample_index.tsv missing"))
    qc.checks.append(Check("checksums", "pass" if (root / "checksums.txt").exists() else "warn",
                           "checksums.txt present" if (root / "checksums.txt").exists()
                           else "no checksums.txt"))

    usable = 0
    for name in samples.columns:
        values = [str(value) for value in samples[name].tolist()
                  if str(value) not in ("", "nan", "None")]
        if len(values) != len(samples):
            continue
        levels = len(set(values))
        if 2 <= levels <= 12 and min(values.count(level) for level in set(values)) >= 5:
            usable += 1
    qc.checks.append(Check("grouping_columns", "pass" if usable else "warn",
                           f"{usable} metadata column(s) usable as a grouping factor"))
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

    figures = qc_figures(context, qc, root / "qc_figures")
    lines = ["# Post-release QC", "",
             f"**Verdict: {qc.verdict}.** {qc.counts['pass']} checks passed, "
             f"{qc.counts['warn']} warned, {qc.counts['fail']} failed, and "
             f"{qc.counts['not_recorded']} could not be answered.", "",
             "## In plain terms", ""]
    lines.extend(f"- {sentence}" for sentence in _plain_summary(qc, context))
    lines.append("")
    if figures:
        lines += ["## Figures", ""]
        for name, path in figures.items():
            lines.append(f"![{name}](qc_figures/{path.name})")
            lines.append("")
    lines += ["## Every check", ""]
    for check in qc.checks:
        lines.append(f"- **{check.name}** ({check.status}): {check.detail}")
    lines.append("")
    markdown_path = root / "qc_report.md"
    markdown_path.write_text("\n".join(lines), encoding="utf-8")
    return markdown_path, json_path
