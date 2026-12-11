"""Local end-to-end: discover, QC, trim, and record what actually happened.

Stages, in order, for a local directory (no network):

    discover -> qc -> trim -> merge

Each stage writes its artifacts under the output directory and records them in
`manifest.json`. A stage whose artifacts already exist is skipped unless `force` is set,
so a second run resumes instead of repeating work. The gate decides the exit status: a run
whose reads fail QC is recorded as failed with its reasons, rather than quietly passing.

Nothing is invented. Discovery uses file names only (see `sources.local`), the QC payload
holds the numbers the checkers measured, and the manifest records which reads were left
untrimmed and why. Every report keeps the thresholds it was judged against, so a verdict
can be re-read against the settings that produced it.
"""

from __future__ import annotations

import gzip
import multiprocessing
import os
import platform
import re
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import dnaio

from . import __version__, features, metadata
from .engines import Runner, which
from .errors import ConfigError, EngineError
from .models import FeatureTable, QcVerdict, RunManifest, TargetGene
from .qc import (
    check_16s_reads,
    check_primers,
    cohort_report,
    table_groups,
    evidence_lines,
    group_ids,
    identity,
    infer_instrument,
    orientation_report,
    read_fingerprint,
    read_stats,
    structure_report,
)
from .qc import ecframe as ecframe_module
from .qc import (
    gate as gate_module,
)
from .qc import (
    merge as merge_module,
)
from .qc import regionid as regionid_module
from .qc import (
    trim as trim_module,
)
from .qc.figures import trimming_svg


def resolve_marker(*, identity_call: str | None, identity_marker: str | None,
                   primer_passed: bool, primer_marker: str | None,
                   identity_reference_used: bool) -> TargetGene | None:
    """The marker a run is filed under.

    Identity evidence outranks primer evidence. A positive identity call names the marker.
    With no identity reference the primer hit is all there is, so it is used. With a
    reference that ran and failed, the primer hit is discarded: the primer database is
    16S-only, and an ITS amplicon can match a bacterial primer at low stringency while
    failing the ITS alignment, which is how five fungal studies were released as 16S.
    """
    if identity_call is not None and identity_marker is not None \
            and identity_call == identity_marker:
        resolved = _target_gene(identity_call)
        if resolved is not None:
            return resolved
    if identity_reference_used:
        return None
    if primer_passed:
        return _target_gene(primer_marker)
    return None


def _target_gene(label: str | None) -> TargetGene | None:
    """The enum member for a marker label, or None when it is not a registered gene.

    The gate is marker-relative: a run that passes as 18S should be recorded as 18S, not
    relabelled 16S because that was the only enum member.
    """
    if not label:
        return None
    for member in TargetGene:
        if member.value == label:
            return member
    return None
from .qc.filters import FilterChoice, choose_filter, table_truncation
from .qc.primers import PrimerReport
from .qc.reads import ReadStats
from .qc.span import read_uc as read_uc_placements
from .sources.local import LocalBundle, RunFiles, discover
from .storage import formats

MANIFEST_NAME = "manifest.json"
# The per-run QC document is a contract too: consumers parse `qc/<run>.json` against a
# stated schema, so its shape is versioned like the release contract (QC-8).
QC_SCHEMA_VERSION = "0.1"
QC_DIR = "qc"
TRIM_DIR = "trimmed"
MERGED_DIR = "merged"
FOOTPRINT_NAME = "footprint.json"

# In "auto" mode the merged reads are used only when merging kept at least this share of
# the reads; below it the merged file is a lossy subset and would starve the feature floor.
FEATURE_MERGE_SHARE = 0.5
STAGES = ("discover", "qc", "trim", "merge")


@dataclass(frozen=True)
class RunOutcome:
    """What happened to one run."""

    run_accession: str
    files: tuple[str, ...]
    read_count: int | None
    identity_call: str
    identity_method: str
    primer_state: str
    gate_passed: bool
    failed_checks: tuple[str, ...]
    report_path: str
    trimmed_path: str | None
    trim_validation_passed: bool | None
    merged_path: str | None
    merge_rate: float | None


@dataclass(frozen=True)
class PipelineResult:
    """Outcome of a local end-to-end run."""

    out: Path
    bundle: LocalBundle
    manifest: RunManifest
    outcomes: tuple[RunOutcome, ...]

    @property
    def passed(self) -> bool:
        """Every kept run passed. A run excluded as not 16S is not judged here.

        A study with no runs at all is unchanged; a study whose every run was excluded is not
        a passing run, because nothing is left to release.
        """
        excluded = set(self.manifest.excluded_runs)
        kept = [outcome for outcome in self.outcomes if outcome.run_accession not in excluded]
        if kept:
            return all(outcome.gate_passed for outcome in kept)
        return not self.outcomes


def _tool_versions() -> dict[str, str]:
    return {
        "ampliconflow": __version__,
        "python": platform.python_version(),
        "dnaio": getattr(dnaio, "__version__", "unknown"),
    }


def _region_from_span(
    reads: Path | None,
    *,
    udb: Path | None,
    min_identity: float,
    max_reads: int,
    threads: int,
    tmp_dir: Path | None = None,
):
    """The region from the anchored E. coli span of the placements, or None.

    Requires the reference fasta beside the UDB, because the index is built from the fasta:
    the UDB carries the sequences but not the primer offsets that put them in one frame.
    """
    if udb is None or reads is None:
        return None
    if not Path(reads).exists():
        # No file, no span: the region stays unknown and the study's summary says so. A missing
        # intermediate must never take a study down.
        return None
    index = ecframe_module.ensure_index_for(udb)
    if not index:
        return None
    try:
        with tempfile.TemporaryDirectory() as folder:
            kept = Path(folder) / "span.uc"
            identity.alignment_report(
                reads,
                udb=udb,
                min_identity=min_identity,
                max_reads=max_reads,
                threads=threads,
                keep_uc=kept,
                tmp_dir=tmp_dir,
            )
            placements = read_uc_placements(kept)
    except (OSError, EngineError):  # a broken intermediate, not a broken study
        return None
    return regionid_module.call_from_span(placements, index)


def _qc_inputs(job: _RunJob) -> dict[str, Any]:
    """The inputs that decide the per-run QC document.

    A stored document answers only for the inputs it was made with. The reference is the one
    that bit us (2026-10-06): the identity verdict was reused from a document written before
    `--identity-ref` was passed, so a run that aligns to gsr-full at 98.6% stayed refused as
    `not_16S`, and the fix to the evidence rules never reached it. Any change here rebuilds the
    document; everything else about the run is untouched.
    """
    import dataclasses

    stamp: dict[str, Any] = {"path": str(job.identity_ref) if job.identity_ref else None}
    if job.identity_ref is not None:
        try:
            info = Path(job.identity_ref).stat()
            stamp["size"] = info.st_size
            stamp["mtime_ns"] = info.st_mtime_ns
        except OSError:
            stamp["size"] = None
            stamp["mtime_ns"] = None
    thresholds: Any = job.thresholds
    try:
        thresholds = dataclasses.asdict(thresholds)
    except Exception:  # noqa: BLE001 - a dataclass or a plain mapping, both stable
        thresholds = str(thresholds)
    return {
        "identity_reference": stamp,
        "identity_min": job.identity_min,
        "method": job.method,
        "max_reads": job.max_reads,
        "thresholds": thresholds,
        "qc_window": job.qc_window,
        "qc_mismatches": job.qc_mismatches,
        "qc_error_rate": job.qc_error_rate,
        "qc_anchor_tolerance": job.qc_anchor_tolerance,
    }


def _payload(
    files: RunFiles,
    *,
    max_reads: int,
    method: str,
    marker: str = "16S",
    identity_ref: Path | None = None,
    identity_min: float = 0.8,
    threads: int = 1,
    thresholds: gate_module.Thresholds,
    qc_window: int,
    qc_mismatches: int,
    qc_error_rate: float,
    qc_anchor_tolerance: int,
    trimmed_path: Path | None,
    trim_stats: trim_module.TrimStats | None,
    trim_validation: trim_module.TrimValidation | None,
    trim_decision: dict[str, Any] | None = None,
    orientation: dict[str, Any] | None = None,
    merged_path: Path | None,
    merge_stats: merge_module.MergeStats | None,
    pre_primers: PrimerReport | None = None,
    pre_stats: ReadStats | None = None,
    tmp_dir: Path | None = None,
) -> dict[str, Any]:
    """Everything measured for one run, in one JSON document."""
    primary = files.files[0]
    primer_report = pre_primers or check_primers(
        primary,
        max_reads=max_reads,
        window=qc_window,
        max_mismatches=qc_mismatches,
        error_rate=qc_error_rate,
        anchor_tolerance=qc_anchor_tolerance,
    )
    gene_report = check_16s_reads(
        primary,
        max_reads=min(max_reads, 1000),
        window=qc_window,
        max_mismatches=qc_mismatches,
        error_rate=qc_error_rate,
        anchor_tolerance=qc_anchor_tolerance,
        # The merged reads are the fragment that was sequenced, so a primer pair can be
        # checked against it. A 300 bp read is not: it is one mate of the amplicon.
        observed_length=(
            int(round(merge_stats.length_mean))
            if merge_stats is not None and merge_stats.length_mean
            else None
        ),
    )
    stats = pre_stats or read_stats(primary, max_reads=max_reads)
    signature = identity.signature_report(primary, max_reads=min(max_reads, 1000))
    alignment = None
    if identity_ref is not None:
        alignment = identity.alignment_report(
            primary,
            udb=identity_ref,
            min_identity=identity_min,
            max_reads=max_reads,
            threads=threads,
            tmp_dir=tmp_dir,
        )
    # The region, from where the reads sit on the gene. Anchored primers say nothing for most
    # runs (79% of the pilot came back unknown), and the alignment coordinates do know: once
    # each hit is put in its reference's own frame, the span names the region. The amplicon is
    # the merged file when there is one, because a single mate covers only half of it.
    # The span alignment needs a file that exists. A merge that produced nothing (no pair met
    # the overlap rule) leaves `merged_path` set and empty on disk, and before this guard the
    # span call handed that path to dnaio, which raised FileNotFoundError and killed the task
    # (measured on Lawrencium: PRJEB104123, ERR15933456.merged.fastq.gz missing).
    span_source = next(
        (
            candidate
            for candidate in (merged_path, trimmed_path, primary)
            if candidate is not None and Path(candidate).exists()
        ),
        None,
    )
    span_call = _region_from_span(
        span_source,
        udb=identity_ref,
        min_identity=identity_min,
        max_reads=max_reads,
        threads=threads,
        tmp_dir=tmp_dir,
    )
    call = identity.identity_call(
        primer_report=primer_report,
        signature=signature,
        alignment=alignment,
        method=method,
        min_rate=thresholds.min_marker_rate,
        marker=marker,
    )
    fingerprint = read_fingerprint(primary, max_reads=min(max_reads, 1000))
    result = gate_module.evaluate(
        identity=call,
        primer_report=primer_report,
        read_stats=stats,
        thresholds=thresholds,
        gene_report=gene_report,
        fingerprint=fingerprint,
    )
    # Primer evidence wins when it is a pair: two anchored primers name the amplicon
    # directly. A one-ended inference is weaker evidence than placement, and must not
    # override a span that agrees with itself. Measured on PRJEB21351 (2026-10-30): 1,715 of
    # 1,783 runs had a one-ended primer call of V4 or V5 while the anchored span was V4-V5 on
    # 100% of placements with no conflict, and the release inherited the weaker call.
    region = gene_report.subfragment
    region_confidence = gene_report.subfragment_confidence
    region_evidence: list[str] = []
    span_known = span_call is not None and span_call.known
    if span_known and span_call.confidence > (region_confidence or 0.0):
        if region and region != span_call.region:
            region_evidence.append(
                f"region from the anchored span, over the primer call {region} "
                f"(primer confidence {region_confidence:.2f}): {span_call.note}"
            )
            region = span_call.region
            region_confidence = span_call.confidence
        elif not region:
            region = span_call.region
            region_confidence = span_call.confidence
            region_evidence.append(f"region from the anchored span: {span_call.note}")
    # A primer pair names the amplicon; a span only says what the reads cover. When the span
    # is materially shorter than the amplicon the primers imply, the span call describes the
    # read length, not the library: 301 bp of a 465 bp V3-V4 product places inside V4 and was
    # being recorded as a V4 study. Primer evidence wins in exactly that case.
    try:
        from .enrich.primer_text import region_for_primers

        pair_region, pair_span = region_for_primers(list(gene_report.primers))
        span_len = None
        if span_call is not None and span_call.known:
            span_len = (span_call.median_end or 0) - (span_call.median_start or 0)
        if (pair_region and region and pair_region != region and pair_span and span_len
                and span_len < 0.8 * pair_span):
            region_evidence.append(
                f"region kept as {pair_region} from the primer pair over the span call "
                f"{region}: the {span_len} bp span cannot cover the {pair_span} bp amplicon "
                f"these primers define")
            region = pair_region
            region_confidence = max(region_confidence or 0.0, 0.9)
    except Exception:
        pass

    # The marker decision, in priority order. A positive identity call names the marker
    # directly. When no identity reference was supplied the primer hit is the only evidence
    # available and is used. When a reference did run and the call was negative, the primer
    # hit must not be promoted to 16S: that is how five ITS studies came to be released as
    # 16S, because the primer database is 16S-only and an ITS amplicon can match a bacterial
    # primer at low stringency while failing the ITS alignment that was the real test.
    resolved_gene = resolve_marker(identity_call=call.call, identity_marker=call.marker,
                                   primer_passed=bool(gene_report.passed),
                                   primer_marker=marker,
                                   identity_reference_used=identity_ref is not None)
    # Regions belong to ribosomal markers. ITS has none, and running the region classifier on
    # it produced V3-V4 and V5-V6 labels for fungal amplicons.
    ribosomal = {TargetGene.RRNA_16S, TargetGene.RRNA_18S, TargetGene.RRNA_23S}
    if resolved_gene not in ribosomal:
        if region:
            region_evidence.append(
                f"subfragment {region} discarded: "
                f"{resolved_gene.value if resolved_gene else 'no confirmed marker'} "
                f"has no rRNA region"
            )
        region = None
        region_confidence = None
    verdict = QcVerdict(
        run_accession=files.accession,
        target_gene=resolved_gene,
        primers=list(gene_report.primers),
        subfragment=region,
        subfragment_confidence=region_confidence,
        confidence=round(call.rate, 2),
        passed=result.passed,
        evidence=list(call.evidence) + region_evidence,
    )
    payload: dict[str, Any] = {
        "qc_schema_version": QC_SCHEMA_VERSION,
        "run_accession": files.accession,
        "files": [str(path) for path in files.files],
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "read_count_capped": files.read_count_capped,
        "reads": asdict(stats),
        "primers": [asdict(stat) for stat in primer_report.stats],
        "primer_state": primer_report.primer_state,
        "primer_ends": primer_report.primer_ends,
        "contamination": primer_report.contamination,
        "identity": asdict(call),
        "alignment": None if alignment is None else asdict(alignment),
        "region_span": None if span_call is None else span_call.as_dict(),
        "signature": asdict(signature),
        "instrument": asdict(infer_instrument(primary, max_reads=min(max_reads, 500))),
        "fingerprint": asdict(fingerprint),
        "structure": asdict(structure_report(primary, max_reads=min(max_reads, 1000))),
        "orientation": asdict(orientation_report(primary, max_reads=min(max_reads, 1000))),
        "gate": {
            "passed": result.passed,
            "thresholds": asdict(thresholds),
            "checks": [asdict(check) for check in result.checks],
        },
        "verdict": verdict.model_dump(mode="json"),
        "trim": None
        if trim_stats is None
        else {
            "destination": str(trimmed_path),
            "stats": asdict(trim_stats),
            "validation": None if trim_validation is None else asdict(trim_validation),
        },
        # Always present: a reader must be able to tell a deliberate skip from a crash.
        "trim_decision": trim_decision,
        "orientation_normalisation": (
            None if trim_stats is None else
            {"flipped": trim_stats.orientation_flipped,
             "unoriented": trim_stats.orientation_unoriented}),
        "merge": None
        if merge_stats is None
        else {
            "destination": str(merged_path),
            "stats": asdict(merge_stats),
        },
    }

    # The metadata layer reads the payload (identity, verdict, instrument, fingerprint,
    # reads, files), so it is built after the payload and then added to it. The platform
    # it resolves also lands on the verdict, which cohorts group by.
    run_metadata = metadata.from_payload(files.accession, payload)
    payload["metadata"] = run_metadata.to_json()
    platform = run_metadata.value("platform")
    if platform:
        payload["verdict"]["platform"] = platform
    chemistry = run_metadata.value("chemistry")
    if chemistry:
        payload["verdict"]["chemistry"] = chemistry
        # Where it came from decides whether it may split a cohort (qc/cohorts.py): the
        # declared model is evidence about the library, a base-composition fingerprint is a
        # guess about the instrument.
        payload["verdict"]["chemistry_source"] = (
            (run_metadata.to_json().get("fields") or {}).get("chemistry") or {}
        ).get("source")
    return payload


@dataclass(frozen=True)
class _RunJob:
    """One run's work: everything `_process_run` needs, in a picklable bundle."""

    files: RunFiles
    out_dir: Path
    max_reads: int
    table_max_reads: int | None
    do_trim: bool
    do_merge: bool
    force: bool
    method: str
    marker: str
    identity_ref: Path | None
    identity_min: float
    threads: int
    thresholds: gate_module.Thresholds
    qc_window: int
    qc_mismatches: int
    qc_error_rate: float
    qc_anchor_tolerance: int
    lead_trim: bool | None
    max_ee: float | None
    min_quality: int | None
    merge_min_overlap: int
    merge_mismatches: int
    merge_error_rate: float
    # Where this run's alignment intermediates go: the run's own directory, which sits on the
    # filesystem sized for the job. The node's temp dir filled up under twenty-four tasks.
    tmp_dir: Path | None = None


def _process_run(job: _RunJob) -> dict[str, Any]:
    """QC, trim, merge and the report for one run, with an unreadable file recorded.

    A public FASTQ is not always well formed. Measured on the calibration run: vsearch refused
    a file with "Invalid line 196844 in FASTQ file: Sequence and quality lines must be equally
    long", and before this wrapper that exception travelled out of the worker pool and killed
    the whole task, study and all. One bad file is one excluded run, named, and the rest of the
    study is processed.
    """
    try:
        return _process_run_inner(job)
    except Exception as error:  # noqa: BLE001 - the file, not the study, is what failed
        return {
            "run_accession": job.files.accession,
            "unreadable": f"{type(error).__name__}: {error}",
        }


def _process_run_inner(job: _RunJob) -> dict[str, Any]:
    """QC, trim, merge and the report for one run. Pure: only touched files change."""
    files = job.files
    out_dir = job.out_dir
    report_path = out_dir / QC_DIR / f"{files.accession}.json"
    trimmed_path = out_dir / TRIM_DIR / f"{files.accession}.trimmed.fastq.gz"
    merged_path = out_dir / MERGED_DIR / f"{files.accession}.merged.fastq.gz"

    trim_stats: trim_module.TrimStats | None = None
    trim_validation: trim_module.TrimValidation | None = None
    trim_reused = bool(trimmed_path.exists()) and not job.force
    trim_error: str | None = None
    # The QC stages below read the same file the trim validation would re-read; measure it
    # once here and hand the reports to both (one less full scan of the original per run).
    pre_primers = pre_stats = None
    if job.do_trim and (job.force or not trimmed_path.exists()):
        (out_dir / TRIM_DIR).mkdir(parents=True, exist_ok=True)
        pre_primers = check_primers(
            files.files[0],
            max_reads=job.max_reads,
            window=job.qc_window,
            max_mismatches=job.qc_mismatches,
            error_rate=job.qc_error_rate,
            anchor_tolerance=job.qc_anchor_tolerance,
        )
        pre_stats = read_stats(files.files[0], max_reads=job.max_reads)
        # A single file can carry both strands: reads that start at the reverse primer were
        # concatenated with the forward ones. Orienting inside the trim pass keeps the read in
        # memory once instead of rewriting the whole file first.
        orient_patterns = None
        if pre_primers.primer_ends == "both":
            from .qc.orient import patterns_for

            orient_patterns = patterns_for(pre_primers.primer_names)
        trim_stats = trim_module.trim_file(
            files.files[0],
            trimmed_path,
            allow_leader=job.lead_trim,
            max_reads=job.max_reads,
            write_max_reads=job.table_max_reads,
            max_ee=job.max_ee,
            min_quality=job.min_quality,
            orient=orient_patterns,
        )
        try:
            trim_validation = trim_module.validate_trimming(
                files.files[0],
                trimmed_path,
                max_reads=job.max_reads,
                pre_primers=pre_primers,
                pre_stats=pre_stats,
            )
        except Exception as error:  # a failed validation is a recorded state, not a lost run
            trim_error = f"{type(error).__name__}: {error}"

    # Merging needs both mates; a single-end run is left alone.
    merge_stats: merge_module.MergeStats | None = None
    if job.do_merge and len(files.files) >= 2 and (job.force or not merged_path.exists()):
        (out_dir / MERGED_DIR).mkdir(parents=True, exist_ok=True)
        merge_stats = merge_module.merge_file(
            files.files[0],
            files.files[1],  # ordered mate 1 then mate 2 by RunFiles._mate_sort_key
            merged_path,
            min_overlap=job.merge_min_overlap,
            max_mismatches=job.merge_mismatches,
            error_rate=job.merge_error_rate,
            write_max_reads=job.table_max_reads,
        )
        # The merge rate decides whether the feature stages read merged or trimmed reads. A
        # resumed run skips the merge and lost that number, so it fell back to trimmed reads
        # and produced a different table from the same data. Keep the rate beside the merged
        # file, so the decision does not depend on whether the stage ran in this process.
        formats.write_json(
            merged_path.parent / f"{files.accession}.merge.json",
            {
                "merged_rate": merge_stats.merged_rate,
                "pairs": merge_stats.pairs,
                "merged": merge_stats.merged,
                "length_median": merge_stats.length_median,
            },
        )

    inputs = _qc_inputs(job)
    payload: dict[str, Any] | None = None
    if not job.force and report_path.exists():
        payload = formats.read_json(report_path)
        if payload.get("qc_inputs") == inputs:
            return payload
        # Stored under different inputs, so it cannot answer for this run: rebuild it.
    if payload is None or True:
        payload = _payload(
            files,
            max_reads=job.max_reads,
            method=job.method,
            marker=job.marker,
            identity_ref=job.identity_ref,
            identity_min=job.identity_min,
            threads=job.threads,
            thresholds=job.thresholds,
            qc_window=job.qc_window,
            qc_mismatches=job.qc_mismatches,
            qc_error_rate=job.qc_error_rate,
            qc_anchor_tolerance=job.qc_anchor_tolerance,
            trimmed_path=trimmed_path if trim_stats else None,
            trim_stats=trim_stats,
            trim_validation=trim_validation,
            trim_decision=trim_module.trim_decision(
                enabled=job.do_trim,
                ran=trim_stats is not None,
                reused=trim_reused and trim_stats is None,
                stats=trim_stats,
                validation=trim_validation,
                before_state=None if pre_primers is None else pre_primers.primer_state,
                error=trim_error,
            ),
            merged_path=merged_path if merge_stats else None,
            merge_stats=merge_stats,
            pre_primers=pre_primers,
            pre_stats=pre_stats,
            tmp_dir=job.tmp_dir,
        )
        payload["qc_inputs"] = inputs
        formats.write_json(report_path, payload)
    return payload


def _merge_rate_of(merged: Path, first: Path) -> float | None:
    """Merged records over input records, counted from the files.

    Four lines per FASTQ record. Counting is cheaper than re-merging and gives the same answer
    for the only question the caller asks: did merging keep most of the pairs.
    """
    def records(path: Path) -> int:
        opener = gzip.open if str(path).endswith(".gz") else open
        try:
            with opener(path, "rb") as handle:
                return sum(1 for _ in handle) // 4
        except OSError:
            return 0

    pairs = records(first)
    merged = records(merged)
    if not pairs:
        return None
    return round(min(merged / pairs, 1.0), 4)


def _feature_reads_for(mode, merged, trimmed, original, merge_rate):
    """The reads the feature stages read, given the merge rate and the user's choice."""
    if mode == "merged":
        return merged if merged.exists() else (trimmed if trimmed.exists() else original)
    if mode == "trimmed":
        return trimmed if trimmed.exists() else (merged if merged.exists() else original)
    # auto
    if merged.exists() and merge_rate is not None and merge_rate >= FEATURE_MERGE_SHARE:
        return merged
    if trimmed.exists():
        return trimmed
    if merged.exists():
        return merged
    return original


_SLUG = re.compile(r"[^a-z0-9]+")


def _slug(text: str) -> str:
    """A filesystem-safe slug for a method-group label (used as a directory name)."""
    return _SLUG.sub("-", text.lower()).strip("-")[:80] or "group"


# The table stage is the one publish reads. A run interrupted at or before it kept every stage
# name in the manifest with an empty table/ directory: on Lawrencium 2026-09-19, 13 studies read
# as finished, published nothing, and were re-run on every resubmission.
def _table_stage_wrote_a_table(out_dir: Path) -> bool:
    """Whether the table stage left a count table behind, here or under a method group."""
    roots = [out_dir]
    groups = out_dir / "groups"
    if groups.is_dir():
        roots.extend(sorted(path for path in groups.iterdir() if path.is_dir()))
    for root in roots:
        table = root / "table"
        if table.is_dir() and any(item.name.endswith(".parquet") for item in table.iterdir()):
            return True
    return False


def _read_source_label(feature_reads) -> str:
    names = {str(path) for path in feature_reads.values()}
    if names and all(name.endswith(".merged.fastq.gz") for name in names):
        return "merged"
    if names and all(name.endswith(".trimmed.fastq.gz") for name in names):
        return "trimmed"
    return "mixed"


def _mp_context():
    """A start method that does not fork a multi-threaded parent (Python 3.12+)."""
    try:
        return multiprocessing.get_context("forkserver")
    except ValueError:  # pragma: no cover - not every platform offers forkserver
        return multiprocessing.get_context()


def _run_jobs(jobs: list[_RunJob], count: int) -> list[dict[str, Any]]:
    """Run the per-run jobs, in parallel processes when asked and worthwhile."""
    if count > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(max_workers=count, mp_context=_mp_context()) as pool:
            return list(pool.map(_process_run, jobs))
    return [_process_run(job) for job in jobs]


def run_pipeline(
    source: str | Path,
    out: str | Path,
    *,
    study_accession: str | None = None,
    max_reads: int = 2_000,
    table_max_reads: int | None = None,
    do_trim: bool = True,
    do_merge: bool = True,
    force: bool = False,
    method: str = "auto",
    marker: str = "16S",
    region: str | None = None,
    identity_ref: str | Path | None = None,
    identity_min: float = 0.8,
    read_filter: bool = False,
    read_filter_runner: Runner | None = None,
    thresholds: gate_module.Thresholds | None = None,
    feature_reads_mode: str = "auto",
    qc_window: int = 100,
    qc_mismatches: int = 2,
    qc_error_rate: float = 0.10,
    qc_anchor_tolerance: int = 5,
    lead_trim: bool | None = None,
    max_ee: float | None = None,
    min_quality: int | None = None,
    merge_min_overlap: int = 10,
    merge_mismatches: int = 10,
    merge_error_rate: float = 0.10,
    engine: str | None = None,
    taxonomy_ref: str | Path | None = None,
    table_mode: str = "asv",
    cluster_identity: float = 0.97,
    exclude_runs: tuple[str, ...] = (),
    min_feature_size: int = 8,
    sintax_cutoff: float = 0.80,
    table_format: str = "parquet",
    feature_reads: str = "auto",
    keep_intermediates: bool = False,
    jobs: int = 1,
    threads: int = 2,
    engine_runner: Runner | None = None,
    engine_finder=which,
) -> PipelineResult:
    """Run discover, QC, trim and, when an engine is named, the feature stages.

    The feature stages (denoise -> cluster -> taxonomy -> table) run only when `engine`
    is given, so a local QC run stays engine-free. `engine_runner`/`engine_finder` exist
    so tests can drive the stages without a real vsearch binary.
    """
    limits = thresholds or gate_module.Thresholds()
    out_dir = Path(out)
    (out_dir / QC_DIR).mkdir(parents=True, exist_ok=True)
    # RF-1: when the caller gives no identity reference, use the registered reference for
    # the marker, so a 16S run is checked against gsr-full and an ITS run against UNITE
    # without the caller naming it. A marker with no registered reference (COI, the
    # functional genes without one) keeps None, and the release then records no
    # comparability reference (the gate skips an unclaimed one).
    if identity_ref is None:
        from . import config as _config
        from .errors import ConfigError as _ConfigError
        from .qc import marker as _marker
        from .refs import taxonomy as _taxonomy

        _rules = _marker.rules_for(marker)
        if _rules is not None and _rules.reference:
            try:
                identity_ref = _taxonomy.resolve(_rules.reference, _config.DEFAULT_ROOT)
            except _ConfigError:
                identity_ref = None
    bundle = discover(source, study_accession=study_accession)

    outcomes: list[RunOutcome] = []
    verdicts: dict[str, QcVerdict] = {}
    # field -> run -> (value, source), for the study-level instrument rule below.
    declared: dict[str, dict[str, tuple[Any, Any]]] = {
        "platform": {},
        "chemistry": {},
        "instrument_model": {},
    }
    # Runs the operator took out of the release: a run whose QC warning the gate would
    # refuse, or a known-bad library. They are QC-ed as evidence, then leave the feature
    # path, exactly as a not-16S run does.
    excluded_runs: dict[str, str] = {
        accession: "excluded on request, not released" for accession in exclude_runs
    }
    per_run: dict[str, str] = {}
    counts: dict[str, int] = {}
    reads_by_run: dict[str, Path] = {}
    feature_inputs: dict[str, dict[str, Any]] = {}

    job_list = [
        _RunJob(
            files=files,
            out_dir=out_dir,
            max_reads=max_reads,
            table_max_reads=table_max_reads,
            do_trim=do_trim,
            do_merge=do_merge,
            force=force,
            method=method,
            marker=marker,
            identity_ref=Path(identity_ref) if identity_ref else None,
            identity_min=identity_min,
            threads=threads,
            thresholds=limits,
            qc_window=qc_window,
            qc_mismatches=qc_mismatches,
            qc_error_rate=qc_error_rate,
            qc_anchor_tolerance=qc_anchor_tolerance,
            lead_trim=lead_trim,
            max_ee=max_ee,
            min_quality=min_quality,
            merge_min_overlap=merge_min_overlap,
            merge_mismatches=merge_mismatches,
            merge_error_rate=merge_error_rate,
        )
        for files in bundle.run_files
    ]
    payloads = _run_jobs(job_list, max(1, jobs))

    for files, payload in zip(bundle.run_files, payloads, strict=True):
        if payload.get("unreadable"):
            excluded_runs[files.accession] = f"the reads could not be read: {payload['unreadable']}"
            continue
        report_path = out_dir / QC_DIR / f"{files.accession}.json"
        trimmed_path = out_dir / TRIM_DIR / f"{files.accession}.trimmed.fastq.gz"
        merged_path = out_dir / MERGED_DIR / f"{files.accession}.merged.fastq.gz"

        verdict = QcVerdict.model_validate(payload["verdict"])
        if region:
            # A region the paper states overrides a region inferred from a primer that may be
            # one end of a pair. Two groups became one table on PRJDB37667 this way: 341F alone
            # was read as V3 while the library is 341F/805R, which is V3-V4.
            verdict = verdict.model_copy(
                update={"subfragment": region, "subfragment_source": "declared"}
            )
        verdicts[files.accession] = verdict
        # What the archive declares about the instrument, and where each value came from, so
        # the study can be judged as a whole below.
        fields = (payload.get("metadata") or {}).get("fields") or {}
        for name, field in fields.items():
            if name in ("platform", "chemistry", "instrument_model"):
                declared[name][files.accession] = (field.get("value"), field.get("source"))
        # A run that is not 16S is another marker (an ITS library beside a 16S library in one
        # study). It is tossed: it cannot be denoised against a 16S reference, it must not
        # share a table with 16S runs, and it must not sink the study's gate. The call has to
        # be explicit (`not_16S`); `unknown` is kept, because no confident call is not
        # evidence that a run is not 16S.
        run_marker = payload["identity"].get("marker", "16S")
        if payload["identity"]["call"] == f"not_{run_marker}":
            excluded_runs[files.accession] = (
                f"not {run_marker} by {payload['identity']['method']} "
                f"({float(payload['identity'].get('rate') or 0.0):.1%} of reads matched)"
            )
        per_run[files.accession] = str(report_path)
        if files.read_count is not None:
            counts[files.accession] = files.read_count

        trim_section = payload.get("trim") or {}
        validation = trim_section.get("validation") or {}
        merge_section = payload.get("merge") or {}
        merge_stats_payload = merge_section.get("stats") or {}
        if not merge_stats_payload:
            sidecar = merged_path.parent / f"{files.accession}.merge.json"
            if sidecar.exists():
                merge_stats_payload = formats.read_json(sidecar)
            elif merged_path.exists():
                # Merged files from before the sidecar existed. Measure the rate once from the
                # files, so a resumed run answers the same question as a fresh one instead of
                # defaulting to trimmed reads and building a different table.
                rate = _merge_rate_of(merged_path, files.files[0])
                if rate is not None:
                    merge_stats_payload = {"merged_rate": rate}
                    formats.write_json(sidecar, {"merged_rate": rate, "measured": "from files"})
        outcomes.append(
            RunOutcome(
                run_accession=files.accession,
                files=tuple(str(path) for path in files.files),
                read_count=files.read_count,
                identity_call=payload["identity"]["call"],
                identity_method=payload["identity"]["method"],
                primer_state=payload["primer_state"],
                gate_passed=bool(payload["gate"]["passed"]),
                failed_checks=tuple(
                    check["name"]
                    for check in payload["gate"]["checks"]
                    if check["status"] == "fail"
                ),
                report_path=str(report_path),
                trimmed_path=str(trimmed_path) if trimmed_path.exists() else None,
                trim_validation_passed=validation.get("passed"),
                merged_path=str(merged_path) if merged_path.exists() else None,
                merge_rate=merge_stats_payload.get("merged_rate"),
            )
        )

        # The feature stages read the merged reads only when merging kept most of them;
        # otherwise the trimmed reads, so a low merge rate cannot starve the feature floor.
        chosen = _feature_reads_for(
            feature_reads_mode,
            merged_path,
            trimmed_path,
            files.files[0],
            merge_stats_payload.get("merged_rate"),
        )
        reads_by_run[files.accession] = chosen
        feature_inputs[files.accession] = {
            "input": ("merged" if chosen == merged_path else
                      "trimmed" if chosen == trimmed_path else "original"),
            "merge_rate": merge_stats_payload.get("merged_rate"),
            "mode": feature_reads_mode,
        }

    if not reads_by_run and bundle.run_files and not excluded_runs:
        # Every run was excluded or its reads were unreadable. Continuing here produced a run
        # that exited 0 with stages discover/qc/trim and no table, which reads like success.
        raise ConfigError(
            f"no reads reached the feature stages ({len(bundle.run_files)} run(s) discovered); "
            "every run was excluded or its reads were unreadable")
    # The tossed runs leave the feature path and the cohort: what remains is what is judged,
    # grouped and released.
    for accession in excluded_runs:
        reads_by_run.pop(accession, None)
    cohort = cohort_report(
        [verdict for accession, verdict in verdicts.items() if accession not in excluded_runs]
    )

    # The run-level notes are gathered here, so the instrument-fill, region and figure
    # blocks below can add to them.
    notes: list[str] = list(evidence_lines(cohort)) if cohort.total_runs > 1 else []

    # Instrument leniency (Rue, 2026-09-15). Archives usually declare the instrument once for
    # a study, and a run whose own record is silent, or whose read fingerprint reads a little
    # differently, should not be grouped apart from the rest of its study for that. So: when
    # every run that declares an instrument declares the same one, a run that declares nothing
    # takes it, recorded as a fill and never as a declared value. A genuine disagreement
    # between two declared values is left alone, because that one is real.
    filled: dict[str, list[str]] = {}
    for field_name, verdict_field in (("platform", "platform"), ("chemistry", "chemistry")):
        declared_values = {
            value
            for value, source in declared[field_name].values()
            if value and str(source).lower().startswith("archive")
        }
        if len(declared_values) != 1:
            continue
        study_value = next(iter(declared_values))
        for accession, verdict in verdicts.items():
            value, source = declared[field_name].get(accession, (None, None))
            if value or (source and str(source).lower().startswith("archive")):
                continue
            if getattr(verdict, verdict_field) == study_value:
                continue
            setattr(verdict, verdict_field, study_value)
            filled.setdefault(accession, []).append(f"{verdict_field}={study_value}")
    for accession, what in filled.items():
        notes.append(
            f"{accession}: the study declares one instrument, so "
            + ", ".join(what)
            + " was taken from it (filled, not declared per run)"
        )
        stored_path = per_run.get(accession)
        if stored_path and Path(stored_path).exists():
            report = formats.read_json(Path(stored_path))
            report["verdict"] = verdicts[accession].model_dump(mode="json")
            report["instrument_fill"] = filled[accession]
            formats.write_json(Path(stored_path), report)

    # The read-level 16S filter (opt-in; the batch turns it on). A run-level check answers
    # "is this run 16S", not "is this read 16S": a multilocus library passes the run check
    # while carrying ITS, 18S or COI reads, and those become features of their own if they
    # reach the denoiser. The legacy tree removed them for exactly this reason.
    read_filter_summary: dict[str, Any] | None = None
    if read_filter and identity_ref is not None and reads_by_run:
        filtered_stats: dict[str, dict[str, Any]] = {}
        for accession, path in list(reads_by_run.items()):
            target = out_dir / "filtered" / f"{accession}.16s.fastq.gz"
            try:
                filtered_stats[accession] = identity.filter_reads_to_16s(
                    path,
                    udb=identity_ref,
                    out_path=target,
                    min_identity=identity_min,
                    threads=threads,
                    runner=read_filter_runner,
                    tmp_dir=out_dir / "tmp" / accession,
                )
            except Exception as error:  # noqa: BLE001 - unfiltered reads beat no run
                notes.append(
                    f"{accession}: the read-level 16S filter failed ({type(error).__name__}); "
                    "the unfiltered reads were kept"
                )
                continue
            stats = filtered_stats[accession]
            if int(stats["kept"]) == 0:
                # Nothing survived the filter, so the unfiltered reads stay: a run that is
                # 16S by the run-level check but not by a per-read one is a run we cannot
                # denoise, and an empty file would fail the engine instead of being recorded.
                notes.append(
                    f"{accession}: read-level 16S filter kept no reads "
                    f"({stats.get('note', 'no reads aligned')}); the unfiltered reads were kept"
                )
                continue
            # The filter removes its own output when it dropped nothing (a full second copy of
            # the reads is not worth the disk) and returns the path to use instead. Taking the
            # returned path is the contract; assuming the filtered name pointed the engine at a
            # file that no longer existed and dada2 stopped with "input file missing" on every
            # run whose reads were already all 16S (PRJDB6782, 133 of 233 runs, 2026-09-19).
            reads_by_run[accession] = Path(str(stats.get("output") or target))
        if filtered_stats:
            kept = sum(int(stats["kept"]) for stats in filtered_stats.values())
            total = sum(int(stats["reads"]) for stats in filtered_stats.values())
            lost = sorted(
                accession
                for accession, stats in filtered_stats.items()
                if float(stats["share"]) < 1.0
            )
            notes.append(
                f"read-level 16S filter: {kept} of {total} read(s) kept ({kept / total:.1%}); "
                f"{len(lost)} run(s) lost reads that are not 16S"
            )
            read_filter_summary = {
                "method": "vsearch --usearch_global, reads kept when they align at "
                f"{identity_min:.2f} identity",
                "reference": str(identity_ref),
                "reads": total,
                "kept": kept,
                "share": round(kept / total, 4) if total else 0.0,
                "runs": {accession: stats for accession, stats in sorted(filtered_stats.items())},
            }

    # Region coverage, said out loud. A run whose region came back unknown carries the reason
    # in its `region_span` note, but nothing surfaced it, which is how a study reached a
    # published table with the region known for 0% of its runs and its method groups split by
    # a chemistry guess instead. So the reasons are collected here and stated.
    region_missing: dict[str, int] = {}
    for accession, verdict in verdicts.items():
        if verdict.subfragment:
            continue
        note = ""
        stored_path = per_run.get(accession)
        if stored_path and Path(stored_path).exists():
            span = formats.read_json(Path(stored_path)).get("region_span") or {}
            note = str(span.get("note") or span.get("reason") or "").strip()
        key = note or "no region evidence recorded"
        region_missing[key] = region_missing.get(key, 0) + 1
    if region_missing:
        total = len(verdicts)
        unknown = sum(region_missing.values())
        notes.append(
            f"region unknown for {unknown} of {total} run(s) "
            f"({unknown / total:.0%}); reasons: "
            + "; ".join(f"{count} x {reason}" for reason, count in sorted(region_missing.items()))
        )

    # The filter parameters each run's reads will be denoised with, read off that run's own
    # quality profile (qc/filters.py). Only DADA2 takes them; the vsearch path has no
    # equivalent knob. A run whose reads cannot be re-read keeps DADA2's defaults and says so.
    feature_filters: dict[str, FilterChoice] = {}
    if engine == "dada2":
        for accession, path in reads_by_run.items():
            try:
                feature_filters[accession] = choose_filter(
                    read_stats(path, max_reads=job_list[0].max_reads if job_list else 10_000)
                )
            except Exception as error:  # noqa: BLE001 - a missing profile is not a failed run
                feature_filters[accession] = FilterChoice(
                    trunc_len=0,
                    max_ee=2.0,
                    trunc_q=2,
                    min_len=20,
                    reason=f"reads could not be profiled ({type(error).__name__}), no truncation",
                )

    # A feature table compares exact sequences across its samples, so its runs must agree on
    # one truncation length (qc/filters.py:table_truncation). The length is chosen per method
    # group, because that is the unit that shares a table, and the decision travels with the
    # manifest so a reader can see which method produced the table and what the others cost.
    effective_filters: dict[str, FilterChoice] = {}
    truncation_record: dict[str, Any] = {}
    if feature_filters:
        if cohort.mixed:
            groups: dict[str, Any] = {}
            split = table_groups(verdicts.values())
            ids = group_ids(list(split))
            for method_key, accessions_in_group in split.items():
                subset_filters = {
                    accession: feature_filters[accession]
                    for accession in accessions_in_group
                    if accession in feature_filters
                }
                chosen, decision = table_truncation(subset_filters)
                effective_filters.update(chosen)
                groups[ids[method_key]] = decision
            truncation_record = {"scope": "method group", "groups": groups}
        else:
            effective_filters, decision = table_truncation(feature_filters)
            truncation_record = {"scope": "study", "groups": {"study": decision}}
    shared_trunc = {
        accession: choice.trunc_len for accession, choice in effective_filters.items()
    }

    # A figure a person can read at a glance: the read-length distribution before and after
    # trimming, with the truncation length this run will be denoised at marked on it. Written
    # as SVG (qc/figures.py) because neither machine has a plotting library installed.
    figures: dict[str, str] = {}
    for accession, path in reads_by_run.items():
        choice = feature_filters.get(accession)
        try:
            after = read_stats(path, max_reads=job_list[0].max_reads if job_list else 10_000)
        except Exception:  # noqa: BLE001 - a figure is not worth a failed run
            continue
        stored_path = per_run.get(accession)
        before_payload = None
        if stored_path and Path(stored_path).exists():
            before_payload = formats.read_json(Path(stored_path)).get("reads")
        if not before_payload:
            continue
        figure_path = out_dir / QC_DIR / f"{accession}.trimming.svg"
        figure_path.parent.mkdir(parents=True, exist_ok=True)
        formats.write_text(
            figure_path,
            trimming_svg(
                ReadStats(**before_payload),
                after,
                title=f"{accession}: read length before and after trimming",
                trunc_len=shared_trunc.get(accession) or None,
                footer=(getattr(choice, "reason", "") or "")[:120],
            ),
        )
        figures[accession] = str(figure_path)
    if figures:
        notes.append(f"trimming figures written for {len(figures)} run(s) under {QC_DIR}/")

    def _feature_stages(
        engine_name: str, subset: dict[str, Path], target: Path
    ) -> features.FeatureRun:
        group_filters = (
            {
                accession: effective_filters[accession]
                for accession in subset
                if accession in effective_filters
            }
            if effective_filters
            else None
        )
        return features.run_feature_stages(
            subset,
            target,
            engine=engine_name,
            taxonomy_ref=taxonomy_ref,
            mode=table_mode,
            identity=cluster_identity,
            min_feature_size=min_feature_size,
            sintax_cutoff=sintax_cutoff,
            table_format=table_format,
            keep_intermediates=keep_intermediates,
            force=force,
            runner=engine_runner,
            finder=engine_finder,
            threads=threads,
            filters=group_filters,
            with_tree=True,
        )

    # A study that mixes methods gets one feature run per method group, under `groups/`, so
    # runs that are not comparable never share an ASV. A single-method study is unchanged.
    feature_run: features.FeatureRun | None = None
    group_runs: dict[str, features.FeatureRun] = {}
    group_tables: dict[str, str] = {}
    if engine is not None and not reads_by_run:
        not16s_n = sum(1 for why in excluded_runs.values() if why.startswith("not 16S"))
        other_n = len(excluded_runs) - not16s_n
        if not16s_n and not other_n:
            notes.append(
                "every run was excluded as not 16S: no 16S reads to denoise, feature stages skipped"
            )
        elif other_n and not not16s_n:
            notes.append(
                f"every run was excluded before denoising ({other_n} unreadable or on request): "
                "no reads to denoise, feature stages skipped"
            )
        else:
            notes.append(
                f"every run was excluded ({not16s_n} not 16S, {other_n} unreadable or on request): "
                "no reads to denoise, feature stages skipped"
            )
    if engine is not None and reads_by_run:
        if cohort.mixed:
            split = table_groups(verdicts.values())
            ids = group_ids(list(split))
            for method_key, accessions_in_group in split.items():
                subset = {
                    accession: reads_by_run[accession]
                    for accession in accessions_in_group
                    if accession in reads_by_run
                }
                if not subset:
                    continue
                group_id = ids[method_key]
                group_runs[group_id] = _feature_stages(
                    engine, subset, out_dir / "groups" / _slug(group_id)
                )
                recorded = group_runs[group_id].artifacts.get("counts")
                if recorded:
                    group_tables[group_id] = recorded
        else:
            feature_run = _feature_stages(engine, reads_by_run, out_dir)
    if reads_by_run and os.environ.get("AMPFLOW_PROGRESS") == "1":
        # Progress goes to stderr only when the caller asked for it, so --json stays parseable
        # and a redirected run can still be followed with AMPFLOW_PROGRESS=1.
        print(f"feature stage: {len(reads_by_run)} sample(s), engine {engine or 'auto'}, "
              f"threads {threads}", file=sys.stderr, flush=True)
    stages = ["discover", "qc"] + (["trim"] if do_trim else [])
    if do_merge and any(len(files.files) >= 2 for files in bundle.run_files):
        stages.append("merge")
    if feature_run is not None:
        stages.extend(feature_run.stages)
        feature_run.read_source = _read_source_label(reads_by_run)
    # A stage with nothing on disk is not done, whatever the run believes.
    missing_stages = (
        ["table"] if "table" in stages and not _table_stage_wrote_a_table(out_dir) else []
    )
    if missing_stages:
        stages = [stage for stage in stages if stage not in missing_stages]
    for group_run in group_runs.values():
        group_run.read_source = _read_source_label(reads_by_run)
    if excluded_runs:
        not16s = sorted(a for a, why in excluded_runs.items() if why.startswith("not 16S"))
        requested = sorted(a for a, why in excluded_runs.items() if not why.startswith("not 16S"))
        if not16s:
            notes.append(
                f"{len(not16s)} run(s) excluded as not 16S and not released: " + ", ".join(not16s)
            )
        if requested:
            notes.append(
                f"{len(requested)} run(s) excluded on request and not released: "
                + ", ".join(requested)
            )
    if missing_stages:
        notes.append(
            "stage(s) with nothing on disk, not recorded as done: " + ", ".join(missing_stages)
        )
    if group_runs:
        notes.append(
            f"{len(group_runs)} method group(s): one feature table each under groups/"
            " (runs in different groups never share an ASV)"
        )
    if feature_run is not None:
        notes.append(
            f"feature table: {feature_run.features} features x {feature_run.samples} "
            f"samples via {feature_run.engine} "
            f"({feature_run.mode}, {feature_run.read_source} reads)"
        )
        if feature_run.features == 0:
            notes.append(
                "feature table is empty (0 features); check --min-feature-size and the read count"
            )
    # Batch effects: everything that could make two runs differ for a technical reason.
    source_run = feature_run or next(iter(group_runs.values()), None)
    if source_run is not None and source_run.sample_names_unmapped:
        notes.append(
            f"{source_run.sample_names_unmapped} table column(s) carried a name the engine "
            "invented; they were matched to runs by position"
        )
    if source_run is not None:
        if source_run.tree:
            notes.append(
                f"tree: {source_run.tree_method} "
                f"(mafft {source_run.tree_versions.get('mafft') or '?'}, "
                f"fasttree {source_run.tree_versions.get('fasttree') or '?'})"
            )
        elif source_run.tree_skipped:
            notes.append(
                f"no tree: {source_run.tree_skipped} "
                "(the table and the counts are unaffected; UniFrac-style analyses need one)"
            )

    # The reference policy (RF-1): a comparability reference (full length, used for the
    # alignment identity check) is recorded separately from the region/taxonomy reference,
    # each with its hash, so a release states what it can be compared against.
    comparability_ref = Path(identity_ref) if identity_ref else None
    comparability_sha = (
        formats.sha256_file(comparability_ref)
        if comparability_ref is not None and comparability_ref.is_file()
        else None
    )
    processing: dict[str, Any] = {
        "pipeline_version": __version__,
        "tool_versions": _tool_versions(),
        "engine": source_run.engine if source_run else None,
        "engine_version": source_run.engine_version if source_run else None,
        "mode": source_run.mode if source_run else None,
        "identity": source_run.identity if source_run else None,
        # The marker the run was processed as (16S, ITS, ...). Recorded so a release can be
        # labelled without re-reading the run's QC payload, and so a mixed corpus can tell
        # a fungal ITS study from a bacterial 16S one at the release level.
        # `FeatureRun.identity` is the clustering identity (a float), not the QC identity
        # call, so the marker comes from the value this pipeline processed the runs as. Runs
        # that were another marker never reach here: they are excluded above.
        "marker": marker if source_run else None,
        "min_feature_size": source_run.min_feature_size if source_run else None,
        "reference": source_run.reference if source_run else None,
        "reference_sha256": source_run.reference_sha256 if source_run else None,
        "comparability_reference": str(comparability_ref) if comparability_ref else None,
        "comparability_reference_sha256": comparability_sha,
        "sintax_cutoff": source_run.sintax_cutoff if source_run else None,
        "chimera_rate": source_run.chimera_rate if source_run else None,
        "chimera_method": source_run.chimera_method if source_run else None,
        "sintax_randseed": 42,
        # What each run's reads were filtered with before denoising, and why. The truncation
        # length is shared by the tables the run belongs to, and `truncation` records the
        # choice, the per-run lengths and the alternatives that lost.
        "feature_inputs": feature_inputs or None,
        "filters": {
            accession: choice.as_dict() for accession, choice in effective_filters.items()
        },
        "truncation": truncation_record or None,
        "region_unknown": region_missing or None,
        "read_filter": read_filter_summary,
        "tree": None
        if source_run is None or not source_run.tree
        else {
            "method": source_run.tree_method,
            "versions": dict(source_run.tree_versions),
            "alignment": source_run.alignment,
            "tree": source_run.tree,
        },
        "tree_skipped": None if source_run is None else source_run.tree_skipped,
        "read_source": source_run.read_source if source_run else None,
        "thresholds": {
            "min_marker_rate": limits.min_marker_rate,
            "min_reads": limits.min_reads,
            "phix_fail": limits.phix_fail,
            "adapter_warn": limits.adapter_warn,
            "q30_warn": limits.q30_warn,
            "n_rate_warn": limits.n_rate_warn,
            "poly_g_warn": limits.poly_g_warn,
        },
        "method_groups": [key.label for key in cohort.groups],
    }
    kept_outcomes = [outcome for outcome in outcomes if outcome.run_accession not in excluded_runs]
    # A study whose every run was excluded as not 16S has nothing to release, so it is not a
    # passing run. A study with no runs at all is unchanged (nothing failed).
    kept_passed = (
        all(outcome.gate_passed for outcome in kept_outcomes)
        if (kept_outcomes or not outcomes)
        else False
    )

    manifest = RunManifest(
        study_accession=bundle.study.accession,
        processing=processing,
        stages=stages,
        artifacts={accession: path for accession, path in per_run.items()},
        tool_versions=_tool_versions(),
        exit_status=0 if kept_passed and not missing_stages else 1,
        created_at=datetime.now(timezone.utc),
        per_run=per_run,
        read_inputs={accession: str(path) for accession, path in reads_by_run.items()},
        verdicts=verdicts,
        counts=counts,
        thresholds={
            "min_marker_rate": limits.min_marker_rate,
            "phix_fail": limits.phix_fail,
            "adapter_warn": limits.adapter_warn,
        },
        cohorts=[key.label for key in cohort.groups],
        excluded_runs=excluded_runs,
        group_tables=group_tables,
        notes=notes,
        feature_table=None
        if feature_run is None
        else FeatureTable.model_validate(feature_run.to_json()),
    )
    # The alignment scratch (UC files and sampled reads for the identity and span checks) lives
    # in the run directory now, so it is on the filesystem that was sized for the job. It is
    # scratch: removed unless the caller asked to keep intermediates.
    if not keep_intermediates:
        scratch = out_dir / "tmp"
        if scratch.is_dir():
            import shutil as _shutil

            _shutil.rmtree(scratch, ignore_errors=True)

    formats.write_text(out_dir / MANIFEST_NAME, manifest.model_dump_json(indent=2))
    formats.write_json(out_dir / FOOTPRINT_NAME, {"bytes": formats.footprint(out_dir)})
    return PipelineResult(out=out_dir, bundle=bundle, manifest=manifest, outcomes=tuple(outcomes))


def read_manifest(out: str | Path) -> RunManifest:
    """Load the manifest written by `run_pipeline`."""
    return RunManifest.model_validate_json(
        formats.read_text(formats.resolve_json(Path(out) / MANIFEST_NAME))
    )
