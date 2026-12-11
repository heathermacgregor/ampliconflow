"""ampflow command line interface."""

from __future__ import annotations

import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import click

from . import __version__, advice, presets, resources
from .config import Settings, resolve_config
from .errors import AmpliconflowError
from .refs import taxonomy as taxonomy_refs


def _manifest_path(out: Path) -> Path:
    """The run manifest's real name: plain, or gzipped when it passed the size threshold."""
    from .storage import formats

    return formats.resolve_json(Path(out) / "manifest.json")


def _table_reads(value: str) -> int | None:
    """`--table-reads`: "full"/"all" writes every read; otherwise the integer cap.

    The QC sampling cap and the table depth are separate on purpose: truncating the table
    is a head slice, not a subsample.
    """
    text = (value or "full").strip().lower()
    if text in ("full", "all", "none", ""):
        return None
    try:
        return int(text)
    except ValueError as error:
        raise click.BadParameter(f"expected 'full' or an integer, got {value!r}") from error

# Redirected output is block-buffered, which made a long run look dead: the log stayed empty
# until the buffer filled. Line buffering makes progress visible where it is needed most.
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(line_buffering=True)
    except (AttributeError, ValueError):
        pass

@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, prog_name="ampflow")
@click.option("--root", type=click.Path(path_type=str), default=None, help="State root directory")
@click.option(
    "--tmp-dir",
    type=click.Path(path_type=str),
    default=None,
    envvar="AMPLICONFLOW_TMP_DIR",
    help="Scratch directory (default: <system temp>/ampliconflow)",
)
@click.option(
    "--config",
    "config_path",
    type=click.Path(path_type=str),
    default=None,
    help="Config file (default: $XDG_CONFIG_HOME/ampliconflow/config.toml)",
)
@click.option(
    "--preset",
    type=click.Choice(presets.names()),
    default=None,
    help="Settings preset; 'auto' reads the machine (default: auto)",
)
@click.option("--no-cache", is_flag=True, default=False, help="Bypass the local metadata cache")
@click.option("--json", "as_json", is_flag=True, default=False, help="Machine-readable output")
@click.option("-v", "--verbose", count=True, help="Increase verbosity")
@click.pass_context
def main(ctx, root, tmp_dir, config_path, preset, no_cache, as_json, verbose):
    """ampliconflow: find, process and analyse amplicon studies."""
    ctx.obj = resolve_config(
        config_path=config_path,
        preset=preset,
        root=root,
        tmp_dir=tmp_dir,
        no_cache=no_cache,
        verbose=verbose,
        as_json=as_json,
    )


@main.command()
@click.argument("query", required=False)
@click.option("--gene", default=None, help="Target gene, e.g. 16S (matched in the text)")
@click.option("--region", default=None, help="Subfragment/V-region, e.g. V4")
@click.option("--env", "environment", default=None, help="Environment, e.g. soil")
@click.option("--geo", default=None, help="Country or place name, e.g. USA or Sweden")
@click.option("--geo-near", default=None, help="lat,lon centre for a radius search")
@click.option("--radius-km", type=float, default=None)
@click.option("--years", default=None, help="Year range, e.g. 1990-2023")
@click.option("--platform", default=None, help="Platform or model, e.g. illumina-miseq")
@click.option(
    "--source",
    type=click.Choice(["ena", "sra", "all"]),
    default="ena",
    show_default=True,
    help="Archive to search; 'all' merges ENA and SRA",
)
@click.option("--min-samples", type=int, default=None, help="Minimum samples per study")
@click.option("--limit", type=int, default=5000, show_default=True, help="ENA runs to scan")
@click.option("--max-studies", type=int, default=50, show_default=True, help="Studies to print")
@click.option(
    "--all",
    "scan_all",
    is_flag=True,
    default=False,
    help="Walk the whole amplicon archive by date slices, not one capped window",
)
@click.pass_obj
def find(
    cfg,
    query,
    gene,
    region,
    environment,
    geo,
    geo_near,
    radius_km,
    years,
    platform,
    min_samples,
    limit,
    max_studies,
    scan_all,
    source,
):
    """Search ENA for studies matching a filter.

    By default this reads one capped window of amplicon runs (`--limit`). With `--all` it
    walks the whole archive in date slices instead, because ENA cannot be paged. A place
    filter is pushed to ENA as a `country` wildcard; a radius filter brings the coordinates
    back and measures distance here. The matches are a prefilter, not a confirmed call.
    """
    from .cache import MetadataCache
    from .catalog.query import GeoFilter, Query, parse, parse_years
    from .sources.ena import ENASource
    from .sources.raw import RawStore
    from .sources.sra import SRASource

    spec = parse(query) if query else Query()
    if gene:
        spec.target_gene = gene
    if region:
        spec.region = region
    if environment:
        spec.environment = environment
    if platform:
        spec.platform = platform
    if years:
        spec.years = parse_years(years)
    if min_samples is not None:
        spec.min_samples_per_study = min_samples
    if geo or geo_near or radius_km is not None:
        near = None
        if geo_near:
            latitude, _, longitude = geo_near.partition(",")
            try:
                near = (float(latitude), float(longitude))
            except ValueError as error:
                raise click.ClickException(f"bad --geo-near {geo_near!r}; use lat,lon") from error
        spec.geo = GeoFilter(place=geo, near=near, radius_km=radius_km)
    if radius_km is not None and spec.geo.near is None:
        raise click.ClickException("--radius-km needs --geo-near lat,lon")

    cache = (
        MetadataCache(cfg.path("cache"), ttl_days=cfg.cache_ttl_days) if cfg.cache_enabled else None
    )
    # One archive, or both merged and deduplicated by the BioProject the two share (`all`).
    if source == "sra":
        result = SRASource(cache=cache, raw=RawStore(cfg.path("raw"))).search(
            spec, limit=limit, whole=scan_all
        )
    elif source == "all":
        merged = [
            ENASource(cache=cache, store=RawStore(cfg.path("raw"))).search(
                spec, limit=limit, whole=scan_all
            ),
            SRASource(cache=cache, raw=RawStore(cfg.path("raw"))).search(
                spec, limit=limit, whole=scan_all
            ),
        ]
        result = _merge_selections(merged)
    else:
        result = ENASource(cache=cache, store=RawStore(cfg.path("raw"))).search(
            spec, limit=limit, whole=scan_all
        )
    if cfg.as_json:
        click.echo(result.model_dump_json(indent=2))
        return
    samples = (
        sum(study.sample_count or 0 for study in result.studies)
        if scan_all
        else len(result.samples)
    )
    scope = "whole archive, by date slice" if scan_all else f"scanned up to {limit} runs"
    click.echo(f"{len(result.studies)} study(ies), {samples} sample(s) ({scope})")
    for study in result.studies[:max_studies]:
        title = (study.title or "")[:80]
        click.echo(
            f"  {study.accession:<16} samples {study.sample_count:<6} "
            f"{study.platform or '-':<16} {title}"
        )


@main.command()
@click.argument("target", required=False)
@click.option(
    "--reads",
    "reads_dir",
    type=click.Path(path_type=str),
    default=None,
    help="Directory of FASTQ reads (alternative to the positional target)",
)
@click.option(
    "--samplesheet",
    type=click.Path(path_type=str),
    default=None,
    help="TSV/CSV mapping sample -> r1[, r2]; paths are relative to the sheet",
)
@click.option(
    "--out",
    "out_dir",
    required=True,
    type=click.Path(path_type=str),
    help="Parent output directory; the pipeline organises its products under it",
)
@click.option(
    "--source", type=click.Choice(["local", "ena", "sra"]), default="local", show_default=True
)
@click.option(
    "--max-reads", type=int, default=2000, show_default=True, help="Reads sampled per run (QC)"
)
@click.option(
    "--table-reads",
    "table_reads",
    default="full",
    show_default=True,
    help="Reads written for the feature table: 'full' (every read) or an integer cap",
)
@click.option("--max-runs", type=int, default=None, help="Cap the runs ingested from a study (ENA)")
@click.option(
    "--strategy",
    "strategies",
    multiple=True,
    default=("AMPLICON",),
    show_default=True,
    help="With --source ena/sra, fetch only these library strategies; the rest are skipped "
    "before the download. Repeat to add one; --strategy '' fetches every strategy.",
)
@click.option(
    "--max-reads-per-run",
    type=int,
    default=20_000_000,
    show_default=True,
    help="With --source ena/sra, skip a run whose declared read count is above this "
    "(0 = no cap). Keeps a metagenome with an amplicon label out of the download.",
)
@click.option(
    "--download/--no-download",
    default=False,
    help="With --source ena, fetch the runs' reads before processing",
)
@click.option("--trim/--no-trim", default=True, show_default=True)
@click.option(
    "--merge/--no-merge",
    "merge_mates",
    default=True,
    show_default=True,
    help="Merge paired runs into one read per pair",
)
@click.option(
    "--leader/--no-leader",
    "lead_trim",
    default=None,
    help="Trim barcode and spacer leaders (default: only when the file looks barcoded)",
)
@click.option(
    "--max-ee",
    type=float,
    default=None,
    help="Quality-trim: cap the expected errors per read (opt-in)",
)
@click.option(
    "--min-quality",
    type=int,
    default=None,
    help="Quality-trim: cut a 3' base below this Phred score (opt-in)",
)
@click.option("--force", is_flag=True, default=False, help="Re-run stages whose artifacts exist")
@click.option(
    "--read-filter",
    is_flag=True,
    default=False,
    help="Keep only reads that align to the identity reference (drops ITS/18S/COI reads)",
)
@click.option(
    "--marker",
    default="16S",
    show_default=True,
    help="The marker the reads are expected to be (registered: 16S, ITS, 18S, 23S, COI, ...)",
)
@click.option(
    "--method",
    "s16_method",
    type=click.Choice(["auto", "primer", "signature", "alignment"]),
    default="auto",
    show_default=True,
)
@click.option(
    "--window", type=int, default=100, show_default=True, help="Bases searched per read end"
)
@click.option(
    "--mismatches", type=int, default=2, show_default=True, help="Substitutions per primer"
)
@click.option("--error-rate", type=float, default=0.10, show_default=True)
@click.option("--anchor-tolerance", type=int, default=5, show_default=True)
@click.option("--min-rate", type=float, default=0.5, show_default=True)
@click.option(
    "--min-marker-rate",
    "--min-16s-rate",
    "min_marker_rate",
    type=float,
    default=0.5,
    show_default=True,
    help="Minimum marker rate to pass the identity check (--min-16s-rate is a deprecated alias)",
)
@click.option("--min-reads", type=int, default=100, show_default=True)
@click.option("--phix-fail", type=float, default=0.01, show_default=True)
@click.option("--adapter-warn", type=float, default=0.05, show_default=True)
@click.option("--q30-warn", type=float, default=0.70, show_default=True)
@click.option("--n-rate-warn", type=float, default=0.01, show_default=True)
@click.option("--min-overlap", type=int, default=10, show_default=True)
@click.option("--merge-mismatches", type=int, default=10, show_default=True)
@click.option("--merge-error-rate", type=float, default=0.10, show_default=True)
@click.option(
    "--engine",
    type=click.Choice(["vsearch", "dada2"]),
    default=None,
    help="Run the feature stages (denoise -> table) with this engine",
)
@click.option("--taxonomy-ref", type=click.Path(path_type=str), default=None)
@click.option(
    "--identity-ref",
    "identity_ref",
    type=click.Path(path_type=str),
    default=None,
    help="Full-length 16S reference (name or UDB path) for the alignment identity check",
)
@click.option(
    "--identity-min",
    type=float,
    default=0.8,
    show_default=True,
    help="Alignment identity floor for the 16S detection check (publication: 0.9)",
)
@click.option("--table-mode", type=click.Choice(["asv", "otu"]), default="asv", show_default=True)
@click.option("--cluster-identity", type=float, default=0.97, show_default=True)
@click.option("--min-feature-size", type=int, default=8, show_default=True)
@click.option("--sintax-cutoff", type=float, default=0.80, show_default=True)
@click.option(
    "--feature-reads",
    type=click.Choice(["auto", "merged", "trimmed"]),
    default="auto",
    show_default=True,
    help="Reads for the feature stages; auto uses merged only when merging kept most",
)
@click.option(
    "--table-format",
    type=click.Choice(["parquet", "csv", "tsv"]),
    default="parquet",
    show_default=True,
    help="Count-table format; CSV/TSV are explicit exports (gzipped)",
)
@click.option("--threads", type=int, default=2, show_default=True, help="Threads per engine call")
@click.option("--jobs", type=int, default=1, show_default=True, help="Runs processed in parallel")
@click.option(
    "--keep-intermediates",
    is_flag=True,
    default=False,
    help="Keep the denoise uniques and the .uc mapping",
)
@click.option(
    "--strict", is_flag=True, default=False, help="Refuse to run when quality warnings fire"
)
@click.option(
    "--warnings/--no-warnings",
    "show_warnings",
    default=True,
    show_default=True,
    help="Print quality warnings for the chosen options",
)
@click.option(
    "--ignore-gate", is_flag=True, default=False, help="Do not fail the command when the gate fails"
)
@click.option(
    "--region",
    default=None,
    help="V-region stated by the paper or submitter (for example V3-V4); overrides the "
         "region inferred from primers",
)
@click.pass_obj
@click.option(
    "--exclude-run",
    "exclude_runs",
    multiple=True,
    metavar="ACCESSION",
    help="Leave this run out of the release (repeatable); it is still QC-ed as evidence",
)
def run(
    cfg,
    target,
    reads_dir,
    samplesheet,
    out_dir,
    source,
    max_reads,
    table_reads,
    max_runs,
    strategies,
    max_reads_per_run,
    download,
    trim,
    merge_mates,
    lead_trim,
    max_ee,
    min_quality,
    force,
    read_filter,
    exclude_runs,
    s16_method,
    marker,
    region,
    window,
    mismatches,
    error_rate,
    anchor_tolerance,
    min_rate,
    min_marker_rate,
    min_reads,
    phix_fail,
    adapter_warn,
    q30_warn,
    n_rate_warn,
    min_overlap,
    merge_mismatches,
    merge_error_rate,
    engine,
    taxonomy_ref,
    identity_ref,
    identity_min,
    table_mode,
    cluster_identity,
    min_feature_size,
    sintax_cutoff,
    table_format,
    feature_reads,
    threads,
    jobs,
    keep_intermediates,
    strict,
    show_warnings,
    ignore_gate,
):
    """Process local reads end to end: discover, QC, gate, trim, and the feature table.

    Options left at their default are filled from the resolved preset and config file; a
    value given on the command line always wins. Reads come from the positional target,
    --reads DIR, or --samplesheet FILE.
    """
    from click.core import ParameterSource

    from .pipeline import run_pipeline
    from .qc.gate import Thresholds

    ctx = click.get_current_context()
    base = cfg.settings

    def eff(name, value, fallback):
        """The CLI value when it was set, else the preset/config value."""
        if ctx.get_parameter_source(name) in (
            ParameterSource.COMMANDLINE,
            ParameterSource.ENVIRONMENT,
        ):
            return value
        return fallback

    settings = base.model_copy(
        update={
            "max_reads": eff("max_reads", max_reads, base.max_reads),
            "method": eff("s16_method", s16_method, base.method),
            "marker": eff("marker", marker, base.marker),
            "do_trim": eff("trim", trim, base.do_trim),
            "do_merge": eff("merge_mates", merge_mates, base.do_merge),
            "lead_trim": eff("lead_trim", lead_trim, base.lead_trim),
            "qc_window": eff("window", window, base.qc_window),
            "qc_mismatches": eff("mismatches", mismatches, base.qc_mismatches),
            "qc_error_rate": eff("error_rate", error_rate, base.qc_error_rate),
            "qc_anchor_tolerance": eff(
                "anchor_tolerance", anchor_tolerance, base.qc_anchor_tolerance
            ),
            "min_rate": eff("min_rate", min_rate, base.min_rate),
            "min_marker_rate": eff("min_marker_rate", min_marker_rate, base.min_marker_rate),
            "min_reads": eff("min_reads", min_reads, base.min_reads),
            "phix_fail": eff("phix_fail", phix_fail, base.phix_fail),
            "adapter_warn": eff("adapter_warn", adapter_warn, base.adapter_warn),
            "q30_warn": eff("q30_warn", q30_warn, base.q30_warn),
            "n_rate_warn": eff("n_rate_warn", n_rate_warn, base.n_rate_warn),
            "merge_min_overlap": eff("min_overlap", min_overlap, base.merge_min_overlap),
            "merge_mismatches": eff("merge_mismatches", merge_mismatches, base.merge_mismatches),
            "merge_error_rate": eff("merge_error_rate", merge_error_rate, base.merge_error_rate),
            "max_ee": eff("max_ee", max_ee, base.max_ee),
            "min_quality": eff("min_quality", min_quality, base.min_quality),
            "engine": eff("engine", engine, base.engine),
            "taxonomy_ref": eff("taxonomy_ref", taxonomy_ref, base.taxonomy_ref),
            "table_mode": eff("table_mode", table_mode, base.table_mode),
            "cluster_identity": eff("cluster_identity", cluster_identity, base.cluster_identity),
            "min_feature_size": eff("min_feature_size", min_feature_size, base.min_feature_size),
            "sintax_cutoff": eff("sintax_cutoff", sintax_cutoff, base.sintax_cutoff),
            "table_format": eff("table_format", table_format, base.table_format),
            "feature_reads": eff("feature_reads", feature_reads, base.feature_reads),
            "table_max_reads": eff("table_reads", _table_reads(table_reads), base.table_max_reads),
            "keep_intermediates": eff(
                "keep_intermediates", keep_intermediates, base.keep_intermediates
            ),
            "threads": eff("threads", threads, base.threads),
            "jobs": eff("jobs", jobs, base.jobs),
        }
    )

    ena_reads: Path | None = None
    if source == "ena":
        if not target:
            raise click.ClickException("--source ena needs a study accession")
        from .cache import MetadataCache
        from .download import download_study, select_runs
        from .ingest import ingest_study
        from .sources.ena import ENASource, looks_like_run
        from .sources.raw import RawStore

        response_cache = (
            MetadataCache(cfg.path("cache"), ttl_days=cfg.cache_ttl_days)
            if cfg.cache_enabled
            else None
        )
        source_ena = ENASource(cache=response_cache, store=RawStore(cfg.path("raw")))
        runs = None
        if looks_like_run(target):
            run = source_ena.run_by_accession(target)
            if run is None:
                raise click.ClickException(f"run {target} not found on ENA")
            click.echo(f"run {target}: {run.read_count or '?'} reads, {len(run.urls)} file(s)")
            runs = [run]
        else:
            summary = ingest_study(source_ena, target, Path(out_dir), max_runs=max_runs)
            click.echo(
                f"study {summary['study_accession']}: {summary['runs']} run(s), "
                f"{summary['samples']} sample(s)"
            )
            click.echo(f"  run table    {summary['runs_path']}")
            click.echo(f"  sample table {summary['samples_path']}")
            click.echo(f"  run bundles  {summary['bundles']} (every level kept raw)")
        if not download:
            click.echo("read-level stages (qc, trim, merge) need the FASTQ files; pass --download")
            return
        if runs is None:
            runs, skipped = select_runs(
                source_ena.fetch_runs(target),
                strategies=strategies,
                max_reads_per_run=max_reads_per_run,
                expected_marker=marker,
            )
            _report_skipped(target, skipped)
            if max_runs:
                runs = runs[:max_runs]
        if not runs:
            raise click.ClickException(f"no runs found for {target}")
        reads_dir_out = Path(out_dir) / "reads"
        transfer = download_study(runs, reads_dir_out, jobs=jobs)
        click.echo(
            f"downloaded {transfer['files']} file(s), {transfer['bytes']} bytes, "
            f"{transfer['skipped']} already present -> {reads_dir_out}"
        )
        if transfer["failed"]:
            detail = "; ".join(
                f"{item.get('url')}: {item.get('error')}"
                for item in (transfer.get("failed_samples") or [])[:3]
            )
            raise click.ClickException(
                f"{transfer['failed']} download(s) failed" + (f": {detail}" if detail else "")
            )
        if transfer["files"] == 0:
            raise click.ClickException(
                f"no reads downloaded for {target}: the source returned no FASTQ URLs, so there "
                f"is nothing to process (an upstream outage, or no downloadable amplicon reads)"
            )
        ena_reads = reads_dir_out
    if source == "sra":
        if not target:
            raise click.ClickException("--source sra needs a study or run accession")
        from .cache import MetadataCache
        from .download import download_study, select_runs
        from .sources.raw import RawStore
        from .sources.sra import SRASource
        from .sources.sra import looks_like_run as sra_looks_like_run

        response_cache = (
            MetadataCache(cfg.path("cache"), ttl_days=cfg.cache_ttl_days)
            if cfg.cache_enabled
            else None
        )
        source_sra = SRASource(cache=response_cache, raw=RawStore(cfg.path("raw")))
        runs = None
        if sra_looks_like_run(target):
            run = source_sra.run_by_accession(target)
            if run is None:
                raise click.ClickException(f"run {target} not found on SRA")
            click.echo(f"run {target}: {run.read_count or '?'} reads, {len(run.urls)} file(s)")
            runs = [run]
        else:
            study = source_sra.fetch_study(target)
            runs, skipped = select_runs(
                source_sra.fetch_runs(target),
                strategies=strategies,
                max_reads_per_run=max_reads_per_run,
                expected_marker=marker,
            )
            _report_skipped(target, skipped)
            click.echo(f"study {target}: {study.title or '(untitled)'}")
            click.echo(f"  {len(runs)} run(s) from SRA, reads resolved from the ENA mirror")
        if not download:
            click.echo("read-level stages (qc, trim, merge) need the FASTQ files; pass --download")
            return
        if max_runs:
            runs = runs[:max_runs]
        if not runs:
            raise click.ClickException(f"no runs found for {target}")
        reads_dir_out = Path(out_dir) / "reads"
        transfer = download_study(runs, reads_dir_out, jobs=jobs)
        click.echo(
            f"downloaded {transfer['files']} file(s), {transfer['bytes']} bytes, "
            f"{transfer['skipped']} already present -> {reads_dir_out}"
        )
        if transfer["failed"]:
            detail = "; ".join(
                f"{item.get('url')}: {item.get('error')}"
                for item in (transfer.get("failed_samples") or [])[:3]
            )
            raise click.ClickException(
                f"{transfer['failed']} download(s) failed" + (f": {detail}" if detail else "")
            )
        if transfer["files"] == 0:
            raise click.ClickException(
                f"no reads downloaded for {target}: the source returned no FASTQ URLs, so there "
                f"is nothing to process (an upstream outage, or no downloadable amplicon reads)"
            )
        ena_reads = reads_dir_out
    if source != "local" and ena_reads is None:
        raise click.ClickException(f"{source} ingest is not implemented yet (P2/P3)")

    source_arg = ena_reads or samplesheet or reads_dir or target
    if not source_arg:
        raise click.ClickException("give a reads directory, --reads DIR, or --samplesheet FILE")
    # A local root is a run directory holding `reads/`. Discovery does not recurse, so point it
    # at the reads directory when one is present, and keep the run directory's name as the study
    # accession, because a reads directory is named `reads` rather than the accession.
    local_study = None
    if source == "local" and ena_reads is None and samplesheet is None:
        candidate = Path(source_arg) / "reads"
        if candidate.is_dir():
            source_arg = candidate
            local_study = Path(target).name

    warnings = advice.warnings_for(settings, resources.detect())
    if show_warnings:
        for warning in warnings:
            colour = "red" if warning.level == "high" else "yellow"
            click.secho(f"{warning.level}: [{warning.code}] {warning.message}", fg=colour, err=True)
    if strict and warnings:
        raise click.ClickException(f"{len(warnings)} quality warning(s); refusing under --strict")

    from .qc.marker import resolve_marker

    try:
        marker_name = resolve_marker(settings.marker).label
    except AmpliconflowError as error:
        raise click.ClickException(str(error)) from error
    taxonomy_ref_value = settings.taxonomy_ref
    identity_ref_value = None
    try:
        if taxonomy_ref_value:
            taxonomy_ref_value = str(taxonomy_refs.resolve(taxonomy_ref_value, cfg.root))
        if identity_ref is not None:
            identity_ref_value = str(taxonomy_refs.resolve(identity_ref, cfg.root))
        result = run_pipeline(
            source_arg,
            Path(out_dir),
            # A pipeline run names its study; a downloaded reads dir would otherwise be
            # called after the dir (`reads`), losing the accession. Use the one we fetched.
            study_accession=target if source in ("ena", "sra") else local_study,
            max_reads=settings.max_reads,
            marker=marker_name,
            region=region,
            do_trim=settings.do_trim,
            do_merge=settings.do_merge,
            force=force,
            method=settings.method,
            identity_ref=identity_ref_value,
            identity_min=identity_min,
            read_filter=read_filter,
            thresholds=Thresholds(
                min_marker_rate=settings.min_marker_rate,
                min_reads=settings.min_reads,
                phix_fail=settings.phix_fail,
                adapter_warn=settings.adapter_warn,
                q30_warn=settings.q30_warn,
                n_rate_warn=settings.n_rate_warn,
            ),
            qc_window=settings.qc_window,
            qc_mismatches=settings.qc_mismatches,
            qc_error_rate=settings.qc_error_rate,
            qc_anchor_tolerance=settings.qc_anchor_tolerance,
            lead_trim=settings.lead_trim,
            max_ee=settings.max_ee,
            min_quality=settings.min_quality,
            merge_min_overlap=settings.merge_min_overlap,
            merge_mismatches=settings.merge_mismatches,
            merge_error_rate=settings.merge_error_rate,
            engine=settings.engine,
            taxonomy_ref=taxonomy_ref_value,
            table_mode=settings.table_mode,
            cluster_identity=settings.cluster_identity,
            exclude_runs=tuple(exclude_runs),
            min_feature_size=settings.min_feature_size,
            sintax_cutoff=settings.sintax_cutoff,
            table_format=settings.table_format,
            feature_reads_mode=settings.feature_reads,
            table_max_reads=settings.table_max_reads,
            keep_intermediates=settings.keep_intermediates,
            jobs=settings.jobs,
            threads=settings.threads,
        )
    except AmpliconflowError as error:
        raise click.ClickException(str(error)) from error
    if cfg.as_json:
        click.echo(json.dumps(_run_summary(result), indent=2, default=str))
        if not result.passed and not ignore_gate:
            raise SystemExit(1)
        return
    click.echo(f"study {result.manifest.study_accession}: {len(result.outcomes)} run(s)")
    for outcome in result.outcomes:
        state = "pass" if outcome.gate_passed else "FAIL"
        extra = ""
        if outcome.trimmed_path:
            extra += f"  trimmed={outcome.trimmed_path}"
        if outcome.merged_path:
            rate = "" if outcome.merge_rate is None else f" ({outcome.merge_rate:.0%} merged)"
            extra += f"  merged={outcome.merged_path}{rate}"
        click.echo(
            f"  {outcome.run_accession:<16} {state:<4} {outcome.identity_call} via "
            f"{outcome.identity_method}, primers {outcome.primer_state}, "
            f"reads {outcome.read_count}{extra}"
        )
        if outcome.failed_checks:
            click.echo(f"    failed: {', '.join(outcome.failed_checks)}")
    for line in result.manifest.notes:
        click.echo(f"cohorts: {line}")
    if result.manifest.feature_table is not None:
        feature = result.manifest.feature_table
        click.echo(
            f"feature table: {feature.features} features x {feature.samples} samples via "
            f"{feature.engine} ({feature.mode}, {feature.read_source} reads); "
            f"counts -> {feature.artifacts.get('counts')}"
        )
        if feature.features == 0:
            click.secho(
                "warning: the feature table is empty (0 features); "
                "check --min-feature-size and the read count",
                fg="yellow",
                err=True,
            )
    else:
        # A run that produced no table is not a successful run, however clean the QC was.
        click.secho(
            "no feature table was produced: the denoise stage did not finish or found no "
            "features; the manifest notes and the stage log say which",
            fg="yellow", err=True)
    click.echo(f"manifest -> {result.out / 'manifest.json'}")
    if not result.passed:
        click.echo("gate failed for at least one run")
        if not ignore_gate:
            raise SystemExit(1)
    if (result.manifest.feature_table is None and result.manifest.exit_status != 0
            and not ignore_gate):
        raise SystemExit(1)


@main.command()
@click.argument("run_dir", type=click.Path(exists=True, path_type=str))
@click.pass_obj
def status(cfg, run_dir):
    """Show what a run directory contains, from its manifest."""
    from .pipeline import read_manifest

    manifest = read_manifest(Path(run_dir))
    if cfg.as_json:
        click.echo(manifest.model_dump_json(indent=2))
        return
    click.echo(f"study: {manifest.study_accession}")
    click.echo(f"created: {manifest.created_at}")
    click.echo(f"stages: {', '.join(manifest.stages)}")
    click.echo(f"exit_status: {manifest.exit_status}")
    if manifest.thresholds:
        limits = ", ".join(f"{key}={value}" for key, value in manifest.thresholds.items())
        click.echo(f"thresholds: {limits}")
    for accession, verdict in manifest.verdicts.items():
        gene = verdict.target_gene.value if verdict.target_gene else "unknown"
        state = "pass" if verdict.passed else "fail"
        primers = ",".join(verdict.primers) or "none"
        click.echo(
            f"  {accession:<16} {state:<4} {gene} {verdict.subfragment or '-'} primers={primers}"
        )
    for accession, path in manifest.per_run.items():
        click.echo(f"  report {accession}: {path}")
    for line in manifest.notes:
        click.echo(f"  note: {line}")


@main.command("refresh-metadata")
@click.argument("accession")
@click.option(
    "--run-dir",
    type=click.Path(path_type=str),
    required=True,
    help="Run directory whose metadata/ is refreshed",
)
@click.option("--no-backup", is_flag=True, default=False, help="Do not keep a .bak of the table")
@click.pass_obj
def refresh_metadata_cmd(cfg, accession, run_dir, no_backup):
    """Re-read a study's sample rows from the archive into a run directory.

    A run dir keeps the sample table its ingest wrote. A field that ingest did not ask for, the
    sample title and alias above all, is missing from it for ever, and that is where a submitter's
    own sample id survives, so the linker has nothing to match a paper's table against.
    """
    from .enrich.refresh import refresh_metadata

    summary = refresh_metadata(run_dir, accession, backup=not no_backup)
    if cfg.as_json:
        click.echo(json.dumps(summary, indent=2, sort_keys=True))
        return
    click.echo(
        f"{summary['accession']}: {summary['samples']} sample(s), "
        f"{summary['titles_added']} gained a title"
    )
    if summary["fields_added"]:
        click.echo("    fields added: " + ", ".join(summary["fields_added"]))


@main.command()
@click.argument("table", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "--out",
    "-o",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Output directory (default: beside the table)",
)
@click.option("--rank", default="phylum", show_default=True, help="Taxonomy rank for composition")
@click.option(
    "--draws", type=int, default=24, show_default=True, help="Rarefaction draws per sample"
)
@click.option("--no-figures", is_flag=True, default=False, help="Skip the SVG figures")
@click.pass_obj
def analyze(cfg, table, out, rank, draws, no_figures):
    """Optional downstream: diversity, ordination, figures."""
    from .downstream import analyze_path

    report, written = analyze_path(table, out, rank=rank, draws=draws, figures=not no_figures)
    click.echo(f"analysed {table}: {report['samples']} sample(s), {report['features']} feature(s)")
    click.echo(
        f"  richness median {report['richness']['median']:.0f} "
        f"({report['richness']['min']} to {report['richness']['max']}), "
        f"Shannon median {report['shannon_median']:.3f}"
    )
    if report["rarefaction"]:
        click.echo("  rarefaction at " + ", ".join(sorted(report["rarefaction"], key=int)))
    if report["ordination"].get("explained"):
        click.echo(f"  pcoa: pc1 explains {report['ordination']['explained'][0]:.1%} (bray-curtis)")
    click.echo(
        f"  composition: {report['composition']['distinct']} "
        f"{report['composition']['rank']} rank(s)"
    )
    for label, path in written.items():
        click.echo(f"  wrote {label}: {path}")


@main.command(name="qc-release")
@click.argument("release", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--json", "as_json", is_flag=True, default=False, help="Machine-readable output")
@click.pass_obj
def qc_release(cfg, release, as_json):
    """Check a release against its own files, including releases built before the check."""
    from .downstream.postqc import release_qc, write_release_qc
    from .downstream.runner import context_for_release

    context = context_for_release(release)
    markdown_path, json_path = write_release_qc(context)
    if as_json:
        click.echo(json.dumps(release_qc(context).as_dict(), indent=2))
        return
    qc = release_qc(context)
    click.echo(f"verdict: {qc.verdict} "
               f"({qc.counts['pass']} pass, {qc.counts['warn']} warn, "
               f"{qc.counts['fail']} fail, {qc.counts['not_recorded']} not recorded)")
    for check in qc.checks:
        click.echo(f"  {check.name:<22} {check.status:<12} {check.detail}")
    click.echo(f"wrote {markdown_path}")
    click.echo(f"wrote {json_path}")


@main.command()
@click.argument("release", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--analysis", "analysis_name", default=None,
              help="Run one analysis by name (see --list)")
@click.option("--all", "run_everything", is_flag=True, default=False,
              help="Run every analysis whose conditions the release meets")
@click.option("--list", "list_only", is_flag=True, default=False,
              help="Show what applies to this release and what does not")
@click.option("--json", "as_json", is_flag=True, default=False, help="Machine-readable output")
@click.option("-o", "--out", type=click.Path(file_okay=False, path_type=Path), default=None,
              help="Where to write the report (default: <release>/analysis)")
@click.option("--no-figures", is_flag=True, default=False,
              help="Write the report only, without the SVG panels")
@click.pass_obj
def analyse(cfg, release, analysis_name, run_everything, list_only, as_json, out,
            no_figures):
    """Run downstream analyses on a release, one or all applicable."""
    from .downstream.registry import catalogue, run_all, run_one
    from .downstream.runner import context_for_release

    context = context_for_release(release)
    if list_only or (not analysis_name and not run_everything):
        rows = catalogue(context)
        if as_json:
            click.echo(json.dumps(rows, indent=2))
            return
        for row in rows:
            state = "applies" if row["applicable"] else f"skipped: {row['reason']}"
            click.echo(f"{row['name']:<24} {state}")
            click.echo(f"    {row['question']}")
        return
    results = run_one(analysis_name, context) if analysis_name else run_all(context)
    if not isinstance(results, list):
        results = [results]
    for item in results:
        item.setdefault("level", "asv")
    # The same tests at genus level, because most readers compare genera across studies and an
    # ASV answer is not the same answer. Each result carries the level it belongs to.
    genus = context.at_level("genus")
    if genus is not None:
        genus_results = ([run_one(analysis_name, genus)] if analysis_name
                         else run_all(genus))
        if not isinstance(genus_results, list):
            genus_results = [genus_results]
        for item in genus_results:
            item["level"] = "genus"
        results.extend(genus_results)
    # A report is written by every run, not on request: the record of what was attempted is as
    # much the deliverable as the numbers, and skipped analyses are part of that record.
    from .downstream.report import write_analysis_report

    target = out or (context.release / "analysis")
    # Post-release QC runs before the analyses, from the release files themselves, and is
    # written beside the release so it travels with it rather than living only in a report.
    from .downstream.postqc import write_release_qc

    _, qc_json = write_release_qc(context)
    release_qc = json.loads(Path(qc_json).read_text())
    # Quality tags sit beside the QC: the same evidence, but with the anchor and the rule that
    # make a verdict comparable inside its stratum.
    from .downstream.tagging import quality_tags

    tags = quality_tags(context)
    Path(target).mkdir(parents=True, exist_ok=True)
    (Path(target) / "quality_tags.json").write_text(
        json.dumps(tags, indent=2, default=float) + "\n", encoding="utf-8"
    )
    markdown_path, json_path = write_analysis_report(results, context, target,
                                                     release_qc=release_qc)
    figures: dict[str, str] = {}
    if not no_figures:
        from .downstream.render import render_panels

        rendered = render_panels(context, Path(target) / "figures")
        figures = dict(rendered.written)
        for name, path in rendered.written.items():
            click.echo(f"figure: {path}")
        for name, reason in rendered.skipped.items():
            click.echo(f"figure skipped: {name} ({reason})")
        genus = context.at_level("genus")
        if genus is not None:
            rendered_genus = render_panels(genus, Path(target) / "figures_genus")
            figures.update({f"genus:{name}": path
                            for name, path in rendered_genus.written.items()})
    # The plain-language report reads the same results and the same figures, so the reading
    # and the numbers beside it cannot drift apart.
    from .downstream.plainreport import write_plain_report

    plain_md, plain_html = write_plain_report(results, target, figures, context=context)
    click.echo(f"plain report: {plain_md}")
    click.echo(f"plain report: {plain_html}")
    if as_json:
        click.echo(json.dumps(results, indent=2, default=float))
        return
    click.echo(f"report: {markdown_path}")
    click.echo(f"report: {json_path}")
    for item in results:
        if item["status"] == "ran":
            click.echo(f"{item['analysis']:<24} ran")
            for key, value in (item.get("result") or {}).items():
                click.echo(f"    {key}: {value}")
        else:
            click.echo(f"{item['analysis']:<24} {item['status']}: "
                       f"{item.get('reason') or item.get('error')}")


@main.command()
@click.option("--clear", is_flag=True, default=False, help="Remove every cached response")
@click.pass_obj
def cache(cfg, clear):
    """Inspect or clear the metadata response cache."""
    from .cache import MetadataCache

    store = MetadataCache(cfg.path("cache"), ttl_days=cfg.cache_ttl_days)
    if clear:
        click.echo(f"cleared {store.clear()} entries from {store.directory}")
        return
    stats = store.stats()
    click.echo(f"cache: {store.directory}")
    click.echo(
        f"entries: {stats['count']}  size_bytes: {stats['size_bytes']}  "
        f"ttl_days: {stats.get('ttl_days', cfg.cache_ttl_days)}"
    )


@main.group()
def config():
    """Show and explore resolved configuration (presets, settings, paths)."""


@config.command("show")
@click.pass_obj
def config_show(cfg):
    """Print the resolved paths, preset and settings."""
    if cfg.as_json:
        click.echo(json.dumps(_config_summary(cfg), indent=2))
        return
    click.echo(f"root: {cfg.root}")
    click.echo(f"tmp_dir: {cfg.tmp_path()}")
    click.echo(f"cache_enabled: {cfg.cache_enabled}")
    click.echo(f"cache_ttl_days: {cfg.cache_ttl_days}")
    click.echo(f"preset: {cfg.preset}")
    click.echo(f"config: {cfg.config_path or '(none; defaults and preset only)'}")
    click.echo("settings:")
    for name, value in cfg.settings.model_dump().items():
        click.echo(f"  {name}: {value}")


@config.command("presets")
def config_presets():
    """List the available presets."""
    for name in presets.names():
        preset = presets.resolve(name)
        click.echo(f"{name:<14} {preset.quality:<8} {preset.description}")


@config.command("suggest")
def config_suggest():
    """Suggest a preset and thread count for this machine."""
    machine = resources.detect()
    memory = "unknown" if machine.memory_gib is None else f"{machine.memory_gib:.1f} GiB"
    click.echo(f"cores: {machine.cores}  memory: {memory}")
    resolved = presets.resolve("auto", machine)
    click.echo(f"suggested preset: {resolved.name}")
    click.echo(f"  {resolved.description}")
    defaults = Settings()
    for key, value in resolved.settings.items():
        if getattr(defaults, key) != value:
            click.echo(f"  {key} = {value} (default {getattr(defaults, key)})")


@main.command()
@click.argument("fastq", nargs=-1, required=True, type=click.Path(exists=True, path_type=str))
@click.option(
    "--max-reads", type=int, default=10000, show_default=True, help="Reads to sample per file"
)
@click.option(
    "--window", type=int, default=100, show_default=True, help="Bases searched at each read end"
)
@click.option(
    "--mismatches",
    type=int,
    default=2,
    show_default=True,
    help="Upper bound on substitutions per primer",
)
@click.option(
    "--error-rate",
    type=float,
    default=0.10,
    show_default=True,
    help="Per-primer budget = error rate x primer length, capped by --mismatches",
)
@click.option(
    "--anchor-tolerance",
    type=int,
    default=5,
    show_default=True,
    help="How far from the read end a primer site may sit and still count",
)
@click.option(
    "--min-rate",
    type=float,
    default=0.5,
    show_default=True,
    help="Report primers detected in at least this share of reads",
)
@click.option(
    "--marker",
    default="16S",
    show_default=True,
    help="The marker the reads are expected to be (registered: 16S, ITS, 18S, 23S, COI, ...)",
)
@click.option(
    "--method",
    "s16_method",
    type=click.Choice(["auto", "primer", "signature", "alignment"]),
    default="auto",
    show_default=True,
    help="16S confirmation: auto uses primers when present, signature when trimmed",
)
@click.option("--gate/--no-gate", default=True, show_default=True, help="Run the pass/fail gate")
@click.option(
    "--min-marker-rate",
    "--min-16s-rate",
    "min_marker_rate",
    type=float,
    default=0.5,
    show_default=True,
    help="Minimum marker rate to pass the identity check (--min-16s-rate is a deprecated alias)",
)
@click.option(
    "--phix-fail", type=float, default=0.01, show_default=True, help="PhiX rate that fails the gate"
)
@click.option(
    "--adapter-warn", type=float, default=0.05, show_default=True, help="Adapter rate that warns"
)
@click.option("--json", "as_json", is_flag=True, default=False, help="Machine-readable output")
@click.pass_obj
def qc(
    cfg,
    fastq,
    max_reads,
    window,
    mismatches,
    error_rate,
    anchor_tolerance,
    min_rate,
    s16_method,
    marker,
    gate,
    min_marker_rate,
    phix_fail,
    adapter_warn,
    as_json,
):
    """Check FASTQ files: primers, 16S identity, read metrics, subfragment, gate."""
    import json as jsonlib
    from dataclasses import asdict

    from . import qc as checkers
    from .qc.marker import resolve_marker

    try:
        expected = resolve_marker(marker)
    except AmpliconflowError as error:
        raise click.ClickException(str(error)) from error

    items = []
    failures = 0
    verdicts = []
    for path in fastq:
        primer_report = checkers.check_primers(
            path,
            max_reads=max_reads,
            window=window,
            max_mismatches=mismatches,
            error_rate=error_rate,
            anchor_tolerance=anchor_tolerance,
        )
        gene_report = checkers.check_16s_reads(
            path,
            max_reads=min(max_reads, 1000),
            window=window,
            max_mismatches=mismatches,
            error_rate=error_rate,
            anchor_tolerance=anchor_tolerance,
        )
        stats = checkers.read_stats(path, max_reads=max_reads)
        verdicts.append(checkers.verdict(gene_report))
        signature = checkers.signature_report(path, max_reads=min(max_reads, 1000))
        instrument = checkers.infer_instrument(path, max_reads=min(max_reads, 500))
        chem = checkers.read_fingerprint(path, max_reads=min(max_reads, 1000))
        layout = checkers.structure_report(path, max_reads=min(max_reads, 1000))
        orient = checkers.orientation_report(path, max_reads=min(max_reads, 1000))
        try:
            call = checkers.identity_call(
                primer_report=primer_report,
                signature=signature,
                method=s16_method,
                min_rate=min_marker_rate,
                marker=expected.label,
            )
        except NotImplementedError as error:
            raise click.ClickException(str(error)) from error
        result = (
            checkers.evaluate(
                identity=call,
                primer_report=primer_report,
                read_stats=stats,
                thresholds=checkers.Thresholds(
                    min_marker_rate=min_marker_rate,
                    phix_fail=phix_fail,
                    adapter_warn=adapter_warn,
                ),
            )
            if gate
            else None
        )
        if result is not None and not result.passed:
            failures += 1
        items.append(
            (primer_report, gene_report, stats, call, result, instrument, chem, layout, orient)
        )

    if as_json:
        payload = [
            {
                "path": report.path,
                "reads_examined": report.reads_examined,
                "window": report.window,
                "max_mismatches": report.max_mismatches,
                "anchor_tolerance": report.anchor_tolerance,
                "primers": [asdict(stat) for stat in report.stats],
                "contamination": report.contamination,
                "reads": asdict(stats),
                "identity": asdict(call),
                "instrument": asdict(instrument),
                "fingerprint": asdict(chem),
                "structure": asdict(layout),
                "orientation": asdict(orient),
                "gate": None
                if result is None
                else {
                    "passed": result.passed,
                    "checks": [asdict(check) for check in result.checks],
                },
            }
            for report, _, stats, call, result, instrument, chem, layout, orient in items
        ]
        click.echo(jsonlib.dumps(payload, indent=2))
        if failures:
            raise SystemExit(1)
        return

    for report, gene_report, stats, call, result, instrument, chem, layout, orient in items:
        click.echo(report.path)
        click.echo(f"  reads examined   {report.reads_examined}")
        click.echo(
            f"  read length      median {stats.length_median:.0f} "
            f"(p10 {stats.length_p10:.0f}, p90 {stats.length_p90:.0f}) "
            f"min {stats.length_min} max {stats.length_max}"
        )
        if stats.q30_rate is not None:
            click.echo(
                f"  read quality     mean Q {stats.mean_quality:.1f}, Q30 {stats.q30_rate:.1%}"
            )
        click.echo(f"  GC / N           {stats.gc_rate:.1%} / {stats.n_rate:.2%}")
        click.echo(f"  {call.marker} identity  {call.call} via {call.method} ({call.rate:.1%})")
        click.echo(f"  instrument       {instrument.summary} (confidence {instrument.confidence})")
        if chem.chemistry:
            click.echo(
                f"  chemistry        {chem.chemistry} (confidence {chem.confidence}, "
                f"poly-G {chem.poly_g_rate:.1%}, 3' Q drop {chem.quality_drop:.1f})"
            )
        if layout.reads_examined:
            total = layout.reads_examined
            parts = ", ".join(
                f"{name} {count / total:.0%}" for name, count in list(layout.archetypes.items())[:4]
            )
            click.echo(f"  structure        {parts}")
        if orient.reads_examined:
            click.echo(f"  orientation      {orient.dominant}; {orient.merge_advice}")
        click.echo(f"  primer state     {report.primer_state}")
        if gene_report.subfragment:
            click.echo(f"  subfragment      {gene_report.subfragment}")
            expected = gene_report.expected_length
            if expected is not None:
                fits = "ok" if gene_report.length_matches_region else "outside"
                click.echo(
                    f"  length check     mean {gene_report.mean_length:.0f} bp vs "
                    f"{expected[0]}-{expected[1]} expected: {fits}"
                )
        click.echo(f"  merged reads     {'likely' if gene_report.likely_merged else 'no'}")
        detected = report.detected(min_rate)
        if detected:
            click.echo("  primers (anchored / exact / internal)")
            for stat in detected[:10]:
                aliases = ""
                if len(stat.variants) > 1:
                    aliases = f"  aliases: {', '.join(stat.variants[:4])}"
                click.echo(
                    f"    {stat.name:<14} {stat.rate:>6.1%} / {stat.exact_rate:>6.1%} / "
                    f"{stat.internal_rate:>6.1%}  mismatches {stat.mean_mismatches:.2f}{aliases}"
                )
        if report.contamination:
            parts = ", ".join(f"{name} {rate:.2%}" for name, rate in report.contamination.items())
            click.echo(f"  contamination    {parts}")
        if result is not None:
            click.echo(f"  gate             {'PASS' if result.passed else 'FAIL'}")
            for check in result.checks:
                click.echo(f"    {check.status:<4} {check.name}: {check.detail}")

    if len(verdicts) > 1:
        cohort = checkers.cohort_report(verdicts)
        click.echo("method cohorts")
        for line in checkers.evidence_lines(cohort):
            click.echo(f"  {line}")

    if failures:
        raise SystemExit(1)


@main.command()
@click.argument("source", type=click.Path(exists=True, path_type=str))
@click.argument("destination", type=click.Path(path_type=str))
@click.option(
    "--leader/--no-leader",
    "allow_leader",
    default=None,
    help="Trim barcode and spacer leaders (default: only when the file looks barcoded)",
)
@click.option("--max-reads", type=int, default=None, help="Cap reads written (default: all)")
@click.pass_obj
def trim(cfg, source, destination, allow_leader, max_reads):
    """Trim primers, adapters and detected barcode leaders, then validate the result."""
    from .qc import trim as trim_module

    stats = trim_module.trim_file(
        source,
        destination,
        allow_leader=allow_leader,
        max_reads=max_reads,
        write_max_reads=max_reads,
    )
    click.echo(
        f"{stats.reads} reads: {stats.trimmed} trimmed, {stats.unchanged} unchanged, "
        f"{stats.empty} too short"
    )
    click.echo(
        f"removed {stats.removed_5_total} bp from 5' ends and {stats.removed_3_total} bp "
        f"from 3' ends; leader trimming {'on' if stats.leader_trimming else 'off'}"
    )
    validation = trim_module.validate_trimming(source, destination)
    click.echo(f"validation: {'PASS' if validation.passed else 'FAIL'}")
    for line in validation.evidence:
        click.echo(f"  {line}")
    if not validation.passed:
        raise SystemExit(1)


@main.command()
@click.argument("r1", type=click.Path(exists=True, path_type=str))
@click.argument("r2", type=click.Path(exists=True, path_type=str))
@click.option("--out", "destination", required=True, type=click.Path(path_type=str))
@click.option(
    "--min-overlap", type=int, default=10, show_default=True, help="Smallest overlap accepted"
)
@click.option(
    "--mismatches",
    type=int,
    default=10,
    show_default=True,
    help="Upper bound on substitutions in the overlap",
)
@click.option(
    "--error-rate",
    type=float,
    default=0.10,
    show_default=True,
    help="Per-overlap budget = error rate x overlap length, capped by --mismatches",
)
@click.option("--max-reads", type=int, default=None, help="Cap pairs merged (default: all)")
@click.pass_obj
def merge(cfg, r1, r2, destination, min_overlap, mismatches, error_rate, max_reads):
    """Merge a mate pair by overlap and report the outcome."""
    from .qc import merge as merge_module

    stats = merge_module.merge_file(
        r1,
        r2,
        destination,
        min_overlap=min_overlap,
        max_mismatches=mismatches,
        error_rate=error_rate,
        write_max_reads=max_reads,
    )
    click.echo(
        f"{stats.pairs} pairs: {stats.merged} merged, {stats.unmerged} unmerged "
        f"({stats.merged_rate:.1%})"
    )
    if stats.merged:
        click.echo(
            f"merged length median {stats.length_median:.0f} "
            f"(min {stats.length_min}, max {stats.length_max}); "
            f"mean overlap {stats.mean_overlap:.1f} bp"
        )
    click.echo(f"wrote {destination}")


@main.command()
@click.argument("run_dir", type=click.Path(exists=True, file_okay=False, path_type=str))
@click.option(
    "--dataset-id", default=None, help="Dataset identifier (default: the study accession)"
)
@click.option(
    "--out",
    "out_dir",
    default=None,
    type=click.Path(path_type=str),
    help="Release directory (default: <root>/releases/<dataset>-<date>)",
)
@click.option("--title", default=None)
@click.option("--description", default="")
@click.option("--license", "license_id", default="CC-BY-4.0", show_default=True)
@click.option("--citation", default="")
@click.option(
    "--min-qc-pass-rate",
    type=float,
    default=0.9,
    show_default=True,
    help="Share of runs that must pass QC for the release quality gate",
)
@click.option(
    "--max-unclassified",
    type=float,
    default=1.0,
    show_default=True,
    help="Fail when this share of features is unclassified at domain (1.0 = off)",
)
@click.option(
    "--strict-release",
    is_flag=True,
    default=False,
    help="Fail on the correctness warnings (amplicon length, adapter read-through)",
)
@click.option(
    "--publication",
    is_flag=True,
    default=False,
    help="Publication-grade defaults: --strict-release plus --max-unclassified 0.5",
)
@click.option(
    "--site",
    "site_dir",
    default=None,
    type=click.Path(path_type=str),
    help="Copy the site-consumed manifest+summary into this web repo (src/data/releases/)",
)
@click.option(
    "--metadata",
    "metadata_path",
    default=None,
    type=click.Path(exists=True, path_type=str),
    help="TSV/CSV of hand-collected sample metadata, keyed on an accession column",
)
@click.option(
    "--metadata-key",
    "metadata_key",
    default=None,
    help="Column to match the metadata sheet on (default: the first accession column)",
)
@click.pass_obj
def publish(
    cfg,
    run_dir,
    dataset_id,
    out_dir,
    title,
    description,
    license_id,
    citation,
    min_qc_pass_rate,
    max_unclassified,
    strict_release,
    publication,
    site_dir,
    metadata_path,
    metadata_key,
):
    """Convert a pipeline run directory into the web release layout (contract v0.1)."""
    from .pipeline import read_manifest
    from .publish import write_release

    if publication:
        strict_release = True
        if max_unclassified == 1.0:
            max_unclassified = 0.5

    run_study = read_manifest(Path(run_dir))
    if out_dir is None:
        # A release is the unit the site and the data store consume, so it lands under the
        # state root unless told otherwise; never in scratch.
        name = dataset_id or run_study.dataset_id or run_study.study_accession
        stamp = (run_study.created_at or datetime.now(timezone.utc)).date().isoformat()
        out_dir = str(cfg.path("releases", f"{name}-{stamp.replace('-', '')}"))
    if not run_study.cohorts and not run_study.feature_table:
        # Nothing survived the identity gate, so no feature table exists and there is no
        # release to build. Failing here turned a clean exclusion into a ConfigError.
        click.echo(
            f"nothing to publish for {run_study.study_accession}: "
            "no cohort survived the identity gate (no feature table)"
        )
        return

    manifest = write_release(
        Path(run_dir),
        Path(out_dir),
        dataset_id=dataset_id,
        title=title,
        description=description,
        license_id=license_id,
        citation=citation,
        raw_root=cfg.path("raw"),
        min_qc_pass_rate=min_qc_pass_rate,
        max_unclassified=max_unclassified,
        # `amplicon length` no longer blocks a release: the gate now decides per sample and
        # drops a sample only when its own region call is confident and the reads contradict
        # it (2026-09-23). Blocking the study instead kept 71 studies out on a cohort label
        # that the audit showed to be an artifact in 13 of 40 cases. Adapter read-through
        # stays blocking: it is a correctness signal, not a length guess.
        fail_on_warnings=("adapter read-through",) if strict_release else (),
        metadata_path=metadata_path,
        metadata_key=metadata_key,
    )
    counts = manifest["counts"]
    click.echo(
        f"wrote {out_dir}: samples={counts['samples']} runs={counts['runs']} "
        f"features={counts['features']} reads={counts['reads']}"
    )
    if site_dir:
        from .publish import install_release

        destination = install_release(Path(out_dir), Path(site_dir))
        click.echo(f"site release -> {destination}")
        click.echo("next: upload the release directory, build the site, and push")


@main.command("tree")
@click.argument("run_dir", type=click.Path(exists=True, file_okay=False, path_type=str))
@click.option("--threads", type=int, default=2, show_default=True, help="Threads for the aligner")
@click.option("--force", is_flag=True, default=False, help="Rebuild an existing alignment and tree")
@click.pass_obj
def tree_cmd(cfg, run_dir, threads, force):
    """Align a run's features and build its tree beside them, in place.

    A tree is an annex: the table and the counts stand without one. This exists so a study
    whose tree was skipped, or lost to a cancelled task, can have one built later from the run
    directory the batch worker keeps, for the cost of the alignment and the tree rather than
    the denoise and the taxonomy. Re-publish afterwards (`ampflow publish <run-dir> --out
    <release>`) and the tree travels with the release.
    """
    from .errors import EngineError
    from .features import CLUSTER_DIR
    from .pipeline import read_manifest
    from .storage import formats
    from .tree import TREE_DIR, build_tree

    run_path = Path(run_dir)
    features_fa = run_path / CLUSTER_DIR / "features.fa"
    if not features_fa.is_file():
        raise click.ClickException(f"no feature FASTA at {features_fa}: nothing to align")
    try:
        result = build_tree(features_fa, run_path / TREE_DIR, threads=threads, force=force)
    except EngineError as error:
        raise click.ClickException(str(error)) from error
    if result is None:
        raise click.ClickException("mafft and fasttree are not installed; no tree built")
    manifest_path = formats.resolve_json(run_path / "manifest.json")
    if manifest_path.is_file():
        record = read_manifest(run_path)
        processing = dict(record.processing or {})
        processing["tree"] = result.as_dict()
        record.processing = processing
        formats.write_text(manifest_path, record.model_dump_json(indent=2))
    click.echo(f"alignment {result.alignment}")
    click.echo(f"tree      {result.tree}")
    click.echo("next: ampflow publish <run-dir> --out <release>")


@main.command("validate-release")
@click.argument("release_dir", type=click.Path(exists=True, file_okay=False, path_type=str))
def validate_release_cmd(release_dir):
    """Check a release directory against the web contract (v0.1)."""
    from .publish.validate import validate_release

    problems = validate_release(Path(release_dir))
    for problem in problems:
        click.echo(f"  {problem}", err=True)
    if problems:
        raise click.ClickException(f"{len(problems)} contract problem(s) in {release_dir}")
    click.echo(f"{release_dir}: contract ok")


@main.group()
def batch():
    """Batch a study list (one Slurm array task per study)."""


@batch.command("emit")
@click.argument("studies", type=click.Path(exists=True, dir_okay=False, path_type=str))
@click.option("--out", "out_dir", required=True, type=click.Path(path_type=str))
@click.option("--runs-root", default=None, type=click.Path(path_type=str))
@click.option("--releases-root", default=None, type=click.Path(path_type=str))
@click.option("--site", "site_dir", default=None, type=click.Path(path_type=str))
@click.option("--partition", default=None)
@click.option("--account", default=None, help="Slurm account/project, when the cluster needs one")
@click.option("--qos", default=None, help="Slurm QOS, when the cluster needs one")
@click.option("--mem", default=None, help="Slurm memory per task, e.g. 32G")
@click.option("--module", default=None, help="module load line for the cluster, if any")
@click.option("--ampflow", default="ampflow", show_default=True)
@click.option(
    "--activate",
    default=None,
    help="Conda prefix whose ampliconflow env the worker activates (e.g. ~/miniconda3)",
)
@click.option("--engine", default="vsearch", show_default=True)
@click.option(
    "--dada2-rscript",
    default=None,
    help="Path to an Rscript with dada2 installed, for --engine dada2 (sets "
    "AMPFLOW_DADA2_RSCRIPT in the worker)",
)
@click.option("--threads", type=int, default=4, show_default=True)
@click.option("--jobs", type=int, default=4, show_default=True, help="Runs per task")
@click.option("--concurrency", type=int, default=None, help="Array concurrency (%%N)")
@click.option("--job-name", "job_name", default="ampflow-batch", show_default=True)
@click.option(
    "--locks",
    "locks_dir",
    default=None,
    type=click.Path(path_type=str),
    help="Shared lock directory, when two arrays run one study list (default <out>/locks)",
)
@click.option(
    "--logs",
    "logs_dir",
    default=None,
    type=click.Path(path_type=str),
    help="Shared log directory, when two arrays run one study list (default <out>/logs)",
)
@click.option(
    "--enrich-timeout",
    "enrich_timeout",
    type=int,
    default=1800,
    show_default=True,
    help="Seconds before the per-task enrich lookup is killed",
)
@click.option("--time", "walltime", default="24:00:00", show_default=True)
@click.option("--run-flags", default="", help="Extra flags for `ampflow run`")
@click.option("--table-reads", "table_reads", default="full", show_default=True)
@click.option("--taxonomy-ref", default=None)
@click.option(
    "--publish-flags",
    default="",
    help="Extra flags for `ampflow publish` (e.g. --publication for the strict gate)",
)
@click.pass_obj
def batch_emit(
    cfg,
    studies,
    out_dir,
    runs_root,
    releases_root,
    site_dir,
    partition,
    account,
    qos,
    mem,
    module,
    ampflow,
    activate,
    engine,
    dada2_rscript,
    threads,
    jobs,
    concurrency,
    job_name,
    locks_dir,
    logs_dir,
    enrich_timeout,
    walltime,
    run_flags,
    table_reads,
    taxonomy_ref,
    publish_flags,
):
    """Write studies.txt, worker.sh and submit.sh for a study list."""
    from .batch import emit, read_studies

    accessions = read_studies(studies)
    run_flags = " ".join(
        part
        for part in (
            run_flags,
            f"--table-reads {table_reads}",
            f"--taxonomy-ref {taxonomy_ref}" if taxonomy_ref else "",
        )
        if part
    )
    paths = emit(
        accessions,
        out_dir,
        runs_root=runs_root or cfg.path("runs"),
        releases_root=releases_root or cfg.path("releases"),
        site_dir=site_dir,
        partition=partition,
        account=account,
        qos=qos,
        mem=mem,
        module=module,
        ampflow=ampflow,
        activate=activate,
        engine=engine,
        dada2_rscript=dada2_rscript,
        run_flags=run_flags,
        publish_flags=publish_flags,
        threads=threads,
        jobs=jobs,
        concurrency=concurrency,
        walltime=walltime,
        job_name=job_name,
        locks_dir=locks_dir,
        logs_dir=logs_dir,
        enrich_timeout=enrich_timeout,
    )
    click.echo(f"{len(accessions)} study(ies); array 0-{len(accessions) - 1}")
    for name, path in paths.items():
        click.echo(f"  {name:<8} {path}")
    click.echo(f"submit with: sbatch {paths['submit']}")


def _merge_selections(results):
    """Merge several selection sets, deduplicated by the BioProject the archives share.

    ENA names a study by its BioProject (PRJEB/PRJNA) and SRA by its own study (SRP/ERP),
    so a union of accessions would double-count one study. The BioProject is the key both
    carry, so a duplicate keeps its first entry (the caller passes ENA first, which is the
    richer record) and the samples of the dropped duplicate are left out.
    """
    from .models import SelectionSet

    studies: dict[str, object] = {}
    samples: dict[str, object] = {}
    for result in results:
        for study in result.studies:
            studies.setdefault((study.bioproject or study.accession).upper(), study)
        for sample in result.samples:
            samples.setdefault(sample.accession, sample)
    kept = list(studies.values())
    kept_accessions = {study.accession for study in kept}
    return SelectionSet(
        query=results[0].query,
        created_at=results[0].created_at,
        studies=kept,
        samples=[
            sample for sample in samples.values() if sample.study_accession in kept_accessions
        ],
    )


@main.group()
def enrich():
    """Optional enrichment: publications now, environment and geo-from-publication later."""
    """Optional enrichment: publications now, environment and geo-from-publication later."""


@enrich.command("sources")
@click.option("--query", default=None, help="Run a search and print what each source returns")
@click.option("--only", default=None, help="Comma-separated subset of sources")
@click.option("--limit", type=int, default=10, show_default=True)
@click.pass_obj
def enrich_sources(cfg, query, only, limit):
    """List the literature sources, and with --query show the hits and the failures."""
    import json as _json

    from .enrich import registry

    for row in registry.summary():
        state = "ready" if row["available"] else f"needs {row['key_env']}"
        click.echo(f"{row['name']:<11} {row['kind']:<8} {state:<24} {row['summary']}")
    if query:
        names = [name.strip() for name in only.split(",")] if only else None
        result = registry.search_all(query, sources=names)
        click.echo(_json.dumps(result, indent=2))


@enrich.command("publications")
@click.argument("accession")
@click.option(
    "--title",
    default=None,
    help="Study title (as ENA carries it); an accession alone rarely resolves",
)
@click.option(
    "--organization",
    default=None,
    help="Submitter's organization; confirms a scored title match (default: the ENA "
    "study's center_name)",
)
@click.option(
    "--accept",
    multiple=True,
    help="A DOI, PMID or PMC id to accept as a match (repeatable); remembered for the study",
)
@click.option(
    "--reject",
    multiple=True,
    help="A DOI, PMID or PMC id to reject (repeatable); remembered for the study",
)
@click.option(
    "--review",
    "review_path",
    default=None,
    type=click.Path(path_type=str),
    help="Review file to read and write (default: <root>/review/<accession>.json)",
)
@click.option("--limit", type=int, default=5, show_default=True)
@click.option(
    "--full-text/--no-full-text",
    default=True,
    show_default=True,
    help="Read the open-access full text too; the methods carry the kit and primers",
)
@click.option(
    "--supplements/--no-supplements",
    default=True,
    show_default=True,
    help="Fetch the supplementary files too; that is where the sample tables live",
)
@click.option(
    "--run-dir",
    "run_dir",
    default=None,
    type=click.Path(path_type=str),
    help="Also write metadata/<accession>.enrichment.json here, for `publish`",
)
@click.option(
    "--ena-samples/--no-ena-samples",
    default=False,
    help="Fetch the study's ENA sample metadata and link the paper's tables to its samples, "
    "per sample, without a --run-dir",
)
@click.pass_obj
def enrich_publications(
    cfg,
    accession,
    title,
    organization,
    accept,
    reject,
    review_path,
    limit,
    full_text,
    supplements,
    run_dir,
    ena_samples,
):
    """Find the papers a study's data was published in (Europe PMC, then PubMed)."""
    from .cache import MetadataCache
    from .enrich.publications import PublicationFinder
    from .enrich.review import load_review, merge_review, save_review
    from .sources.raw import RawStore
    from .storage import formats

    # A person's accept/reject decisions, read from the study's review file and written back
    # when new ones are given. The search never waits for them.
    review_file = review_path or cfg.path("review", f"{accession}.json")
    review = merge_review(load_review(review_file), accept=list(accept), reject=list(reject))
    if review.accept or review.reject:
        save_review(review_file, review)

    # A batch cannot pass --title; the run's metadata already carries the study title ENA
    # gave, so use it when the caller did not.
    if not title and run_dir:
        runs_path = Path(run_dir) / "metadata" / f"{accession}.runs.json"
        if runs_path.exists():
            rows = formats.read_json(runs_path)
            first = next(iter(rows.values()), {}) if isinstance(rows, dict) else {}
            if isinstance(first, dict):
                title = first.get("study_title") or first.get("title")

    cache = (
        MetadataCache(cfg.path("cache"), ttl_days=cfg.cache_ttl_days) if cfg.cache_enabled else None
    )
    finder = PublicationFinder(cache=cache, raw=RawStore(cfg.path("raw")))
    try:
        found = finder.find(
            title=title,
            accession=accession,
            organization=organization,
            review=review,
            limit=limit,
            full_text=full_text,
            supplements=supplements,
        )
    except AmpliconflowError as error:
        raise click.ClickException(str(error)) from error
    for failure in finder.failures:
        click.echo(f"warn: {failure}", err=True)
    # The methods section is where a kit or a primer is named, so it is read first; the
    # abstract only fills in, and the artifact records which text answered.
    from .enrich.protocols import extract_coordinates, extract_protocol
    from .enrich.publications import EUROPE_PMC_FULL_TEXT

    methods = " ".join(publication.methods or "" for publication in found).strip()
    abstracts = " ".join(publication.abstract or "" for publication in found).strip()
    text = " ".join(part for part in (methods, abstracts, title or "") if part).strip()
    text_source = "full_text" if methods else ("abstract" if abstracts else "title")
    pmcid = next((publication.pmcid for publication in found if publication.methods), None)
    source_url = (
        EUROPE_PMC_FULL_TEXT.format(pmcid=pmcid)
        if pmcid
        else (found[0].provenance.get("source") if found else None)
    )
    protocol = {
        name: item.to_json() for name, item in extract_protocol(text, source_url=source_url).items()
    }
    coordinates = extract_coordinates(text)
    # a caption can carry a site's coordinates too, so it is read, and marked as a caption
    captions = " ".join(
        caption
        for publication in found
        for caption in (publication.article.captions if publication.article else [])
    )
    seen = {(round(item.latitude, 4), round(item.longitude, 4)) for item in coordinates}
    for item in extract_coordinates(captions):
        key = (round(item.latitude, 4), round(item.longitude, 4))
        if key in seen:
            continue
        seen.add(key)
        item.source = "caption"
        coordinates.append(item)
    coordinates_payload = [coordinate.model_dump() for coordinate in coordinates]
    tables = [
        table
        for publication in found
        for table in (publication.article.tables if publication.article else [])
    ]
    supplements = [
        pointer
        for publication in found
        for pointer in (publication.article.supplements if publication.article else [])
    ]
    supplement_files = [
        item
        for publication in found
        for item in (publication.supplement.files if publication.supplement else [])
    ]
    supplement_tables = [
        table
        for publication in found
        for table in (publication.supplement.tables if publication.supplement else [])
    ]
    supplement_unread = [
        note
        for publication in found
        for note in (publication.supplement.unread if publication.supplement else [])
    ]
    artifact = {
        "accession": accession,
        "title": title,
        "publications": [publication.model_dump() for publication in found],
        # Scored title matches the submitter's organization did not confirm: leads, not matches.
        "candidates": [publication.model_dump() for publication in finder.candidates],
        "review": review.model_dump(),
        "supplement": {
            "files": [item.model_dump() for item in supplement_files],
            "tables": [table.model_dump() for table in supplement_tables],
            "unread": supplement_unread,
        },
        "text": {
            "source": text_source,
            "url": source_url,
            "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest() if text else None,
        },
        "protocol": protocol,
        "coordinates": coordinates_payload,
        "article": {
            "tables": [table.model_dump() for table in tables],
            "captions": captions.split(" ")
            if False
            else [
                caption
                for publication in found
                for caption in (publication.article.captions if publication.article else [])
            ],
            "links": sorted(
                {
                    link
                    for publication in found
                    for link in (publication.article.links if publication.article else [])
                }
            ),
            "supplements": supplements,
            "data_availability": next(
                (
                    publication.article.data_availability
                    for publication in found
                    if publication.article and publication.article.data_availability
                ),
                None,
            ),
            "unread": sorted(
                {
                    item
                    for publication in found
                    for item in (publication.article.unread if publication.article else [])
                }
            ),
        },
    }
    # Link the paper's rows to samples, one row at a time. The run's own sample table wins;
    # with --ena-samples the archive's metadata stands in for it, which is what a study
    # processed elsewhere has. A paper's own sample id (R_001, S_011) usually survives in the
    # ENA sample title or alias, and that id is the key this links on.
    from .enrich.linking import link_artifact

    samples = None
    samples_path = Path(run_dir) / "metadata" / f"{accession}.samples.json" if run_dir else None
    if samples_path and samples_path.exists():
        samples = formats.read_json(samples_path)
    elif ena_samples:
        from .sources.ena import ENASource
        from .sources.raw import RawStore

        response_cache = (
            MetadataCache(cfg.path("cache"), ttl_days=cfg.cache_ttl_days)
            if cfg.cache_enabled
            else None
        )
        samples = (
            ENASource(cache=response_cache, store=RawStore(cfg.path("raw"))).sample_rows(accession)
            or None
        )
    if not samples and run_dir:
        # The run already holds the archive sample rows the pipeline ingested, and the enrich
        # path must use them: the ENA fetch can come back empty, and then the paper has nothing
        # to merge against and every release reports no sample metadata (Rue, 2026-09-19).
        existing = Path(run_dir) / "metadata" / f"{accession}.samples.json"
        if existing.exists():
            samples = formats.read_json(existing) or None
            if samples:
                artifact["samples_source"] = str(existing)
    if samples:
        artifact["samples"], artifact["link"] = link_artifact(artifact, samples)
    # Two records per sample, and both are merged now: the archive's own row and the paper's
    # linked table row. The linked row used to stand in for the archive row, which labelled
    # every paper cell "archive" and dropped the archive's per-sample values entirely.
    linked_records = artifact.get("samples") if isinstance(artifact.get("samples"), dict) else {}
    archive_records = samples if isinstance(samples, dict) else {}
    sample_records = archive_records or linked_records
    if sample_records:
        # Either source may carry any field, so the archive record and the paper (with its SI)
        # merge field by field, and the merge keeps where each value came from and what
        # disagreed, rather than letting one source overwrite the other (Rue, 2026-09-19).
        from .enrich.merge import merge_sample_records, prose_from_artifact

        prose = prose_from_artifact(artifact)
        merged_samples, counts = merge_sample_records(
            sample_records,
            linked_records,
            prose,
            (artifact.get("link") or {}).get("sample_table"),
        )
        artifact["sample_fields"] = merged_samples
        artifact["sample_fields_summary"] = {
            "samples": len(merged_samples),
            "prose_characters": len(prose),
            **counts,
        }
    from .enrich.publications import bucket_artifact

    artifact = bucket_artifact(artifact)
    formats.write_json(cfg.path("publications", f"{accession}.json"), artifact)
    if run_dir:
        formats.write_json(Path(run_dir) / "metadata" / f"{accession}.enrichment.json", artifact)
    if cfg.as_json:
        click.echo(json.dumps(artifact, indent=2))
        return
    if not found:
        hint = (
            "" if title else "; pass --title with the study title (an accession alone rarely hits)"
        )
        click.echo(f"{accession}: no publication found{hint}")
        return
    if not review.is_empty():
        click.echo(
            f"review: {len(review.accept)} accept, {len(review.reject)} reject ({review_file})",
            err=True,
        )
    if finder.candidates and not found:
        click.echo(
            f"{accession}: {len(finder.candidates)} candidate(s), none confirmed by the "
            "submitter's organization; pass --organization to check"
        )
    for publication in found:
        click.echo(
            f"{publication.id}  {publication.year or '?'}  {publication.journal or '-'}  "
            f"[{publication.match}]"
        )
        click.echo(f"    {publication.title}")
        if publication.doi:
            click.echo(f"    doi {publication.doi}")
        click.echo(f"    {publication.source}: {publication.provenance.get('source')}")
    click.echo(f"read the {artifact['text']['source']}")
    if protocol:
        click.echo("protocol from the text: " + ", ".join(sorted(protocol)))
    if coordinates:
        click.echo(f"coordinates in the text: {len(coordinates)} pair(s)")
    if artifact["article"]["tables"]:
        click.echo(f"tables in the article: {len(artifact['article']['tables'])}")
    if supplement_files:
        tables = artifact["supplement"]["tables"]
        click.echo(f"supplement: {len(supplement_files)} file(s), {len(tables)} table(s)")
        for table in tables:
            mark = " <- looks like the sample table" if table["likely_sample_table"] else ""
            click.echo(
                f"    {table['label']}: {len(table['rows'])} row(s), "
                f"{len(table['columns'])} column(s){mark}"
            )
    elif artifact["article"]["supplements"]:
        click.echo(f"supplement pointers: {len(artifact['article']['supplements'])} (not fetched)")
    for note in supplement_unread:
        click.echo(f"    not read: {note}")
    if artifact.get("link"):
        link = artifact["link"]
        click.echo(
            f"linked {link['linked']} sample(s) to the paper's rows "
            f"({', '.join(f'{k} x{v}' for k, v in link['strategies'].items())}); "
            f"{len(link['unmatched_samples'])} sample(s) unlinked"
        )


@main.command("import-h5ad")
@click.argument("h5ad", type=click.Path(exists=True, dir_okay=False, path_type=str))
@click.option("--out", "out_dir", required=True, type=click.Path(path_type=str))
@click.option(
    "--study", "study_accession", default=None, help="Study accession (default: from the file name)"
)
@click.option("--producer", default="workflow_16s (legacy)", show_default=True)
@click.pass_obj
def import_h5ad(cfg, h5ad, out_dir, study_accession, producer):
    """Convert a legacy workflow_16s h5ad into a run directory for `publish`."""
    from .publish.legacy import import_legacy_h5ad

    summary = import_legacy_h5ad(
        Path(h5ad), Path(out_dir), study_accession=study_accession, producer=producer
    )
    click.echo(
        f"imported {summary['study_accession']}: runs={summary['runs']} "
        f"samples={summary['samples']} features={summary['features']} reads={summary['reads']}"
    )
    click.echo(f"producer {summary['producer']}; run directory -> {out_dir}")


@main.group()
def refs():
    """Reference data: probeBase primer snapshots."""


@refs.command("update")
@click.option("--target-rrna", default="16S", show_default=True)
@click.option("--primers-only/--all-probes", default=True, show_default=True)
@click.option(
    "--with-sequences", is_flag=True, default=False, help="Also fetch detail pages (slow)"
)
@click.option("--limit", type=int, default=None, help="Cap entries (useful with --with-sequences)")
@click.option("--out", "out_path", type=click.Path(path_type=str), default=None)
@click.pass_obj
def refs_update(cfg, target_rrna, primers_only, with_sequences, limit, out_path):
    """Refresh the probeBase primer snapshot from the live site."""
    from .refs import probebase

    path = Path(out_path) if out_path else cfg.path("refs", "probebase_snapshot.json")
    summary = probebase.update_snapshot(
        path,
        target_rrna=target_rrna,
        primers_only=primers_only,
        with_sequences=with_sequences,
        limit=limit,
    )
    click.echo(
        f"wrote {path} entries={summary['count']} sequences={summary['with_sequences']} "
        f"missing={len(summary['details_missing'])} sha256={summary['sha256'][:12]}"
    )


@refs.command("info")
@click.argument("snapshot", required=False, type=click.Path(exists=True, path_type=str))
def refs_info(snapshot):
    """Show provenance of the packaged snapshot, or of a given file."""
    from .refs import probebase

    payload = probebase.read_snapshot(Path(snapshot)) if snapshot else probebase.bundled_snapshot()
    source = payload.get("source", {})
    click.echo(f"source: {source.get('url') or source.get('origin')}")
    click.echo(
        f"retrieved: {source.get('retrieved_at') or source.get('snapshot_date')}"
        f"  revision: {source.get('revision', '-')}"
    )
    click.echo(f"entries: {payload.get('count')}  unique: {payload.get('unique_names', '-')}")


@main.group("primers")
def primers_group():
    """Primer reference data: find primer-like sequences, add them locally."""


@primers_group.command("discover")
@click.argument("paths", nargs=-1, required=True, type=click.Path(exists=True, path_type=str))
@click.option("--k", type=int, default=20, show_default=True, help="End k-mer length")
@click.option("--tolerance", type=int, default=10, show_default=True, help="Offsets searched from each end")
@click.option("--min-rate", type=float, default=0.25, show_default=True)
@click.option("--max-reads", type=int, default=2000, show_default=True)
def primers_discover(paths, k, tolerance, min_rate, max_reads):
    """Over-represented end sequences the snapshot does not carry."""
    from .qc import primer_discovery

    for path in paths:
        candidates = primer_discovery.discover(
            path, k=k, tolerance=tolerance, min_rate=min_rate, max_reads=max_reads
        )
        click.echo(f"{path}: {len(candidates)} candidate(s)")
        for item in candidates:
            label = item.known or "new"
            click.echo(
                f"  {item.sequence}\t{item.end}\t{item.rate:.1%}\tgc={item.gc:.2f}\t{label}"
            )


@primers_group.command("add")
@click.option("--name", required=True, help="Name to report this primer under")
@click.option("--seq", required=True, help="IUPAC sequence, 12 bases or longer")
@click.option("--direction", type=click.Choice(["forward", "reverse"]), default=None)
@click.option("--position", default=None, help="E. coli bounds, e.g. 907-926")
@click.option("--source", default=None, help="Where the sequence came from")
def primers_add(name, seq, direction, position, source):
    """Add one primer to the local database (never modifies the packaged snapshot)."""
    from .qc import primer_data

    try:
        entry = primer_data.add_local_primer(
            name=name, seq=seq, direction=direction, position=position, source=source
        )
    except ValueError as error:
        raise click.ClickException(str(error)) from error
    click.echo(f"added {entry['name']} ({entry['seq']}) to {primer_data.local_db_path()}")


@primers_group.command("list")
def primers_list():
    """List locally added primers."""
    from .qc import primer_data

    path = primer_data.local_db_path()
    entries = primer_data.load_local()
    click.echo(f"{len(entries)} local primer(s) in {path}")
    for entry in entries:
        click.echo(f"  {entry.get('name')}\t{entry.get('pos') or '-'}\t{entry.get('seq')}")


@refs.group("taxonomy")
def refs_taxonomy():
    """Taxonomy reference data (sintax) for the taxonomy stage."""


@refs_taxonomy.command("list")
def refs_taxonomy_list():
    """List the known taxonomy references."""
    for reference in taxonomy_refs.known():
        click.echo(f"{reference.name:<12} {reference.region:<8} {reference.description}")
        click.echo(f"             {reference.url}")


@refs_taxonomy.command("status")
@click.pass_obj
def refs_taxonomy_status(cfg):
    """Show which references are present under <root>/refs, and their identity."""
    click.echo(f"refs dir: {taxonomy_refs.refs_dir(cfg.root)}")
    for reference in taxonomy_refs.known():
        fasta = taxonomy_refs.path_for(reference.name, cfg.root)
        udb = fasta.with_name(reference.udb_filename)
        if fasta.is_file():
            found = taxonomy_refs.identity(udb if udb.is_file() else fasta)
            kind = "udb" if udb.is_file() else "fasta"
            click.echo(
                f"  {reference.name:<12} present ({kind})  {found['size_bytes']} bytes  "
                f"sha256 {found['sha256'][:12]}"
            )
        else:
            click.echo(f"  {reference.name:<12} missing")


@refs_taxonomy.command("fetch")
@click.argument("name", type=click.Choice(list(taxonomy_refs.KNOWN)))
@click.option("--force", is_flag=True, default=False, help="Rebuild even when present")
@click.option("--ttl-days", type=int, default=None, help="Rebuild when older than this")
@click.option("--no-udb", is_flag=True, default=False, help="Skip building the vsearch UDB")
@click.pass_obj
def refs_taxonomy_fetch(cfg, name, force, ttl_days, no_udb):
    """Download and assemble a known taxonomy reference under <root>/refs."""
    found = taxonomy_refs.fetch(
        name, cfg.root, force=force, ttl_days=ttl_days, build_udb=False if no_udb else None
    )
    click.echo(f"{name}: {found['path']}")
    click.echo(f"  {found['size_bytes']} bytes  sha256 {found['sha256'][:12]}")


@main.command("setup")
@click.option("--markers", default=None, help="Comma-separated markers to support (default: ask)")
@click.option(
    "--yes", "assume_yes", is_flag=True, default=False, help="Take the defaults, do not prompt"
)
@click.option(
    "--plan", is_flag=True, default=False, help="Show what would be installed; download nothing"
)
@click.pass_obj
def setup(cfg, markers, assume_yes, plan):
    """Install the reference data for the markers you want to support.

    Asks which markers to support (16S is the default), then fetches each marker's references
    under <root>/refs. A reference with no direct URL (UNITE, for ITS) is walked through by
    hand: the command prints the page, asks for the file you downloaded, checks and converts
    it, and puts it beside the others.
    """
    from .qc import marker as marker_module
    from .refs import taxonomy as tax

    if markers:
        chosen = [m.strip() for m in markers.split(",") if m.strip()]
    elif assume_yes:
        chosen = [marker_module.DEFAULT_MARKER]
    else:
        raw = click.prompt(
            "Markers to support (comma-separated)",
            default=marker_module.DEFAULT_MARKER,
            show_default=True,
        )
        chosen = [m.strip() for m in raw.split(",") if m.strip()]

    for marker in chosen:
        rules = marker_module.rules_for(marker)
        if rules is None:
            raise click.ClickException(
                f"unknown marker: {marker!r} (known: {', '.join(sorted(marker_module.RULES))})"
            )
        refs = tax.references_for_marker(marker)
        names = ", ".join(r.name for r in refs) if refs else "no reference registered"
        click.echo(f"\n{marker}: {names}")
        for ref in refs:
            if ref.manual:
                click.echo(f"  {ref.name}: no direct link. Download it from:\n    {ref.url}")
                if plan:
                    continue
                path = click.prompt(
                    f"  Path to the downloaded file for {ref.name}", default="", show_default=False
                )
                if not path.strip():
                    click.echo(f"  skipped {ref.name}")
                    continue
                try:
                    payload = tax.install_manual(ref.name, path.strip(), cfg.root)
                except AmpliconflowError as error:
                    raise click.ClickException(str(error)) from error
                click.echo(
                    f"  installed {ref.name}: {payload.get('sequences', '?')} records -> "
                    f"{payload.get('sintax_fasta')}"
                )
            elif plan:
                click.echo(f"  {ref.name}: would fetch {ref.url}")
            else:
                click.echo(f"  fetching {ref.name} ...")
                try:
                    tax.fetch(ref.name, cfg.root)
                except AmpliconflowError as error:
                    raise click.ClickException(str(error)) from error
                click.echo(f"  {ref.name}: ok")
    click.echo(f"\nrefs dir: {tax.refs_dir(cfg.root)}")


def _report_skipped(accession: str, skipped: list[tuple[str, str]], limit: int = 10) -> None:
    """Say which runs the strategy/read filters kept out of the download, and why."""
    if not skipped:
        return
    click.echo(f"{accession}: {len(skipped)} run(s) skipped before download")
    for run_accession, reason in skipped[:limit]:
        click.echo(f"  {run_accession}: {reason}")
    if len(skipped) > limit:
        click.echo(f"  ... and {len(skipped) - limit} more")


@main.command()
@click.argument("accession")
@click.option("--out", "out_dir", required=True, type=click.Path(path_type=str))
@click.option("--source", type=click.Choice(["ena"]), default="ena", show_default=True)
@click.option("--max-runs", type=int, default=None, help="Cap the runs downloaded")
@click.option(
    "--strategy",
    "strategies",
    multiple=True,
    default=("AMPLICON",),
    show_default=True,
    help="Download only these library strategies; the rest are skipped before the download. "
    "Repeat to add one; --strategy '' downloads every strategy.",
)
@click.option(
    "--max-reads-per-run",
    type=int,
    default=20_000_000,
    show_default=True,
    help="Skip a run whose declared read count is above this (0 = no cap).",
)
@click.option("--jobs", type=int, default=4, show_default=True, help="Files downloaded at once")
@click.option("--reads-dir", default="reads", show_default=True)
@click.pass_obj
def download(
    cfg, accession, out_dir, source, max_runs, strategies, max_reads_per_run, jobs, reads_dir
):
    """Download a study's reads (ENA), streaming and skipping files already present."""
    from .cache import MetadataCache
    from .download import download_study, select_runs
    from .sources.ena import ENASource, looks_like_run
    from .sources.raw import RawStore

    cache = (
        MetadataCache(cfg.path("cache"), ttl_days=cfg.cache_ttl_days) if cfg.cache_enabled else None
    )
    source_ena = ENASource(cache=cache, store=RawStore(cfg.path("raw")))
    if looks_like_run(accession):
        single = source_ena.run_by_accession(accession)
        runs = [single] if single else []
    else:
        runs, skipped = select_runs(
            source_ena.fetch_runs(accession),
            strategies=strategies,
            max_reads_per_run=max_reads_per_run,
        )
        _report_skipped(accession, skipped)
        if max_runs:
            runs = runs[:max_runs]
    if not runs:
        raise click.ClickException(f"no runs found for {accession}")
    dest = Path(out_dir) / reads_dir
    summary = download_study(runs, dest, jobs=jobs)
    click.echo(
        f"{accession}: {summary['files']} file(s), {summary['bytes']} bytes, "
        f"{summary['skipped']} already present"
    )
    for item in summary["results"]:
        if "error" in item:
            click.echo(f"  failed {item['url']}: {item['error']}")
    click.echo(f"reads -> {dest}")
    if summary["failed"]:
        raise SystemExit(1)


def _run_summary(result) -> dict:
    """The machine-readable shape of a run, for the global --json."""
    manifest = result.manifest
    return {
        "study": manifest.study_accession,
        "stages": manifest.stages,
        "exit_status": manifest.exit_status,
        "passed": result.passed,
        "runs": [
            {
                "run_accession": outcome.run_accession,
                "gate_passed": outcome.gate_passed,
                "identity_call": outcome.identity_call,
                "identity_method": outcome.identity_method,
                "primer_state": outcome.primer_state,
                "read_count": outcome.read_count,
                "trimmed_path": outcome.trimmed_path,
                "merged_path": outcome.merged_path,
                "failed_checks": list(outcome.failed_checks),
            }
            for outcome in result.outcomes
        ],
        "feature_table": None
        if manifest.feature_table is None
        else manifest.feature_table.model_dump(),
        "manifest": str(_manifest_path(result.out)),
    }


def _config_summary(cfg) -> dict:
    """The machine-readable shape of the resolved configuration."""
    return {
        "root": str(cfg.root),
        "tmp_dir": str(cfg.tmp_path()),
        "cache_enabled": cfg.cache_enabled,
        "cache_ttl_days": cfg.cache_ttl_days,
        "preset": cfg.preset,
        "config_path": str(cfg.config_path) if cfg.config_path else None,
        "settings": cfg.settings.model_dump(),
    }


@enrich.command("review")
@click.argument("accession")
@click.option("--accept", multiple=True, help="A DOI, PMID or PMC id to accept (repeatable)")
@click.option("--reject", multiple=True, help="A DOI, PMID or PMC id to reject (repeatable)")
@click.option(
    "--review",
    "review_path",
    default=None,
    type=click.Path(path_type=str),
    help="Review file (default: <root>/review/<accession>.json)",
)
@click.pass_obj
def enrich_review(cfg, accession, accept, reject, review_path):
    """Review a study's papers: list the matches and the leads, and record a decision.

    Reads the artifact `enrich publications` wrote, so the search is not repeated. A
    decision is remembered in the study's review file and applied on the next run of
    `enrich publications`.
    """
    from .enrich.review import load_review, merge_review, save_review
    from .storage import formats

    artifact_path = cfg.path("publications", f"{accession}.json")
    if not Path(artifact_path).exists():
        raise click.ClickException(
            f"no artifact at {artifact_path}; run `ampflow enrich publications {accession}` first"
        )
    artifact = formats.read_json(artifact_path)
    review_file = review_path or cfg.path("review", f"{accession}.json")
    review = merge_review(load_review(review_file), accept=list(accept), reject=list(reject))
    if accept or reject:
        save_review(review_file, review)

    publications = artifact.get("publications", [])
    candidates = artifact.get("candidates", [])
    if cfg.as_json:
        click.echo(
            json.dumps(
                {
                    "accession": accession,
                    "publications": publications,
                    "candidates": candidates,
                    "review": review.model_dump(),
                },
                indent=2,
            )
        )
        return
    click.echo(f"{accession}: {len(publications)} match(es), {len(candidates)} lead(s)")
    for publication in publications:
        name = publication.get("doi") or publication.get("id")
        click.echo(
            f"  match  [{(publication.get('match') or '?')}] {name}  {publication.get('title')}"
        )
    for publication in candidates:
        name = publication.get("doi") or publication.get("id")
        click.echo(f"  lead   {name}  {publication.get('title')}")
    if review.is_empty():
        click.echo(f"review: none yet ({review_file})")
    else:
        click.echo(
            f"review: accept {review.accept or '-'}; reject {review.reject or '-'} ({review_file})"
        )


if __name__ == "__main__":  # pragma: no cover
    main()
