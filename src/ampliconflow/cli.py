"""ampflow command line interface."""

from __future__ import annotations

from pathlib import Path

import click

from . import __version__
from .config import Config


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
@click.option("--no-cache", is_flag=True, default=False, help="Bypass the local metadata cache")
@click.option("--json", "as_json", is_flag=True, default=False, help="Machine-readable output")
@click.option("-v", "--verbose", count=True, help="Increase verbosity")
@click.pass_context
def main(ctx, root, tmp_dir, no_cache, as_json, verbose):
    """ampliconflow: find, process and analyse amplicon studies."""
    kwargs = {"cache_enabled": not no_cache, "verbose": verbose}
    if root:
        kwargs["root"] = root
    if tmp_dir:
        kwargs["tmp_dir"] = tmp_dir
    ctx.obj = Config(**kwargs)


@main.command()
@click.argument("query", required=False)
@click.option("--gene", default=None, help="Target gene, e.g. 16S")
@click.option("--region", default=None, help="Subfragment/V-region, e.g. V4")
@click.option("--env", "environment", default=None, help="Environment, e.g. soil")
@click.option("--geo", default=None, help="Country or place name")
@click.option("--geo-near", default=None, help="lat,lon for radius search")
@click.option("--radius-km", type=float, default=None)
@click.option("--years", default=None, help="Year range, e.g. 1990-2023")
@click.option("--platform", default=None, help="Sequencing platform, e.g. illumina-miseq")
@click.option("--min-samples", type=int, default=None, help="Minimum samples per study")
@click.pass_obj
def find(cfg, query, **filters):
    """Search ENA/SRA for studies matching a filter; confirm with QC checkers."""
    raise NotImplementedError("find lands in P2 (design: DESIGN.md section 7)")


@main.command()
@click.argument("target")
@click.option("--source", type=click.Choice(["local", "ena", "sra"]), default=None)
@click.option("--engine", default=None, help="Force an engine backend")
@click.option("--dry-run", is_flag=True, default=False)
@click.pass_obj
def run(cfg, target, source, engine, dry_run):
    """Process a selection set, accession, or local path end-to-end."""
    raise NotImplementedError("run lands in P1 (local) / P3 (SRA)")


@main.command()
@click.argument("table")
@click.pass_obj
def analyze(cfg, table):
    """Optional downstream: diversity, ordination, figures."""
    raise NotImplementedError("analyze lands in P5 (ampflow[downstream])")


@main.command()
@click.argument("run_dir")
@click.pass_obj
def status(cfg, run_dir):
    """Show status of a run directory."""
    raise NotImplementedError("status lands in P1")


@main.command()
@click.option("--refresh", is_flag=True, default=False)
@click.option("--clear", is_flag=True, default=False)
@click.pass_obj
def cache(cfg, refresh, clear):
    """Inspect or manage the local metadata cache."""
    raise NotImplementedError("cache lands in P2")


@main.group()
def config():
    """Show resolved configuration (paths, cache, scratch)."""


@config.command("show")
@click.pass_obj
def config_show(cfg):
    """Print the resolved paths and settings."""
    click.echo(f"root: {cfg.root}")
    click.echo(f"tmp_dir: {cfg.tmp_path()}")
    click.echo(f"cache_enabled: {cfg.cache_enabled}")
    click.echo(f"cache_ttl_days: {cfg.cache_ttl_days}")


@main.command()
@click.argument("fastq", nargs=-1, required=True, type=click.Path(exists=True, path_type=str))
@click.option(
    "--max-reads", type=int, default=10000, show_default=True, help="Reads to sample per file"
)
@click.option(
    "--window", type=int, default=100, show_default=True, help="Bases searched at each read end"
)
@click.option(
    "--mismatches", type=int, default=2, show_default=True, help="Allowed substitutions per primer"
)
@click.option(
    "--min-rate",
    type=float,
    default=0.5,
    show_default=True,
    help="Report primers detected in at least this share of reads",
)
@click.option("--json", "as_json", is_flag=True, default=False, help="Machine-readable output")
@click.pass_obj
def qc(cfg, fastq, max_reads, window, mismatches, min_rate, as_json):
    """Check FASTQ files: primer detection, 16S content, subfragment."""
    import json as jsonlib
    from dataclasses import asdict

    from . import qc as checkers

    items = []
    for path in fastq:
        primer_report = checkers.check_primers(
            path, max_reads=max_reads, window=window, max_mismatches=mismatches
        )
        gene_report = checkers.check_16s_reads(
            path, max_reads=min(max_reads, 1000), window=window, max_mismatches=mismatches
        )
        items.append((primer_report, gene_report, checkers.verdict(gene_report)))

    if as_json:
        payload = [
            {
                "path": report.path,
                "reads_examined": report.reads_examined,
                "window": report.window,
                "max_mismatches": report.max_mismatches,
                "primers": [asdict(stat) for stat in report.stats],
                "contamination": report.contamination,
                "verdict": verdict.model_dump(mode="json"),
            }
            for report, _, verdict in items
        ]
        click.echo(jsonlib.dumps(payload, indent=2))
        return

    for report, gene_report, verdict in items:
        click.echo(report.path)
        click.echo(f"  reads examined   {report.reads_examined}")
        signal = "yes" if verdict.passed else "no"
        share = f"{gene_report.rate:.1%}"
        click.echo(f"  16S signal       {signal} ({share} of reads carry a known 16S primer)")
        if verdict.subfragment:
            click.echo(f"  subfragment      {verdict.subfragment}")
        detected = report.detected(min_rate)
        if detected:
            click.echo("  primers")
            for stat in detected[:10]:
                click.echo(
                    f"    {stat.name:<14} {stat.direction:<16} {stat.rate:>6.1%}"
                    f"  mismatches {stat.mean_mismatches:.2f}"
                )
        if report.contamination:
            parts = ", ".join(f"{name} {rate:.2%}" for name, rate in report.contamination.items())
            click.echo(f"  contamination    {parts}")


@main.command()
@click.argument("h5ad", type=click.Path(exists=True, path_type=str))
@click.option("--dataset-id", required=True, help="Dataset identifier, e.g. PRJNA851447")
@click.option("--out", "out_dir", required=True, type=click.Path(path_type=str))
@click.option("--title", default=None)
@click.option("--license", "license_id", default="CC-BY-4.0", show_default=True)
@click.option("--citation", default="")
@click.pass_obj
def publish(cfg, h5ad, dataset_id, out_dir, title, license_id, citation):
    """Convert an h5ad into the web release layout (contract v0.1)."""
    from .publish import write_release

    manifest = write_release(
        Path(h5ad),
        Path(out_dir),
        dataset_id=dataset_id,
        title=title,
        license_id=license_id,
        citation=citation,
    )
    counts = manifest["counts"]
    click.echo(
        f"wrote {out_dir}: samples={counts['samples']} runs={counts['runs']} "
        f"features={counts['features']} reads={counts['reads']}"
    )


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


if __name__ == "__main__":  # pragma: no cover
    main()
