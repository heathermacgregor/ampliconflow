"""ampflow command line interface."""

from __future__ import annotations

import click

from . import __version__
from .config import Config


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, prog_name="ampflow")
@click.option("--root", type=click.Path(path_type=str), default=None, help="State root directory")
@click.option("--no-cache", is_flag=True, default=False, help="Bypass the local metadata cache")
@click.option("--json", "as_json", is_flag=True, default=False, help="Machine-readable output")
@click.option("-v", "--verbose", count=True, help="Increase verbosity")
@click.pass_context
def main(ctx, root, no_cache, as_json, verbose):
    """ampliconflow: find, process and analyse amplicon studies."""
    kwargs = {"cache_enabled": not no_cache, "verbose": verbose}
    if root:
        kwargs["root"] = root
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


if __name__ == "__main__":  # pragma: no cover
    main()
