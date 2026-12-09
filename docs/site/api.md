# API and CLI

## CLI

```bash
ampflow --help
```

| Command | Purpose |
| --- | --- |
| `ampflow find` | Search ENA for studies matching a filter |
| `ampflow download` | Fetch a study's reads, md5 checked |
| `ampflow qc` | QC report per file: primers, identity, reads, gate |
| `ampflow trim` | Trim primers, adapters and barcode leaders |
| `ampflow run` | End to end: discover, QC, trim, merge, denoise, taxonomy |
| `ampflow status` | What a run directory contains |
| `ampflow publish` | Convert a run into the release layout |
| `ampflow analyze` | Optional downstream diversity and ordination from a count table |
| `ampflow analyse` | Every applicable analysis for a release, plus the report and the SVG panels |
| `ampflow qc-release` | Post-release QC from the release files; works on releases built before the check existed |
| `ampflow batch` | One Slurm array task per study |
| `ampflow config` | Show resolved settings and presets |
| `ampflow refs` | Primer and taxonomy references |

Every command accepts `--json` for machine-readable output and `-v` for more detail.

## Python

```python
from ampliconflow.sources.ena import ENASource
from ampliconflow.ingest import ingest_study

source = ENASource()
summary = ingest_study(source, "PRJNA1297592", "out/")
print(summary["runs"], summary["samples"], summary["experiments"])
```

## Site bundle

The portal reads `bundle.json` per study. Its schema is described in [Release contract](release-contract.md); the bundle adds the page-level fields (ordinations, tests, composition, publications, downloads) computed from the release.

## Analyses and figures

`ampflow analyse <release> --all` writes `analysis/analysis_report.md`,
`analysis/analysis_report.json` and one SVG per panel under `analysis/figures/`. `--analysis <name>`
runs a single analysis, `--list` shows what applies to the release and what does not, and
`--no-figures` writes the report only. The figure modules are importable on their own:

```python
from ampliconflow.downstream.render import render_panels
from ampliconflow.downstream.runner import context_for_release

context = context_for_release("PRJEB73799-20261008")
rendered = render_panels(context, "PRJEB73799-20261008/analysis/figures")
print(rendered.written, rendered.skipped)
```

`--analysis permanova` reports R2 and permutation p for every usable grouping factor against
Aitchison, Bray-Curtis and Jaccard, and draws `beta_effect.svg` with one marker per metric. Where
the release records a preparation batch, each factor is also permuted within that batch and
`p_within_batch` is reported, because a factor that only separates samples prepared differently is
a batch effect. `qc_` and `run_` columns are marked as diagnostics in both the report and the
figure, and a diagnostic that explains more than a study factor is called out explicitly.

The style is plain SVG, so a release needs no plotting stack to render its own figures. Panels
keep the house rules: black ink on white, a full box around the plotting area, a title centred
over the panel and wrapped rather than clipped, the key outside the panel with a heading, the
PCoA panel square with equal axis scales, and a note under the alpha panels stating the depth
they were rarefied to. A panel that cannot be drawn is named in `skipped` rather than disappearing.
