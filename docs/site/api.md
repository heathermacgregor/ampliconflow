# API and CLI

## Command line

Run `ampflow --help` to see all commands.

| Command | Function |
| --- | --- |
| `ampflow find` | Find studies in ENA that match a filter. |
| `ampflow download` | Download the reads for a study. The command checks the MD5. |
| `ampflow qc` | Write one QC report for each file. The report gives the primers, the identity, the reads and the gate result. |
| `ampflow trim` | Remove primers, adapters and barcode leaders. |
| `ampflow run` | Run all stages. The stages are discovery, QC, trim, merge, denoise and taxonomy. |
| `ampflow status` | Show the contents of a run directory. |
| `ampflow publish` | Convert a run into the release layout. |
| `ampflow analyze` | Run the downstream diversity and ordination analyses on a count table. This command is optional. |
| `ampflow analyse` | Run all applicable analyses on a release. Write the report and the SVG panels. |
| `ampflow qc-release` | Run the post-release QC from the release files. This command also works on releases made before the check. |
| `ampflow batch` | Make one Slurm array task for each study. |
| `ampflow config` | Show the settings and presets in use. |
| `ampflow refs` | Show the primer and taxonomy references. |

Each command accepts these options:

- `--json` gives machine-readable output.
- `-v` gives more detail.

## Python

```python
from ampliconflow.sources.ena import ENASource
from ampliconflow.ingest import ingest_study

source = ENASource()
summary = ingest_study(source, "PRJNA1297592", "out/")
print(summary["runs"], summary["samples"], summary["experiments"])
```

## Site bundle

The portal reads one `bundle.json` file for each study. The [Release contract](release-contract.md) gives the schema.

The bundle adds the fields that the portal pages use: ordinations, tests, composition, publications and downloads. The release supplies these values.

## Analyses and figures

Use this command to run all applicable analyses:

```bash
ampflow analyse <release> --all
```

The command writes these files:

- `analysis/analysis_report.md`
- `analysis/analysis_report.json`
- one SVG file for each panel, in `analysis/figures/`

The command has these options:

- `--analysis <name>` runs one analysis.
- `--list` shows which analyses apply to the release and which do not.
- `--no-figures` writes the report only.

You can also import the figure modules:

```python
from ampliconflow.downstream.render import render_panels
from ampliconflow.downstream.runner import context_for_release

context = context_for_release("PRJEB73799-20261008")
rendered = render_panels(context, "PRJEB73799-20261008/analysis/figures")
print(rendered.written, rendered.skipped)
```

### PERMANOVA

Use `--analysis permanova` to test each grouping factor. The command does these steps:

1. It calculates R2 and the permutation p value for three distances: Aitchison, Bray-Curtis and Jaccard.
2. It draws `beta_effect.svg`. The figure has one marker for each metric.

Some releases record a preparation batch. For these releases, the command also permutes the labels inside the batch. It writes the result to `p_within_batch`.

Use `p_within_batch` to find batch effects. A factor that only separates samples prepared in different batches is a batch effect.

Columns with the prefixes `qc_` and `run_` are diagnostic columns. The report and the figure mark these columns. If a diagnostic column explains more than a study factor, the report says so.

### Figure style

All figures are plain SVG files. A release does not need a plotting library to draw its own figures.

The panels obey these rules:

- Black ink on a white page.
- A full box around the plot area.
- A title above the panel. The title is centred. Long titles wrap to a second line. The title does not go off the panel.
- The key is outside the panel. The key has a heading.
- The PCoA panel is square. Both axes use the same scale.
- A note below the alpha panels gives the sequencing depth used for rarefaction.

If the command cannot draw a panel, it writes the panel name to `skipped`. The panel does not disappear without a message.

## Python API reference

### `ampliconflow.ingest.ingest_study`

```python
ingest_study(source, accession, out)
```

Reads the study metadata and the run list from a source, then writes the study bundle.

| Parameter | Type | Description |
| --- | --- | --- |
| `source` | source object | The source to read from. `ENASource` reads ENA. |
| `accession` | str | The study accession, for example `PRJNA1297592`. |
| `out` | str or Path | The directory for the bundle. |

Returns a dict with three counts: `runs`, `samples` and `experiments`.

### `ampliconflow.downstream.runner.context_for_release`

```python
context_for_release(release)
```

Reads a release directory. Returns the samples, the count matrix, the feature list and the taxonomy.

| Parameter | Type | Description |
| --- | --- | --- |
| `release` | str or Path | The release directory. It must contain `samples.parquet` and at least one table in `tables/`. |

Raises `ValueError` when the count table cannot be aligned with the samples. That happens when `tables/sample_index.tsv` is missing or stale.

### `ampliconflow.downstream.render.render_panels`

```python
render_panels(context, out_dir)
```

Draws the panels that the release can support, and writes one SVG file for each panel.

| Parameter | Type | Description |
| --- | --- | --- |
| `context` | Context | The value returned by `context_for_release`. |
| `out_dir` | str or Path | The directory for the SVG files. The command creates it if needed. |

Returns an object with two attributes:

- `written`: a dict that maps a panel name to its path.
- `skipped`: a dict that maps a panel name to the reason it was not drawn.
