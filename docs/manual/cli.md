# Command line

Run `ampflow <command> --help` to see the options and the default values for that command. This page gives the map.

Every command reads the same configuration. These options go before the command name:

| Option | Function |
| --- | --- |
| `--preset` | Select a preset. |
| `--config` | Select a configuration file. |
| `--root` | Select the root directory for state and references. |
| `--tmp-dir` | Select the directory for temporary files. |
| `--json` | Write machine-readable output. |

## Commands

| Command | Function |
| --- | --- |
| `ampflow find` | Search ENA or SRA for studies that match a filter. |
| `ampflow run` | Process the reads from start to finish: discover, QC, gate, trim, merge, denoise, taxonomy. |
| `ampflow status` | Show the contents of a run directory, from its manifest. |
| `ampflow qc` | Run QC on one or more read files. The report gives the primers, the marker identity, the reads and the gate result. |
| `ampflow trim` | Remove primers, adapters and barcode leaders. Write the result to a new directory. |
| `ampflow platform` | Infer the instrument, the chemistry and the encoding from the reads. |
| `ampflow tree` | Align the features of a run and build the tree beside them. |
| `ampflow publish` | Convert a run into the release layout for the web site. |
| `ampflow validate-release` | Check a release against the web contract. |
| `ampflow analyse` | Run all applicable analyses on a release. Write the report and the SVG panels. |
| `ampflow qc-release` | Run the post-release QC from the release files. This command also works on releases made before the check. |
| `ampflow analyze` | Run the downstream diversity and ordination analyses on a count table. This command is optional. |
| `ampflow batch` | Make one Slurm array task for each study. |
| `ampflow refs` | Work with the primer and taxonomy references: list, status, fetch, update. |
| `ampflow setup` | Install the reference data for a marker. |
| `ampflow config` | Show the settings, the presets and the suggested machine values. |
| `ampflow cache` | Inspect or clear the metadata cache. |
| `ampflow refresh-metadata` | Read the sample rows of a study again, into a run. |
| `ampflow import-h5ad` | Import a legacy h5ad file as a release. |

## Exit behaviour

A study that fails the QC gate is reported as excluded. The report gives the rule that excluded it.

This is not a command failure. `run` exits with a non-zero code only when the work could not be done. It does not exit with a non-zero code when the data is judged unfit.

`analyse` and `qc-release` exit with a non-zero code when the release cannot be read, for example when the count table cannot be aligned with the samples.

## Downstream analysis

Use this command to run all applicable analyses on a release:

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

### PERMANOVA

Use `--analysis permanova` to test each grouping factor. The command does these steps:

1. It calculates R2 and the permutation p value for three distances: Aitchison, Bray-Curtis and Jaccard.
2. It draws `beta_effect.svg`. The figure has one marker for each metric.

Some releases record a preparation batch. For these releases, the command also permutes the labels inside the batch. It writes the result to `p_within_batch`.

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
