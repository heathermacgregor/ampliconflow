# Command line

`ampflow <command> --help` is authoritative for options and defaults; this page is the
map. Every command resolves the same configuration, so `--preset`, `--config`, `--root`,
`--tmp-dir` and `--json` work before the command name.

| Command | What it does |
| --- | --- |
| `ampflow find` | search ENA or SRA for studies matching a filter |
| `ampflow run` | process reads end to end: discover, QC, gate, trim, feature table |
| `ampflow status` | what a run directory contains, from its manifest |
| `ampflow qc` | QC one or more read files: primers, marker identity, reads, gate |
| `ampflow trim` | trim primers, adapters and barcode leaders into a new directory |
| `ampflow platform` | infer instrument, chemistry and encoding from the reads |
| `ampflow tree` | align a run's features and build its tree beside them |
| `ampflow publish` | convert a run into the web release layout |
| `ampflow validate-release` | check a release against the web contract |
| `ampflow analyze` | downstream diversity and ordination (optional) |
| `ampflow refs` | primer and taxonomy references: list, status, fetch, update |
| `ampflow setup` | install reference data for a marker |
| `ampflow config` | show resolved settings, presets, machine suggestion |
| `ampflow cache` | inspect or clear the metadata cache |
| `ampflow refresh-metadata` | re-read a study's sample rows into a run |
| `ampflow import-h5ad` | import a legacy h5ad as a release |

## Exit behaviour

A study that fails the QC gate is reported as excluded, with the rule that excluded it.
That is not a command failure: `run` exits non-zero only when the work could not be done,
not when the data was judged unfit.

## JSON

`--json` before the command makes the output machine-readable. `ampflow status --json` and
`ampflow platform --json` are the two most useful in a batch script.
