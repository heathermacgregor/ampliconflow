# Release contract

A release is one directory per study, named `<accession>-<date>`. Consumers can rely on these files.

| File | Content |
| --- | --- |
| `manifest.json` | Counts, processing parameters, tool versions, reference hashes, quality checks |
| `summary.json` | Human-readable release summary |
| `samples.parquet` | One row per sample, with metadata |
| `runs.parquet` | One row per run |
| `features.parquet` | Features with taxonomy and provenance |
| `taxonomy.tsv.gz` | Assignment table |
| `tables/<study>.<region>.biom.gz` | Feature table per subfragment |
| `metadata/<study>.samples.json` | Complete sample records |
| `metadata/<study>.experiments.json` | Complete experiment records |
| `metadata/<study>.runs.json` | Complete run records |
| `metadata/<study>.enrichment.json` | Publications, methods and per-sample paper fields |

## Site bundle

The website reads a smaller bundle per study: `bundle.json`, `meta.json` and `map-samples.json`. It is generated from the release, never edited by hand, and carries the fields the page renders plus the downloads it offers.

## Rules

- One table per subfragment. A study with several regions has several tables; they are not merged.
- Counts are integers; proportions are computed by the consumer.
- A missing value is `null`, never zero, and `unknown` is used only for method provenance.
