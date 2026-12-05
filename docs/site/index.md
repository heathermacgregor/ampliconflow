# ampliconflow

ampliconflow is an end-to-end amplicon pipeline with a built-in study discovery layer. It finds amplicon studies in ENA, downloads the reads, runs one documented denoising and taxonomy pipeline, and publishes each result as an open, checksummed release that a website reads directly.

It is the code behind [the study portal](https://ampflow-study-v3.pages.dev/), where every release is browsable: community structure, diversity, taxonomy, differential abundance and downloadable tables.

## What you get from a run

- A feature table and taxonomy assignment, with the reference versions recorded.
- Complete ENA metadata: sample, experiment and run records, all fields.
- QC and denoising decisions per run, in the manifest.
- A release bundle the site can read: `bundle.json`, `meta.json`, `map-samples.json` and generated downloads.

## Where to go next

- [Install](install.md) the package.
- [Process an ENA study](process-ena.md) end to end.
- [Process your own data](process-your-data.md) from a directory or sample sheet.
- Read the [release contract](release-contract.md) if you are writing a consumer.
