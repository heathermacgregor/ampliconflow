# ampliconflow

ampliconflow is a Python package that finds amplicon studies in ENA, downloads the reads, runs one documented denoising and taxonomy pipeline, and publishes each result as a checksummed release. A website reads the release directly.

The package is the code behind [the study portal](https://ampflow-study-v3.pages.dev/). The portal shows each release: community structure, diversity, taxonomy, differential abundance and downloadable tables.

## Getting started

- [Installation](install.md): install the package and its optional extras.
- [Quickstart](getting-started.md): run one study from ENA to a release.
- [Process your own data](process-your-data.md): run from a directory or a sample sheet.

## User guide

The user guide explains each step and the records it writes.

- [Process an ENA study](process-ena.md): discovery, download, QC, trim, merge, denoise, taxonomy.
- [Process your own data](process-your-data.md): a local directory, a sample sheet, and the options that change the result.
- [The release contract](release-contract.md): the files in a release, their columns, and what a consumer can rely on.

## API reference

- [Command line and Python](api.md): every command, its options, and the modules you can import.

## About

- [Citation](citation.md): cite the package and the data.
- [Version history](version-history.md): what changed in each release.

## What one run produces

A run writes these outputs:

- a feature table and a taxonomy assignment, with the reference versions recorded;
- the ENA metadata for each sample, experiment and run, with all fields kept;
- the QC and denoising decisions for each run, in the manifest;
- a release bundle that the site reads: `bundle.json`, `meta.json`, `map-samples.json` and the generated downloads.

Each release also carries a post-release QC report. The report lists the checks, the figures and the fields that the release cannot answer. To run it on an existing release, use `ampflow qc-release`.
