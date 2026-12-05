# Getting started

One study, from accession to release. Every stage writes what it did, so you can inspect before publishing.

```bash
ampflow download PRJNA1297592 --out reads/     # reads, md5 checked
ampflow qc reads/*.fastq.gz                    # primers, 16S identity, counts
ampflow run reads/ --out run --engine dada2    # trim, merge, denoise, taxonomy
ampflow status run                             # what the run contains
```

`ampflow run` is the end-to-end path. `ampflow qc`, `ampflow trim` and `ampflow merge` are the individual stages when you need to stop and look.

## What a run directory contains

- `metadata/`: the archive records, kept raw, plus `<study>.runs.json`, `<study>.samples.json` and `<study>.experiments.json`.
- `tables/`: the feature table per subfragment.
- `features.parquet` and `taxonomy.tsv.gz`: features with their assignment.
- `manifest.json`: counts, parameters, tool versions, reference hashes.
- `qc/`: per-run decisions.

## Publishing

```bash
ampflow publish run/table.h5ad --dataset-id MYSTUDY --out release/
```

`publish` writes the release layout and refuses a release that fails the quality gate, naming the check that failed.

## Next

- [Process an ENA study](process-ena.md)
- [Process your own data](process-your-data.md)
- [Release contract](release-contract.md)
