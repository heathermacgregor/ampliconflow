# Quickstart

## Local reads

```bash
ampflow run /path/to/reads --out /path/to/runs/STUDY --engine dada2
ampflow tree /path/to/runs/STUDY
ampflow publish /path/to/runs/STUDY --out /path/to/releases/STUDY-YYYYMMDD
```

`run` accepts three ways to name input:

- a directory of reads, as a positional argument or with `--reads DIR`
- `--samplesheet FILE`, a TSV or CSV mapping sample to `r1[, r2]`, with paths relative to
  the sheet
- with `--source ena`, a study accession, which is downloaded first

## From ENA

```bash
ampflow find --gene 16S --region V4 --env soil --geo France --min-samples 50
ampflow run PRJEB21351 --source ena --out /path/to/runs/PRJEB21351 --engine dada2
```

`find` returns candidate studies; `run` re-reads the archive's own sample rows rather than
trusting the search result.

## Checking a run

```bash
ampflow status /path/to/runs/STUDY
ampflow validate-release /path/to/releases/STUDY-YYYYMMDD
```

## Inferring the instrument from reads

The archive's platform field is often missing or wrong. This reads the files themselves:

```bash
ampflow platform /path/to/runs/STUDY            # writes qc/platform.json
ampflow platform /path/to/reads --out report.json
```

The call comes with a confidence and the reasons behind it. When the header and the read
geometry disagree, the output says so rather than picking one silently.

## What a run writes

```
STUDY/
  reads/            archived reads as downloaded, never rewritten
  metadata/         the archive's run and sample rows
  qc/               per-run QC verdicts and figures, platform.json
  trimmed/ merged/ filtered/
  cluster/features.fa
  features/         count table and taxonomy
  tree/             alignment and tree, when built
  manifest.json     the run's record
  provenance.jsonl  one line per recorded step
```
