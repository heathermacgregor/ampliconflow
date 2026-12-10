# Quickstart

## Reads on this machine

```bash
ampflow run /path/to/reads --out /path/to/runs/STUDY --engine dada2
ampflow tree /path/to/runs/STUDY
ampflow publish /path/to/runs/STUDY --out /path/to/releases/STUDY-YYYYMMDD
```

`run` accepts the input in three ways:

- a directory of reads, as the first argument or with `--reads DIR`;
- a sample sheet with `--samplesheet FILE`. The file is a TSV or a CSV. Each row gives a sample and one or two read files. The paths are relative to the sheet;
- a study accession with `--source ena`. The pipeline downloads the study first.

## From ENA

```bash
ampflow find --gene 16S --region V4 --env soil --geo France --min-samples 50
ampflow run PRJEB21351 --source ena --out /path/to/runs/PRJEB21351 --engine dada2
```

`find` prints candidate studies. `run` reads the sample rows from the archive again. It does not use the search result as the record.

## Check a run

```bash
ampflow status /path/to/runs/STUDY
ampflow validate-release /path/to/releases/STUDY-YYYYMMDD
```

## Infer the instrument from the reads

The platform field in the archive is often missing or wrong. This command reads the files.

```bash
ampflow platform /path/to/runs/STUDY            # writes qc/platform.json
ampflow platform /path/to/reads --out report.json
```

The command gives a confidence value and the reasons for the result. If the header and the read geometry disagree, the output says so. It does not choose one value without a message.

## The files a run writes

```
STUDY/
  reads/            the archived reads, as downloaded and never rewritten
  metadata/         the run and sample rows from the archive
  qc/               one QC verdict and one figure for each run; platform.json
  trimmed/ merged/ filtered/
  cluster/features.fa
  features/         the count table and the taxonomy
  tree/             the alignment and the tree, when built
  manifest.json     the record of the run
  provenance.jsonl  one line for each recorded step
```
