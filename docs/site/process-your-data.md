# Process your own data

## From a directory of FASTQ files

```bash
ampflow run my_reads/ --out my_run --engine dada2
```

Paired files are matched by name. `ampflow qc` first if you want to see primers and identity before denoising.

## From a sample sheet

A sample sheet is how you attach your own metadata. Every column becomes a per-sample field in the release.

```tsv
sample	fastq_1	fastq_2	plot	treatment	pH
S1	reads/S1_R1.fastq.gz	reads/S1_R2.fastq.gz	A	control	6.4
S2	reads/S2_R1.fastq.gz	reads/S2_R2.fastq.gz	A	amended	6.1
```

```bash
ampflow run --samplesheet samples.tsv --reads my_reads/ --out my_run --engine dada2
```

## Trim primers yourself

```bash
ampflow trim my_reads/ trimmed/ --primers 515F/806R
```

Trimming detects primer and adapter matches, removes barcode leaders, then validates the result.

## Publish

```bash
ampflow publish my_run/table.h5ad --dataset-id MYSTUDY --out release/
```

The release is a directory of JSON, Parquet and CSV that any consumer can read without the pipeline.
