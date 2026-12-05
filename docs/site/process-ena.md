# Process an ENA study

Any public study accession works: `PRJEB`, `PRJNA`, `PRJDB`, `ERP`, `SRP`.

## 1. Find it

```bash
ampflow find --marker 16S --environment soil --limit 20
```

`find` searches ENA, reads the experiment records, and shows what it found before anything is downloaded.

## 2. Download the reads

```bash
ampflow download PRJNA1297592 --out reads/ --jobs 4
```

Files are md5-checked. `--max-runs` caps a large study while you test.

## 3. QC

```bash
ampflow qc reads/*.fastq.gz
```

The report gives primers, 16S identity, read counts and the gate decision per file.

## 4. Run the pipeline

```bash
ampflow run reads/ --out run --engine dada2
```

Set the subfragment when the archive record is ambiguous:

```bash
ampflow run reads/ --out run --engine dada2 --region V3-V4
```

## 5. Publish

```bash
ampflow publish run/table.h5ad --dataset-id PRJNA1297592 --out release/
```

## Notes that save time

- A study can hold more than one subfragment. The release keeps one table per region; do not merge regions.
- Large studies take hours. Run inside `screen` or under Slurm; `ampflow batch` writes one array task per study.
