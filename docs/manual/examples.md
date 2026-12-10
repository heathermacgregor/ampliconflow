# Examples

Each example is a complete sequence of commands for one task. Replace the study accessions and the paths with your own.

## Example 1: process one study from ENA

Find a study that fits the question. The filter is a prefilter, not a confirmed call.

```bash
ampflow find --gene 16S --region V4 --env soil --geo France --min-samples 50
```

Run one of the studies that `find` prints. The pipeline reads the sample rows from the archive again, so the search result is not the record.

```bash
ampflow run PRJEB21351 --source ena --out runs/PRJEB21351 --engine dada2
```

Check what the run wrote before you use the table.

```bash
ampflow status runs/PRJEB21351
```

## Example 2: process reads on this machine

Use a directory when the reads are already paired by name.

```bash
ampflow run /data/reads --out runs/LOCAL-01 --engine vsearch
```

Use a sheet when the read names do not pair, or when a sample has one file. The sheet is TSV or CSV. Each row gives a sample and one or two read files, and the paths are relative to the sheet.

```bash
ampflow run --samplesheet samples.tsv --out runs/LOCAL-02 --engine dada2
```

## Example 3: build the tree later

A tree is an annex. If the run stopped before the tree, or the aligner was missing, build the tree now. This costs the alignment, not the denoise.

```bash
ampflow tree runs/PRJEB21351 --threads 4
ampflow publish runs/PRJEB21351 --out releases/PRJEB21351-20261209
```

The tree travels with the release after the second command.

## Example 4: publish and verify a release

```bash
ampflow publish runs/PRJEB21351 \
  --out releases/PRJEB21351-20261209 \
  --title "Soil 16S, V4" \
  --license CC-BY-4.0
```

The `publish` command runs the quality gate. It refuses a release when too few runs pass QC. `--publication` sets the strict defaults: a strict release and at most half of the features unclassified at domain.

Check the release against the web contract. This finds a release that looks correct until a consumer reads it.

```bash
ampflow validate-release releases/PRJEB21351-20261209
```

## Example 5: run the analyses on an existing release

This works on a release that was built before the analyses existed. The command reads the release, not the run directory.

```bash
ampflow analyse releases/PRJEB21351-20261209 --all
```

See what the release supports, and why it skips the rest.

```bash
ampflow analyse releases/PRJEB21351-20261209 --list
```

Run one analysis only, without the figures.

```bash
ampflow analyse releases/PRJEB21351-20261209 --analysis permanova --no-figures
```

Check the release against its own files. This is the post-release QC: depth, taxonomy coverage, primer trimming, sample index, checksums and usable grouping columns.

```bash
ampflow qc-release releases/PRJEB21351-20261209
```

The QC writes `qc_report.md` and `qc_report.json` beside the release. A field that the release does not carry is reported as `not_recorded`, which is a warning and not a pass.

## Example 6: a batch of studies on Slurm

Write the job files for a list of studies. The command makes one array task for each study.

```bash
ampflow --preset auto batch emit studies.txt --out slurm
bash slurm/submit.sh
```

`--preset auto` reads the allocation. The job uses the CPUs that Slurm gave it, not the full node.

## Example 7: work with the references

The pipeline keeps the taxonomy and identity references under the state root.

```bash
ampflow refs taxonomy list
ampflow refs taxonomy fetch
ampflow refs taxonomy status
```

`ampflow refs taxonomy status` shows which references are present, their version and their hash. A release records the reference that the taxonomy used, so a reader can tell which release ran against which reference.

## Example 8: restart a stage

The pipeline skips a stage when its products exist. Use `--force` to run a stage again.

```bash
ampflow tree runs/PRJEB21351 --force
```

A run that stopped at the feature table resumes at the feature table. The reads are not downloaded a second time.
