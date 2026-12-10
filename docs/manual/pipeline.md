# The pipeline, command by command

Every stage is a command you can run on its own. Nothing is hidden inside a wrapper: if a
step fails, you rerun that step with the same arguments and the stages that already finished
are skipped.

```{figure} _static/pipeline.svg
:alt: Eight stages from study discovery to deployment, each with the command that runs it
:width: 100%

The command for each stage, in the order a study travels through them.
```

## What each command produces

**1. `ampflow find`** searches ENA or SRA and prints candidate studies with sample counts.
It reads the archive, and writes nothing into a run directory. Use it to choose a study,
not to process one.

**2. `ampflow run`** does the work: discover, QC, gate, trim, merge, feature table,
taxonomy. It accepts a study accession with `--source ena`, or local reads as a directory or
`--samplesheet`. A study that fails the gate is reported as excluded with the rule that
excluded it, which is not a command failure.

**3. `ampflow status`** prints what the run directory actually contains, from the manifest.
This is the check to run before trusting a table.

**4. `ampflow tree`** aligns `cluster/features.fa` with `mafft --auto` and builds the tree
with `FastTree -nt`, writing `tree/features.aligned.fa` and `tree/tree.nwk`. A tree is an
annex: the table stands without it.

**5. `ampflow analyze`** runs the downstream statistics on the table, through the
compositional chain: prevalence filter, closure, CLR or Hellinger, then PCoA, NMDS,
PERMANOVA and PERMDISP. Each transform in the chain is recorded with its parameters and the
step it consumed.

**6. `ampflow publish`** writes the release: the count table, representative sequences,
taxonomy, samples, runs, tree, QC, `provenance.jsonl`, `manifest.json`, `checksums.txt` and
the RO-Crate metadata.

**7. `ampflow validate-release`** checks the release against the web contract: every file in
the manifest exists with the recorded size and hash, and the required files are present.
This is what catches a release that looks fine until a consumer tries to read it.

**8. Hosting is yours, and it is optional.** A release is a self-contained directory:
tables, sequences, taxonomy, metadata, tree, QC, provenance, manifest and checksums. Copy it
to any host, or read it from disk. Nothing in steps 1 to 7 assumes a particular web server,
and the pipeline never writes outside the paths you give it. This step is drawn as a
reminder that publishing data is a separate act, not as a required command.

## Resuming

A stage whose products exist is skipped unless `--force` is set. So a run interrupted at the
feature table resumes there, not at the download, and `ampflow tree` on a finished run costs
an alignment rather than a denoise.

## Recording

Each stage appends to `provenance.jsonl` in the run directory: tool, version, parameters,
input and output hashes, command line, host and timestamps. `ampflow publish` copies that
file into the release and names it in `manifest.json`, so the record travels with the data.
