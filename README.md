# ampliconflow

End-to-end amplicon processing with a built-in study discovery layer.
16S-first, extensible to other markers later.

- `ampflow find` - search ENA/SRA for studies matching a filter, confirm with QC checkers
- `ampflow run <dir> --out <dir>` - local end to end: discover, QC, gate, trim, and (with
  `--engine`) the ASV/OTU table. Reads from a directory, `--reads DIR`, or `--samplesheet FILE`
- `ampflow status <run-dir>` - what a run directory contains, from its manifest
- `ampflow qc <fastq...>` - QC report per file: primers, 16S identity, reads, gate
- `ampflow trim <src> <dst>` - trim primers, adapters and detected barcode leaders, then validate
- `ampflow publish <h5ad> --dataset-id X --out DIR` - convert an h5ad to the web release layout
- `ampflow refs update|info` - probeBase primer snapshot
- `ampflow refs taxonomy list|status|fetch` - taxonomy (sintax) references, cached under <root>/refs
- `ampflow analyze` - optional downstream diversity and ordination
- `ampflow config show|presets|suggest` - resolved settings, presets, machine suggestion
- `ampflow cache [--clear]` - inspect or clear the metadata response cache
- `ampflow download <study|run> --out DIR` - fetch a study's reads from ENA (md5-checked)

Status: P0-P1 done. The QC checkers, layout classification, trimming, merging and the
local end-to-end path (discover -> qc -> trim -> merge -> manifest) work today, and
`ampflow run --source ena` ingests a study's metadata raw-first. Next: P1.5 (the
engines and the ASV/OTU table), P1.6 (QC completion), P1.7 (metadata completion).
`find`, SRA ingest, enrichment and downstream are not built. See [DESIGN.md](DESIGN.md) for the architecture and
milestones, [docs/qc-controls.md](docs/qc-controls.md) for the controls behind the QC
thresholds, and [docs/metadata-plan.md](docs/metadata-plan.md) for the metadata workstream.

## Configuration and presets

Everything has a flag, and three layers sit under the flags: built-in defaults, a named
preset (`auto` reads the machine and picks one; the default), and a TOML config file
(`~/.config/ampliconflow/config.toml`, or `--config`). Environment variables and then CLI
flags override. `ampflow config show` prints the resolved values; `ampflow config suggest`
explains the machine-aware default. Options that would quietly degrade the output raise a
warning (`--strict` refuses, `--no-warnings` silences). See [docs/config-plan.md](docs/config-plan.md).

## What the QC layer measures

Per FASTQ file: read length percentiles, quality (mean Q and Q30 share), ambiguous bases,
primer detection with anchored, exact and internal rates, 16S identity (anchored primer
evidence, or a conserved-motif signature when primers were already trimmed, chosen
automatically), instrument inference from headers, chemistry fingerprints from the reads,
read layout composition (barcode, spacer, primer, adapter), orientation and merge advice,
adapters and PhiX, and a pass/warn/fail gate that exits 1 on failure. `--json` carries the
full payload.

## Install (development)

```bash
python -m venv .venv && . .venv/bin/activate
pip install -e ".[dev]"
make check
```

## Engines

`vsearch` and `qiime2`/DADA2 are external tools detected at runtime; `cutadapt`
is available as an extra (`pip install -e ".[cutadapt]"`).
