# ampliconflow

End-to-end amplicon processing with a built-in study discovery layer.
16S-first, extensible to other markers later.

- `ampflow find` - search ENA/SRA for studies matching a filter, confirm with QC checkers
- `ampflow run <dir> --out <dir>` - local end to end: discover, QC, gate, trim, manifest
- `ampflow status <run-dir>` - what a run directory contains, from its manifest
- `ampflow qc <fastq...>` - QC report per file: primers, 16S identity, reads, gate
- `ampflow trim <src> <dst>` - trim primers, adapters and detected barcode leaders, then validate
- `ampflow publish <h5ad> --dataset-id X --out DIR` - convert an h5ad to the web release layout
- `ampflow refs update|info` - probeBase primer snapshot
- `ampflow analyze` - optional downstream diversity and ordination

Status: P1 in progress. The QC checkers, layout classification, trimming and the local
end-to-end path (discover -> qc -> trim -> manifest) work today. `find`, ENA/SRA ingest,
the engines and downstream are stubs. See [DESIGN.md](DESIGN.md) for the architecture and
milestones, [docs/qc-controls.md](docs/qc-controls.md) for the controls behind the QC
thresholds, and [docs/metadata-plan.md](docs/metadata-plan.md) for the metadata workstream.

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
