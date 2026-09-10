# ampliconflow

End-to-end amplicon processing with a built-in study discovery layer.
16S-first, extensible to other markers later.

- `ampflow find` - search ENA/SRA for studies matching a filter, confirm with QC checkers
- `ampflow run` - ingest (local / ENA / SRA) and process a study end-to-end
- `ampflow analyze` - optional downstream diversity and ordination

Status: P0 scaffold. See [DESIGN.md](DESIGN.md) for the full architecture,
data model, CLI spec and milestones.

## Install (development)

```bash
python -m venv .venv && . .venv/bin/activate
pip install -e ".[dev]"
make check
```

## Engines

`vsearch` and `qiime2`/DADA2 are external tools detected at runtime; `cutadapt`
is available as an extra (`pip install -e ".[cutadapt]"`).
