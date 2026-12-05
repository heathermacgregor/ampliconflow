# API and CLI

## CLI

```bash
ampflow --help
```

| Command | Purpose |
| --- | --- |
| `ampflow find` | Search ENA for studies matching a filter |
| `ampflow download` | Fetch a study's reads, md5 checked |
| `ampflow qc` | QC report per file: primers, identity, reads, gate |
| `ampflow trim` | Trim primers, adapters and barcode leaders |
| `ampflow run` | End to end: discover, QC, trim, merge, denoise, taxonomy |
| `ampflow status` | What a run directory contains |
| `ampflow publish` | Convert a run into the release layout |
| `ampflow analyze` | Optional downstream diversity and ordination |
| `ampflow batch` | One Slurm array task per study |
| `ampflow config` | Show resolved settings and presets |
| `ampflow refs` | Primer and taxonomy references |

Every command accepts `--json` for machine-readable output and `-v` for more detail.

## Python

```python
from ampliconflow.sources.ena import ENASource
from ampliconflow.ingest import ingest_study

source = ENASource()
summary = ingest_study(source, "PRJNA1297592", "out/")
print(summary["runs"], summary["samples"], summary["experiments"])
```

## Site bundle

The portal reads `bundle.json` per study. Its schema is described in [Release contract](release-contract.md); the bundle adds the page-level fields (ordinations, tests, composition, publications, downloads) computed from the release.
