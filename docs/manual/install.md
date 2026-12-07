# Install

ampliconflow needs Python 3.11 or newer. It calls external tools for some stages; a stage
whose tool is missing is skipped and the run records that it was skipped, rather than
failing the whole study.

## From the repository

```bash
git clone git@github.com:heathermacgregor/ampliconflow.git
cd ampliconflow
python -m venv .venv
. .venv/bin/activate
pip install -e .
```

## External tools

| Stage | Tool | Required |
| --- | --- | --- |
| Trim, merge | built-in Python implementation | no external tool |
| Feature table, vsearch engine | `vsearch` | only for `--engine vsearch` |
| Feature table, DADA2 engine | `Rscript` with the `dada2` package | only for `--engine dada2` |
| Alignment | `mafft` | trees only |
| Tree | `FastTree` | trees only |

If `mafft` or `FastTree` is absent, `ampflow tree` reports that the tools are missing and
the run keeps its table. That is deliberate: a tree is an annex, and a missing aligner is
not a reason to lose a study.

## Checking what is installed

```bash
ampflow config suggest      # what this machine can do
ampflow config show         # resolved settings and where each value came from
```

## Reference data

Taxonomy and identity references are cached under the state root, not in the working
directory.

```bash
ampflow refs taxonomy list
ampflow refs taxonomy fetch
ampflow refs update
```
