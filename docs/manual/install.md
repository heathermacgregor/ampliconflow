# Install

ampliconflow needs Python 3.11 or a later version.

Some stages use external tools. If a tool is missing, the pipeline skips that stage and records the skip. The pipeline does not fail the whole study.

## Install from the repository

```bash
git clone git@github.com:heathermacgregor/ampliconflow.git
cd ampliconflow
python -m venv .venv
. .venv/bin/activate
pip install -e .
```

## External tools

| Stage | Tool | When it is needed |
| --- | --- | --- |
| Trim and merge | built into Python | never an external tool |
| Feature table, vsearch engine | `vsearch` | only with `--engine vsearch` |
| Feature table, DADA2 engine | `Rscript` and the `dada2` package | only with `--engine dada2` |
| Alignment | `mafft` | trees only |
| Tree | `FastTree` | trees only |

If `mafft` or `FastTree` is missing, `ampflow tree` reports the missing tool. The run keeps its table. A tree is an annex. A missing aligner is not a reason to lose a study.

## Check the installation

```bash
ampflow config suggest      # what this machine can do
ampflow config show         # the settings in use, and where each value came from
```

## Reference data

The pipeline stores the taxonomy and identity references under the state root. It does not store them in the working directory.

```bash
ampflow refs taxonomy list
ampflow refs taxonomy fetch
ampflow refs update
```
