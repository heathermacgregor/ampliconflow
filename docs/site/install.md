# Install

Python 3.10 or newer. The package installs from source; it is not on PyPI yet.

```bash
git clone https://github.com/heathermacgregor/ampliconflow
cd ampliconflow
python -m pip install -e .
ampflow --help
```

Engines are separate:

- **DADA2**: install in an R environment, then pass `--engine dada2`.
- **vsearch / UNOISE3**: install `vsearch` on `PATH`; this is the default engine.

For trimming and primer detection, install the `cutadapt` extra:

```bash
python -m pip install -e ".[cutadapt]"
```

## Check the install

```bash
ampflow --version
ampflow config show
```

`config show` prints the resolved settings after the three layers (built-in defaults, preset, config file). `config suggest` explains the machine-aware preset that was chosen.
