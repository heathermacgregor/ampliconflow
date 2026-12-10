# ampliconflow documentation

ampliconflow is an end-to-end amplicon pipeline with a discovery layer. It searches ENA and
SRA for studies, checks that the reads are what the archive claims, trims and merges them,
builds a feature table, assigns taxonomy, builds a tree, and publishes a release the web
site can consume. Every step records what it did.

```{toctree}
:maxdepth: 2
:caption: Using it

install
quickstart
pipeline
configuration
cli
provenance
```

```{toctree}
:maxdepth: 2
:caption: Design notes

design/index
design/defaults
design/engines
design/qc-gate
design/tree
design/platform
design/provenance-record
```

```{toctree}
:maxdepth: 2
:caption: Reference

api
```
