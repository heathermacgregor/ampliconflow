# ampliconflow documentation

ampliconflow is an amplicon pipeline with a discovery layer. It does these steps:

1. It searches ENA and SRA for studies.
2. It checks that the reads are what the archive says they are.
3. It trims and merges the reads.
4. It builds a feature table and assigns a taxonomy.
5. It builds a tree.
6. It publishes a release that the web site can read.

Each step records what it did.

```{toctree}
:maxdepth: 2
:caption: Install

install
```

```{toctree}
:maxdepth: 2
:caption: User Guide

quickstart
pipeline
configuration
cli
provenance
analysis
```

```{toctree}
:maxdepth: 2
:caption: API

api
```

```{toctree}
:maxdepth: 2
:caption: Examples

examples
```

```{toctree}
:maxdepth: 2
:caption: More

getting-started
glossary
faq
about
changes
```
