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
:hidden:

install
user_guide
api
examples
getting-started
changes
glossary
faq
about
```

## Start here

New to the pipeline? Read [Install](install.md), then [Quickstart](quickstart.md). The [User Guide](user_guide.md) gives the detail for each stage.

Looking for a command? See [Examples](examples.md) for complete sequences, and [Command line](cli.md) for the map of the commands.

Do you need a definition? The [Glossary](glossary.md) gives the terms, and the [FAQ](faq.md) answers the questions that come up first.
