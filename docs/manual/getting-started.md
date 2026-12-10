# Getting Started

## The idea in one paragraph

ampliconflow takes amplicon reads to a release that describes itself. A release holds the tables, the sequences, the taxonomy, the metadata, the figures and the provenance. A reader who has only the release directory can see what ran and how. The pipeline also has a discovery layer, so you can start from an archive accession and not from a list of files.

## The path

1. [Install](install.md) the package and the external tools that your stages need.
2. [Find](cli.md) a study, or point the pipeline at reads that you already have.
3. [Run](pipeline.md) the pipeline. The gate decides which samples are fit to process.
4. [Publish](pipeline.md) the run as a release, then validate the release.
5. [Analyse](analysis.md) the release: statistics, report and figures.

[Quickstart](quickstart.md) gives the commands for this path in one page.

## What each stage gives you

| Stage | You get | You can stop here if |
| --- | --- | --- |
| `find` | a list of studies with sample counts | you only need candidate studies |
| `run` | a feature table and a taxonomy | you have your own analysis |
| `tree` | an alignment and a tree | you need phylogenetic metrics |
| `publish` | a release directory with provenance | you need to hand the data to someone |
| `analyse` | a report and SVG panels | you need the group tests |

## Three things to know before you start

**A release is the unit of work, not a run.** A run directory is the working area. A release is the record. Publish when the run is correct, and analyse the release and not the run.

**A missing tool is a skipped stage, not a failure.** The pipeline records the skip and keeps the products that it made. If `mafft` is absent, you lose the tree and keep the table.

**A number without its caveat is not a result.** Every statistic in the report travels with the condition that limits it. A PERMANOVA without PERMDISP, or a modularity below 0.3, is reported with the caveat in the same place as the number.

## Where to go next

- [Examples](examples.md) for complete command sequences.
- [Glossary](glossary.md) for the terms that this manual uses.
- [FAQ](faq.md) for the questions that come up first.
- [About](about.md) for the project, the licence and the citation.
