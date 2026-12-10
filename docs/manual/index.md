# ampliconflow documentation

ampliconflow takes amplicon reads to a release that describes itself: the tables, the sequences, the taxonomy, the metadata, the figures and the provenance. A reader who has only the release directory can see what ran and how.

These are the questions that bring most readers here.

## I am new to amplicon analysis. Where do I start?

Read [Getting Started](getting-started.md). It explains what the pipeline does, the path from reads to a release, and the three facts that prevent most mistakes.

Then work through [Quickstart](quickstart.md) with a small study.

## I have reads and need a feature table

Read [The pipeline](pipeline.md) for the stages, then [Configuration](configuration.md) for the settings that change a result.

```bash
ampflow run /path/to/reads --out runs/STUDY --engine dada2
ampflow publish runs/STUDY --out releases/STUDY-20261209
```

[Examples](examples.md) gives complete sequences for a study from ENA, local reads and a batch on Slurm.

## I have a release and need the statistics

Read [Analysis](analysis.md). The command reads the release, not the run directory.

```bash
ampflow analyse releases/STUDY-20261209 --all
```

The report gives each statistic with the condition that limits it. If a factor explains little, the R² says so. If the groups differ in spread, PERMDISP says so.

## Navigating this documentation

The documentation follows the Diátaxis framework. Each part serves a different purpose.

| Part | Purpose |
| --- | --- |
| Tutorials | A guided first pass for learning. Start with [Quickstart](quickstart.md). |
| How-to guides | Steps for one goal: process a study, set a value, analyse a release, verify a release. |
| Explanation | The reason for a design decision. The [User Guide](user_guide.md) carries these notes in expandable blocks beside the stage that they affect. |
| Reference | The [command line](cli.md), the [API](api.rst) and the [glossary](glossary.md). |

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

## Citing and licence

Cite the software version and the archived data release that you used. `CITATION.cff` at the repository root gives the software record.

The licence is MIT. [About](about.md) gives the details.
