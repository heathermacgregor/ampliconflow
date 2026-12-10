# About

## What the project is

ampliconflow is an amplicon pipeline with a discovery layer.

The design has one rule that shapes everything else. A release must describe itself. A reader who has only the release directory must be able to see what ran, which version ran it, and which parameters produced each number. A number without that record is a claim, not a result.

The pipeline covers these steps:

- discovery over ENA and SRA;
- QC and a gate on the read metadata;
- trimming and merging;
- a feature table, from vsearch or DADA2;
- taxonomy assignment;
- a tree;
- a release that a static site can read.

## Who maintains it

The repository is `https://github.com/heathermacgregor/ampliconflow`.

The licence is MIT. The copyright line is "ampliconflow contributors".

## How to cite

`CITATION.cff` at the repository root has the citation record. Cite the software version and the archived data release that you used together. The data release carries its own provenance, so the citation must name the release ID and not only the study accession.

## How to get help

Report a defect or a question at the issue tracker of the repository. Include these items:

- the release ID or the run directory name;
- the command that you ran;
- the version, from `ampflow --version`;
- the message and the step that produced it.

A release directory usually contains the answer already. `provenance.jsonl` in the release and `manifest.json` in the run directory record the tool, the version, the parameters and the time for each step.
