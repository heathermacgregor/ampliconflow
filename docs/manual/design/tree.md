# Trees

A tree is an annex to a run, not a precondition. The table and the counts stand without
one, which is why a missing aligner or a failed tree does not fail a study.

## Method

`mafft --auto` aligns the feature FASTA, then `FastTree -nt -quiet` builds a nucleotide
tree. The run records the method string, the alignment path and the tree path in its
manifest under `processing.tree`, together with the tool versions read from the tools
themselves.

## Why these tools

- `mafft --auto` picks an alignment strategy from the input size, so one command serves a
  30-feature study and a 5,000-feature study without a hand-tuned flag per study.
- `FastTree` is fast enough to build per study on a shared cluster, which is the unit that
  matters here: one tree per study, hundreds of studies, not one tree per dataset.

The trade is accuracy against time. A maximum-likelihood tree from a slower program would
be better supported, and the method string is recorded so a reader can see what was used
rather than assuming the strongest method.

## Why the product is checked, not just the exit code

MAFFT can exit zero and write nothing, and a killed task can leave a zero-byte file behind.
The stage therefore requires a non-empty product before it reports success, and accepts a
compressed product if the writer compressed by suffix. Without that check an empty
alignment was passed to FastTree and the resulting error blamed FastTree for a problem
created upstream.

## Trees after the fact

```bash
ampflow tree /path/to/runs/STUDY
ampflow publish /path/to/runs/STUDY --out /path/to/releases/STUDY-YYYYMMDD
```

`tree` rebuilds an alignment and tree from the run's `cluster/features.fa` without repeating
the denoise and the taxonomy, then re-publishing carries the tree into the release.
