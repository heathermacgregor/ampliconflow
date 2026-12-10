# Why the pipeline works this way

This page gives the ideas behind the pipeline. It does not give commands. The chapters in the [User Guide](user_guide.md) give the commands.

## The release is the unit of work

A run directory is a working area. A release is the record.

The pipeline can resume a run, skip a stage and rebuild a tree. None of that changes the rule: the thing that you publish, archive and cite is the release. The release carries its own manifest, its own checksums and its own provenance, so it does not depend on the machine that made it.

This is why `ampflow analyse` reads the release and not the run directory. An analysis that needed the run directory would tie every number to a working area that someone will delete.

## The gate judges the data, not the command

A study that fails the gate is excluded, and `ampflow run` still exits with success. This looks wrong until you separate two questions.

The first question is: did the command do its work? The second is: is the data fit for the analysis?

A study whose reads are not the marker that the archive claims is not a pipeline failure. It is a finding about the data, and the report states the rule that produced it. A pipeline that returns an error instead of a verdict pushes the reader to retry a command that worked.

The gate makes a judgement for each sample where the data allow it. One bad run does not remove a study of 300 samples.

## A missing tool skips a stage

No external tool is a condition for a release. If `mafft` is absent, the run keeps its table and loses its tree.

This is the same rule at a smaller scale. The pipeline reports what it could not do, and it keeps what it did. A release that was not built because one tool was absent is worse than a release with a stated gap.

## Every statistic travels with its caveat

A p-value without an effect size invites the reader to treat a small effect as a finding. A modularity value without a threshold invites the reader to see modules in noise. A map from kriging always looks plausible.

The pipeline reports the number and the condition in the same place. Permutation p-values never reach zero. PCoA reports its negative eigenvalues. A partition below Q = 0.3 is reported as not modular, and the figure prints the caveat.

None of this makes a result weaker. It makes the result readable.

## The methods that run here are the methods that can be checked

A statistical routine is not complete when it runs. It is complete when a case with a known answer gives that answer.

That rule decides what the package implements. Alpha diversity, PCoA, PERMANOVA and PERMDISP are short, exactly specifiable and testable by hand. NMDS, structural equation models and the curated differential abundance models are not, so they are called from R with their version recorded.

A hand-written NMDS gave stress values near 4e5 on data with two clear clusters. The package does not ship it.

## The record is the product

A number without its tool, version, parameters and inputs is a claim. The provenance record turns it into a result.

This is why the record is a separate file and not a field in a summary. It is appended, one line for each step, and it travels to the release with a hash of its own.

## Where to read more

- The QC gate: [The pipeline, stage 2](pipeline.md).
- The defaults and their values: [Configuration](configuration.md).
- The statistics and their limits: [Analysis](analysis.md).
- The record of a step: [Provenance](provenance.md).
