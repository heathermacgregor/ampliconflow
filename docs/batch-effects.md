# Batch effects

**Primer bias is real, and it is the first one.** A primer pair does not amplify all taxa
with equal efficiency, so two runs that used different primers differ for a technical reason
before any biology is considered. The same is true of the whole processing chain: the region,
the platform, the engine and its version, the reference and its build, the identity and
minimum feature size, whether the table was built from trimmed or merged reads, and the QC
thresholds. Every one of them is a **batch effect**.

So the rule is: **a difference between two runs is not a difference until the processing is
the same.** A meta-analysis that ignores this measures the pipeline, not the ecology.

## What a release must attribute

| Variable | Where it is recorded |
|---|---|
| Primer set, region, platform | `runs.parquet.method_group`, `runs.parquet.primers`, `runs.parquet.region`, `summary.cohorts` |
| Per-feature group | `features.parquet.method_group` |
| Engine, mode, identity, minimum feature size | `manifest.json.processing` |
| Reference and its build | `manifest.json.processing.reference`, `processing.reference_sha256` |
| Read source (trimmed or merged) | `manifest.json.processing.read_source` |
| QC thresholds and the 16S rate | `manifest.json.processing.thresholds` |
| Pipeline and tool versions | `manifest.json.processing.tool_versions`, `pipeline_version` |
| Per-run QC (identity, primers, gate) | `runs.parquet.identity`, `identity_method`, `primer_state`, `qc_passed`; `qc/<run>.json` |
| Source archive | `runs.parquet.source`, `samples.parquet.source` |

## The rules that follow

1. **Compare within a method group.** `method_group` is the join key; a cross-group average
   is invalid. This is why a mixed study is processed per group and shipped as one table per
   group (`tables/<study>.<group>.parquet`), not one merged table.
2. **Carry the processing block** with any analysis, so a reader can see the reference build
   and the engine version that produced the numbers.
3. **Never re-label silently.** A reference or engine change makes a new release, not an edit
   of an old one.
4. **A feature is only comparable to another feature from the same method group**, even if
   the sequence hash matches: the primers determine which taxa were observable at all.

## Still to do

- Record the taxonomy reference's **content hash** in the per-feature view, not only in the
  processing block, so a single feature row is self-describing.
- A per-sample batch-effect join table (study, run, method group, processing version) so a
  meta-analysis can merge releases and then control for the batch in one step.
- Prefer a **common reference** across releases (one SILVA/GTDB build), and record the build
  when a release departs from it.
