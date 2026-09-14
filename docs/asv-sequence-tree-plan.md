# Plan: taxa -> ASV sequences, and ASVs -> a tree

Status: draft, 2026-09-14. Author: Clade.
Scope: `ampliconflow` (contract + pipeline) and `ampliconflow-web` (site).
Order: **contract first**, because the site can only consume fields that exist.

## Goal

From a taxon on the site, reach its representative ASV sequence; from an ASV,
reach its position in a phylogenetic tree. Everything scoped to the method
group, because features in different groups are not comparable.

## Today (verified 2026-09-14)

- `features.parquet`: `feature_id`, `sequence_hash`, ranked `taxonomy`,
  `target_gene`, `region`, `method_group`. It holds the sequence **hash**, not
  the sequence.
- `sequences/<study>.<group>.fasta.gz`: the representative ASVs, one record per
  feature, keyed by feature id. So taxa -> ASV is joinable today, but only by a
  manual `feature_id` join across two files.
- No tree anywhere: `publish/` and `models.py` have no `.nwk`, newick or tree
  field, and the contract has no tree slot.
- Site has two page types only, the landing page and `studies/<dir>`. No feature
  page, no sequence view, no tree view.

## Contract change (v0.2 proposal)

1. **`features.parquet` gains `sequence`** (the representative ASV, a plain
   string). Keep `sequence_hash` as the stable checksum and join key. Rationale:
   a feature row should be self-describing; a consumer should not need the fasta
   to show a taxon. Cost: the row grows by ~300 bp per feature (pilot: 2,869
   features, ~0.9 MB uncompressed, compresses well with parquet+zstd).
2. **Trees:** `trees/<study>.<group>.nwk` (Newick), one per method group, plus a
   `files` entry and a `trees` array in the manifest:
   `{path, group, leaves, bytes, sha256}`. **Leaf labels are `feature_id`**, exact,
   so the leaf-to-feature join is trivial.
3. **Per-feature tree reference:** a feature belongs to exactly one group, and a
   group has at most one tree, so `method_group` is enough to resolve the tree.
   No extra column unless a group can carry several trees (open question 4).
4. `schema_version` -> `0.2`. All new fields are optional; a v0.1 consumer must
   tolerate their absence. No renames.

## Pipeline (`publish`)

1. Write the `sequence` column into `features.parquet` (the data is already on the
   feature table).
2. Copy the tree that `build-table --phylogeny <nwk>` already produces into
   `trees/<study>.<group>.nwk`, per group; add the manifest `trees` array; cover
   it with checksums.
3. `validate-release`: accept trees; verify every leaf label is a `feature_id` of
   that group; verify hashes and sizes.
4. When no tree was built, publish is unchanged (fields absent) and must not
   error. Legacy releases are not retrofitted.
5. One `PROVENANCE.md` row per changed module (contract rule).

## Site (`ampliconflow-web`)

1. **Feature route** `studies/<dir>/features/<feature_id>`: ranked taxonomy, the
   ASV sequence, `sequence_hash`, method group, abundance across the samples in
   that group, and a download of just that feature's fasta record.
2. **Study page**: a feature list per group with a search/filter, linking to the
   feature route.
3. **Tree view**, per group: render the Newick client-side (small library),
   leaves labelled with taxonomy and linking to the feature route. Group-scoped;
   never merge groups in one tree.
4. **Downloads**: the per-group fasta is already listed; add the tree file.

## Acceptance

- Pilot release (PRJEB69514, 2 groups): every feature resolves to a sequence, and
  to a tree leaf where a tree exists.
- A feature page renders for a known feature id and the sequence matches the
  fasta record byte for byte.
- `validate-release` fails if a tree leaf is not a `feature_id` of its group, and
  fails if a leaf appears in two groups' trees.

## Open questions

1. Tree builder: confirm `build-table --phylogeny` is the intended source, and
   confirm its leaf-label format is `feature_id` (the plan depends on it).
2. Inline `sequence` on the feature row vs documenting the fasta join. The plan
   recommends inline; confirm the size is acceptable for the largest study.
3. Legacy releases ship no tree; confirm the site hides the tree view for them
   rather than showing an empty one.
4. Client limits: leaf count and tree size for browser rendering on a large
   study. Decide a threshold above which the site offers the file only.
