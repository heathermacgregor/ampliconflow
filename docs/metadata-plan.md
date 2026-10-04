# Metadata plan (workstream)

Records the requirements Rue set on 2026-09-09 and 2026-09-10, so the metadata layer is
built once, correctly.

## Implemented (2026-09-10, first increment)

`src/ampliconflow/metadata.py` builds the field-with-provenance model:

- `Provenance` (source, retrieved_at, payload_hash), `Field` (value, provenance and any
  conflicting `alternates`), `RunMetadata` (`add`, `columns`, `conflicts`, `to_json`);
- the documented source order (`FIELD_SOURCES`, earlier source wins) and the rule that a
  conflict is kept and flagged, never silently resolved;
- the drop list (`should_drop`: submission bookkeeping, free text, internal ids);
- `from_payload`, which reads the QC payload (identity, verdict, instrument, fingerprint,
  reads, files) for the `detected_from_reads` fields and layers archive fields on top.
  Archive fields may be raw source names (ENA, BioSample): `COLUMN_MAP` plus
  `map_archive_fields` rename them to our columns (units in the name, for example
  `depth` -> `depth_m`) and drop the bookkeeping fields.

The pipeline writes a `metadata` section in every run report and puts the resolved
`platform` on the run verdict, so `qc/cohorts.py` now groups by target gene, subfragment,
anchored primers and platform.

The publication path is built (`enrich/publications.py`, `enrich/protocols.py`): a study's
paper is found by accession then title (Europe PMC, PubMed fallback), kept raw and cached,
and the text's protocol fields and coordinates are extracted with provenance. `write_release`
uses them only to fill gaps, and records `geo_source: publication`. The text read is the methods section of the open-access full text (falling back to
the abstract), because that is where a kit or a primer is named. Primer names are matched
against the packaged snapshot, normalising the two conventions its names use (direction
first, and the universality marker dropped: `U515F` is printed `515F`). A name the snapshot
carries in neither form is not matched.

Built: the rows are captured (`likely_sample_table`) and joined to samples
(`enrich/linking.py`: accession, then normalised label, then coordinates; unmatched reported).
Still to read: PDF-only supplements (no text extractor here; the archive is kept, so adding one
is a re-read, not a re-download), and carrying the linked values into the release's sample
table (`geo_source: publication` per sample, depth and collection date when the paper has
them).

Built since: the sample XML path (custom `SAMPLE_ATTRIBUTE` tags are the submitted
columns the portal catalog drops); the ENA adapter and the raw payload store (`sources/ena.py`,
`sources/raw.py`; raw-first, hashed per record, at every level). Not yet built: the
BioSample adapter; the ENVO and ISO 3166 controlled vocabularies; the study-level
records index; the unified `unknown` versus `not applicable` encoding.

## Requirements

- **Provenance for every field.** Date fetched, source URL, and the raw payload kept
  before any parsing, so the original is recoverable after our transformation.
- **Fetch every level before parsing** (Rue, 2026-09-10). Pull the raw records for study,
  project (BioProject), sample (BioSample), experiment, run and submission first, keep each
  one (accession, URL, date, hash), and parse only afterwards. The raw submission, sample
  and experiment fields (aliases, sample names, titles, descriptions) are usually the key
  that maps a run to the paper's sample table, and a parse-first design discards them.
- **One consistent column naming schema** across sources: ENA, BioSample, ENVO,
  publications, and anything added later.
- **Drop useless information** from the final product rather than carrying it along.
- **Library preparation recorded as data**: strategy, source, layout, selection, adapters,
  primers, indexes or barcodes. It is a property of the material, not a container
  (DESIGN section 3).
- **Method is per run, never a study-level assumption** (see below).

## Mixed-method studies

A study is a container of runs, and its runs may not share a method. Some runs may be
V3-V4 with one primer pair and others V4 with another; a project may mix 16S and 18S, or
mix platforms and library preparations.

Policy:

- Method is a **per-run property**. Nothing downstream may assume uniformity.
- Runs are grouped into **cohorts** by method signature. `qc/cohorts.py` implements the
  part we can detect today: target gene, subfragment, and the primers that were actually
  anchored. Platform, instrument chemistry and library prep join the key once this layer
  carries them per run.
- **Comparisons default to within-cohort.** Aggregating across cohorts is a decision, not
  a default.
- **Filters match runs, not studies.** A study where only part of the runs match is
  reported with its split, for example "34 of 44 runs are V4, 10 are V3-V4", rather than
  a study-level yes.
- Runs in cohorts below the comparability share (10% by default) are **named, not silently
  dropped**, so a downstream comparison cannot quietly distort results.
- For a mixed study the options are: analyse per cohort; restrict to the dominant cohort;
  restrict to the region shared by all cohorts; or exclude the study. Whichever is chosen
  is recorded in the run manifest.
- **Default for a mixed study: analyse per cohort.** Nothing else happens unless the user
  asks, so this needs no answer in advance. The choice only becomes a real question when a
  study-level comparison is requested across cohorts, and that prompt belongs at that
  point, with the actual split in hand rather than now.
- One parameter inside this policy is a judgement call and can be revisited with data:
  the comparability share (10% of runs by default) that decides which small cohorts are
  flagged. It is overridable, and the flag is a warning rather than a failure.

## Method signature fields (planned)

Per run, each field carries **value, source, retrieved_at and payload hash**:

| field | sources, in order of preference |
|---|---|
| target gene, V-region, primer names and sequences | detected from reads, then publication, then archive metadata |
| instrument platform and model | archive metadata, cross-checked against header inference (local files only) and chemistry fingerprint |
| library strategy, layout, source, selection | archive metadata |
| extraction kit, PCR conditions | publication text (protocol extractor), then metadata |
| read length, layout | detected from reads, then metadata |

Conflict policy: **keep every value, resolve with the documented order above, and flag the
conflict** in the report rather than silently choosing. The mock control is the worked
example: archive metadata says MiSeq while the chemistry fingerprint reads two-channel
SBS, so the disagreement is surfaced instead of hidden behind one value.

## Column naming schema (draft)

- `snake_case`, no source-specific prefixes, units in the name where a unit applies
  (`depth_cm`, `temperature_c`).
- Controlled vocabularies where they exist: ENVO for environment, ISO 3166 for country.
- One column per concept across sources, with the source recorded per field rather than
  per column.
- **Drop list:** free-text remarks, contributor and submission bookkeeping, internal
  laboratory identifiers, empty or always-null columns, and duplicated aliases.
- **Retained after parsing:** the raw payload (per study, hashed) and the mapping from
  source field to our column, so any later question can be traced back.

## Open questions

- Raw payload per run or per study, or per level? Rue's call (2026-09-10): fetch all
  levels raw first (study, project, sample, experiment, run, submission) and keep every
  record keyed by accession with its own hash and URL; the parsed columns come after. A
  study-level index points at its records.
- How to encode "unknown" versus "not applicable" without turning both into null.
- Whether the comparability share should be 10% or a fixed minimum run count.
- Whether a `Library` entity is ever needed, or library prep stays as run attributes
  (current choice: attributes).

## Publication and supplement sample-metadata extraction (scope set 2026-10-04)

Rue's directive (2026-10-04): the publication and supplement extractor must pull **all per-sample
metadata**, not metals alone. Metals are one column group among many; the goal is a complete,
provenance-tracked sample table, so a release does not depend on what the archives happened to
record.

Scope change against the earlier "Implemented" note, which used publication fields only to fill
gaps: publication and supplement values become **a primary source for every field in the unified
schema**, not a gap-filler for a few.

### Field groups (draft target list)

Per sample, extract what the paper reports, for each group; absent is absent, never inferred.

- **Geography and space:** country and region (`geo_loc_name`), latitude, longitude, elevation,
  depth and its reference (surface or sub-surface, horizon), distance-to-source where stated.
- **Environment:** `env_broad_scale`, `env_local_scale`, `env_medium`, ENVO habitat and biome terms,
  land use, vegetation.
- **Time:** `collection_date` (and ranges), season, sampling time, time point or days since
  treatment.
- **Material:** `isolation_source`, sample type or matrix, soil classification, parent material.
- **Physical and chemical:** pH, temperature, moisture or water content, organic matter or TOC,
  salinity, texture or granulometry, CEC; and the metals and metalloids (for example Cd, Pb, Zn, Cu,
  Ni, Co, Cr, As, Hg, Fe, Mn) with their **unit and their extraction method** (total, DTPA, or BCR
  fraction), because the fraction is part of the value.
- **Design and experiment:** treatment, amendment and dose, plant species, replicate, plot or pot
  id, gradient level or risk index.
- **Host and biology:** host species, tissue or plant part, disease or stress state.

Field names follow the existing naming schema (snake_case, units in the name, controlled
vocabularies where they exist). Metals sit inside "Physical and chemical"; they are not a separate
pathway.

### Provenance for every field

Each extracted value carries: the value as written; the normalised value where a unit or vocabulary
applies; the source locator (full-text section, table or figure number, or supplement file and
cell/sheet); a verbatim quote; the fetched date; and the payload hash. Conflicts between the paper
and the archive are kept and flagged through the existing `Field`/`alternates` model, never silently
resolved. Precedence stays as `FIELD_SOURCES`, with the paper entering as a named source rather than
overwriting the archive.

### Where it lands

Per-sample values merge into `samples.parquet` as `paper_*` columns (the existing pattern), keyed by
the paper's own sample label and linked through `enrich/linking.py` (accession, then normalised
label, then coordinates; unmatched reported). The values are exposed through the corpus query layer,
so a cohort can be selected on any extracted field.

### Blockers before this is analysis-grade

1. **Wrong-fulltext guard.** The fetch can attach an unrelated full text (PRJNA1065638 carried two).
   With all fields extracted, a wrong paper poisons every column. Confirm the full text belongs to
   the accession before extracting any value.
2. **Run-to-sample mapping first.** Papers key tables to runs or to their own labels; map runs to
   samples before joining (PRJNA1237874 is 25 runs over 17 samples).
3. **Unit and vocabulary normalisation** kept alongside the raw value, so a paper pH and a paper
   temperature sit next to the archive columns without a unit guess.
4. **PDF-only supplements are still unread** (no PDF text extractor). The archive is kept, so adding
   one is a re-read, not a re-download.

The drop list still applies: free text, submission bookkeeping and internal ids are not metadata.
