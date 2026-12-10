# Provenance

A release states that its numbers came from somewhere. Without a record, the reader must trust the release.

ampliconflow writes the record in two places:

- a `processing` block in the manifest, which describes the pipeline as a whole;
- `provenance.jsonl`, which records each step.

## What a step records

The stage writes one JSON object for each line.

| Field | Meaning |
| --- | --- |
| `stage` | the name of the step, for example `platform_inference` |
| `tool` | the tool and how it works, for example `ampliconflow.qc.platform (rule-based, no trained model)` |
| `tool_version` | the version of the tool, or `null` when the name is not available |
| `params` | each parameter that changed the result |
| `inputs` | the path, the size and the sha256 for each input |
| `outputs` | the path, the size and the sha256 for each product |
| `command` | the command line that ran |
| `started_at`, `finished_at` | the UTC timestamps, in seconds |
| `host`, `user`, `system` | the machine that ran the step |
| `note` | optional. A caveat that the reader must know. |

The record is appended, not rewritten. A run that stopped half way still shows the steps that did run.

## The hash method

A whole-file sha256 of a 20 GB read file takes longer than the step it documents.

For inputs above 8 MiB, the hash covers the first megabyte, the last megabyte and the file size. The entry records `"method": "sha256-head-tail-plus-size"`. No reader can mistake this value for a whole-file checksum.

For small files, the method is `"method": "sha256"`.

## In the release

`ampflow publish` copies `provenance.jsonl` into the release. It hashes the file and lists it with the other release files. It adds this block to `manifest.json`:

```json
"provenance": {"path": "provenance.jsonl", "sha256": "...", "steps": 1}
```

A consumer can verify the record like any other file.

## What the record does not cover yet

The `processing` block names the engine, the engine version, the filters, the reference and the pipeline version.

Per-step entries exist for platform inference. Denoise, chimera removal, taxonomy and tree describe themselves only in `processing`.

The remaining work is to connect each of these stages to `provenance.jsonl`. Until then, the record is partial. It has fewer steps than stages, and that difference shows the gap.

```{dropdown} Design decision: why provenance is a separate file
#### Decision

Each stage appends one JSON object to `provenance.jsonl` in the run directory.

Publishing copies the file into the release, hashes it and names it in `manifest.json`.

#### Alternatives considered

**All records in `manifest.json`.** This is simple. The publisher rewrites the manifest. A step that ran before the publish must then be described again by code that did not run it. A killed run leaves no manifest at all, so the record of the attempt is lost.

**A database.** A database is correct for a service and wrong for an artefact. A release must be readable by a person who has the directory only. The record must travel with the data.

**Text logs only.** Text logs are easy to read and useless for verification. They have no hashes, no parameters in a fixed shape and no way to compare two runs.

#### Why the file is append-only

A step writes its own line when the step finishes.

The next step does not parse or rewrite the earlier lines. A run that stops midway still shows the steps that completed. The publisher does not sort or reorder the lines. It copies them.

#### Why the record gives the hash method

A whole-file sha256 of a 20 GB read file costs more than most steps that it documents.

Large inputs are hashed over the head, the tail and the size. The entry says `sha256-head-tail-plus-size`.

A verifier then knows what the value can show. It shows truncation and replacement. It does not show one changed base in the middle.

#### What would make this decision wrong

If a release had to match a remote store byte for byte, sampled hashes would not be sufficient. Every input would then need a full digest.

That requirement has not appeared. If it appears, the fix is a flag, not a new format.
```
