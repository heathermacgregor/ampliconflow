# Provenance

A release claims its numbers came from somewhere. Without a record, a reader has to trust
the release. ampliconflow writes that record twice: as a `processing` block in the
manifest, which describes the pipeline as a whole, and as `provenance.jsonl`, which records
each step separately.

## What a step records

One JSON object per line, appended by the stage that did the work:

| Field | Meaning |
| --- | --- |
| `stage` | the step name, e.g. `platform_inference` |
| `tool` | the tool and how it works, e.g. `ampliconflow.qc.platform (rule-based, no trained model)` |
| `tool_version` | the tool's version, or `null` when it could not be named |
| `params` | every parameter that changed the result |
| `inputs` | path, size and sha256 for each input |
| `outputs` | path, size and sha256 for each product |
| `command` | the command line that ran |
| `started_at`, `finished_at` | UTC timestamps, seconds resolution |
| `host`, `user`, `system` | where it ran |
| `note` | optional, for a caveat the reader must know |

Appending rather than rewriting means a run killed half way still shows what did run.

## Hash method

A whole-file sha256 of a 20 GB read file takes longer than the step it documents. Inputs
above 8 MiB are hashed over the first and last megabyte plus the file size, and the entry
records `"method": "sha256-head-tail-plus-size"` so nobody mistakes it for a whole-file
checksum. Small files use `"method": "sha256"`.

## In the release

`ampflow publish` copies `provenance.jsonl` into the release, hashes it, lists it in the
release file table with the other files, and adds:

```json
"provenance": {"path": "provenance.jsonl", "sha256": "...", "steps": 1}
```

to `manifest.json`. A consumer can therefore verify the record like any other file.

## What is not yet recorded per step

The `processing` block already names the engine, engine version, filters, reference and
pipeline version. Per-step entries exist for platform inference. Denoise, chimera removal,
taxonomy and tree still describe themselves only through `processing`; wiring each into
`provenance.jsonl` is the remaining work, and until it is done the record is partial and
says so by having fewer steps than stages.
