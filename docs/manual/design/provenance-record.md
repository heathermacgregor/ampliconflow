# Why provenance is a separate file

## Decision

Each stage appends one JSON object to `provenance.jsonl` in the run directory. Publishing
copies that file into the release, hashes it, and names it in `manifest.json`.

## Alternatives considered

**Everything inside `manifest.json`.** Simple, and the manifest is already rewritten by the
publisher, so a step that ran before publishing has to be re-described by code that did not
run it. A killed run leaves no manifest at all, so the record of what was attempted is lost.

**A database.** Correct for a service, wrong for an artefact. A release has to be readable
by someone who has the directory and nothing else, so the record travels with the data.

**Logged text only.** Human-readable and useless for verification: no hashes, no parameters
in a fixed shape, no way to diff two runs.

## Why append-only

A step writes its own line when it finishes. The next step does not need to parse and
rewrite the earlier ones, and a run interrupted midway still shows the steps that completed.
The publisher sorts nothing and re-orders nothing; it copies the lines.

## Why the hash method is recorded

A whole-file sha256 of a 20 GB read file costs more than most steps it documents. Large
inputs are hashed over head, tail and size, and the entry says
`sha256-head-tail-plus-size`. A verifier then knows what it can and cannot conclude: the
sample catches truncation and replacement, not a single flipped base in the middle.

## What would make this wrong

If releases needed to be compared byte for byte against a remote store, sampled hashes would
not be enough and every input would need a full digest. That requirement has not appeared;
if it does, the fix is a flag, not a new format.
