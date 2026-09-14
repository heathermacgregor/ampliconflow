# Plan: make ampliconflow (and its portal) appealing to agents

Status: draft, 2026-09-14. Author: Clade.
Scope: the `ampliconflow` package (primary) and the `ampliconflow-web` portal.
Companion to `docs/webapp-plan.md` (human-facing portal) and the memory note of 2026-09-13.

## Premise

An agent adopts a tool when it can (1) call it without a human in the loop, (2) read
the result without guessing, and (3) trust it. Feature count is not the driver.
Every item below is scored against those three tests.

## Verified current state (inspected 2026-09-14, repo at `761fe33`)

Good bones already present:
- One entry point: `ampflow` (`src/ampliconflow/cli.py`, 1826 lines).
- Per-run manifest with a `processing` block: engine+version, mode, identity, min
  feature size, reference+hash, read source, QC thresholds, method groups. This is
  strong provenance and a real differentiator.
- `publish/validate.py` + `ampflow validate-release <dir>`: hashes, sizes, checksums,
  columns, counts. `write_release` runs it before returning.
- `storage.formats.sha256_file`: one hash implementation, used by publisher and
  validator.
- `batch.py`: skip-if-published rule and a job-owner lock (stale lock takeover).
  Re-run safety exists at the batch level.

Gaps an agent hits today:
- `--json` exists on the root group (`cli.py:57`) and on `qc` (`cli.py:793`). It is
  not documented as one envelope and is absent from `find`, `run`, `status`,
  `download`, `refs`, `config`, `enrich`.
- Exit codes: bare `SystemExit(1)` at `cli.py:596,634,900,968,1006,1715`. One generic
  failure code; no per-class codes.
- No `capabilities`/`schema` command; no `mcp` command or skill wrapper.
- No `--plan` dry-run.
- Website `dataBaseUrl` is still `https://example.org/data/` (placeholder);
  `src/config.ts`. Docs are linked as raw `.md`, not a machine index.

## Workstream A - Callability

A1. One versioned JSON envelope for every command.
    Shape: `{ "schema": "ampflow/1", "ok": bool, "command": str, "version": str,
    "data": {...}, "warnings": [...], "errors": [{"code","message","fix"}],
    "exit_code": int }`. Add `--json` to every command; the root flag propagates.
    Emit only this shape when `--json` is set; keep human text as the non-JSON path.

A2. `ampflow capabilities --json`.
    Commands, subcommands, flags, output-field names, exit codes, and which extras
    and external engines are present on this machine. Generate by walking the click
    tree (click introspection) so it cannot drift from the CLI. This is the
    self-describing surface agents prefer over prose docs.

A3. `ampflow mcp` - an MCP server. The single biggest lever.
    Expose `find`, `run`, `status`, `qc`, `trim`, `merge`, `publish`, `download`,
    `validate-release`, `capabilities` as typed tools over stdio. Implement under
    `src/ampliconflow/mcp/` (optional extra `[mcp]`). Ship an OpenClaw skill
    (`SKILL.md`) wrapper that shells to `ampflow ... --json` so it works without the
    server too. Batch external calls; respect rate limits.

A4. `--plan --json` dry-run on `run`, `find`, `download`.
    Report stages, threads, estimated disk, network targets, and a time estimate
    before any compute. Reuses the batch emitter's knowledge. Lets an agent show the
    cost first.

## Workstream B - Re-runnability

B1. Stable exit codes per failure class, documented in `capabilities`:
    2 usage, 3 input missing, 4 external tool absent (vsearch/qiime2), 5 network,
    6 QC gate failure, 7 output dependency missing (parquet needs pyarrow), 8 release
    validation failure. Replace the bare `SystemExit(1)` sites.

B2. Errors that name the fix. Extend `errors.py` into a small taxonomy that carries
    `{code, message, fix}`; the JSON envelope reports it. Example:
    `{"code":"E_DEP_MISSING","message":"...","fix":"pip install 'ampliconflow[publish]'"}`.

B3. Formalize the status contract. Document `status --json` fields (manifest, DONE
    markers, per-stage state) so an agent can poll a run. The batch skip rule already
    relies on it; make it a named, versioned contract.

## Workstream C - Trust

C1. `ampflow verify <release>`: recompute hashes against the manifest and report
    pass/fail as JSON. `validate-release` already does the work; expose it as an
    agent-facing verb with a stable name.

C2. `ampflow provenance <release> --json`: echo the processing block, per-feature
    attribution, and reference hashes. The data exists; this exposes it readably.

C3. Honest limits encoded. `capabilities` reports missing extras/engines and
    unimplemented verbs (`analyze`, non-publication `enrich`) as data, not silence.

## Workstream D - Discoverability

D1. PyPI publish + `pipx run ampliconflow`. Without this, an agent cannot install it.
D2. Pinned container image for the DADA2/qiime2 path (engine reproducibility).
D3. clawhub / MCP registry listing.
D4. `examples/` with fixtures and expected outputs an agent can self-test against;
    add `ampflow self-test --json`.

## Workstream E - Portal (`ampliconflow-web`), agent-facing

E1. Replace the `dataBaseUrl` placeholder with the real host. Blocker: hosting is
    undecided (see `docs/HOSTING.md`); recommended stack is Cloudflare Pages + HF
    Datasets. Nothing agent-facing on the site is real until this lands.

E2. Machine-readable index of the site: a static `/index.json` (or
    `/releases.json`) listing releases, the data-contract version, and per-release
    manifest URLs. The releases already emit `summary.json`; add a top-level rollup.

E3. `llms.txt` and an `agents.json` describing how to fetch data (parquet over HTTP
    range, DuckDB dialect, stable per-release URLs). Cheap, high leverage for agent
    discovery.

E4. Serve docs as HTML, not raw `.md` links (`src/pages/index.astro` currently links
    `/docs/DATA-CONTRACT.md`). Agents parse HTML fine; humans parse it better.

E5. Carry the contract version in every manifest so a consumer can pin.

## Phasing

- Phase 0 (foundation, do first): A1 JSON envelope + A2 capabilities + B1 exit codes
  + B2 error taxonomy. Everything else depends on a stable I/O shape.
- Phase 1: A4 `--plan` dry-run + B3 status contract.
- Phase 2: A3 MCP server + OpenClaw skill.
- Phase 3: C1 `verify` + C2 `provenance` + C3 limits.
- Phase 4: D1 PyPI + D2 container + D3 registry + D4 examples/self-test.
- Phase 5: Portal agent surface (E1 real host, E2 index, E3 llms.txt/agents.json,
  E4 HTML docs, E5 contract version).

## Honest blockers

- Hosting / `dataBaseUrl` is a placeholder; the portal's agent surface (E) is blocked
  on it.
- `analyze` and non-publication `enrich` are stubs; `refs` is partial.
- No stable 1.0 contract yet. Agents adopt tools whose shape stops changing, so
  Phase 0 is also the 1.0 freeze point.

## What an agent gets (the pitch)

One command produces a ready-to-analyze, provenance-carrying dataset with batch
effects attributed, and a versioned release an agent can verify and cite. An agent
doing meta-analysis cannot assemble that itself; it can call it and trust the hashes.
