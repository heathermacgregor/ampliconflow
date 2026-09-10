"""Heuristic triage of workflow_16s modules into ampliconflow layers.

Read-only over the source tree; writes a draft triage table plus duplicate
groups. Deep reading follows only for candidate-adopt modules.
"""
import hashlib
import re
import sys
from collections import defaultdict
from pathlib import Path

src = Path(sys.argv[1])
out = Path(sys.argv[2])

# ordered (prefix, layer) rules - first match wins
RULES = [
    ("api/sequence/ena", "sources"),
    ("api/sequence/sra", "sources"),
    ("api/sequence/qiime", "engines"),
    ("api/sequence", "sources"),
    ("upstream/sequences", "qc"),
    ("upstream/metadata", "metadata"),
    ("upstream", "pipeline"),
    ("infer", "qc"),
    ("qc", "qc"),
    ("api/publication", "enrich"),
    ("utils/publication_fetcher", "enrich"),
    ("protocol_citation_db", "enrich"),
    ("protocol_extractor", "enrich"),
    ("pipeline_protocol_patch", "enrich"),
    ("api/environmental_data", "enrich"),
    ("api/gee", "enrich"),
    ("enrich", "enrich"),
    ("api/facility", "drop"),
    ("downstream", "downstream"),
    ("modules", "downstream"),
    ("visualization", "viz"),
    ("dashboard", "report"),
    ("report", "report"),
    ("cli", "cli"),
    ("config", "config"),
    ("core", "core"),
    ("metadata", "metadata"),
    ("utils", "utils"),
    ("early_testing", "drop"),
    ("data", "data"),
    ("tests", "tests"),
]

STATUS = {
    "sources": "review",
    "engines": "later",
    "qc": "adopt",
    "enrich": "later",
    "downstream": "later",
    "viz": "later",
    "report": "later",
    "cli": "adapt",
    "config": "adapt",
    "core": "adapt",
    "metadata": "adapt",
    "utils": "adapt",
    "pipeline": "adapt",
    "drop": "drop",
    "data": "data",
    "tests": "n/a",
}


def layer_for(rel: str) -> str:
    for prefix, layer in RULES:
        if rel.startswith(prefix):
            return layer
    return "unclassified"


rows = []
hashes = defaultdict(list)
for p in sorted(src.rglob("*.py")):
    if "__pycache__" in p.parts or not p.is_file():
        continue
    try:
        data = p.read_bytes()
    except OSError:
        continue
    rel = str(p.relative_to(src))
    text = data.decode("utf-8", "replace")
    m = re.search(r'^\s*(?:"""|\'\'\')(.*)$', text, re.M)
    doc = m.group(1).strip()[:70] if m else ""
    rows.append(
        {
            "rel": rel,
            "size": len(data),
            "defs": len(re.findall(r"^def ", text, re.M)),
            "classes": len(re.findall(r"^class ", text, re.M)),
            "doc": doc,
            "layer": layer_for(rel),
            "sha": hashlib.sha256(data).hexdigest(),
        }
    )
    hashes[hashlib.sha256(data).hexdigest()].append(rel)

# duplicate groups (identical content)
dupe_groups = [v for v in hashes.values() if len(v) > 1]
dupe_of = {}
for group in dupe_groups:
    keeper = min(group, key=len)
    for rel in group:
        if rel != keeper:
            dupe_of[rel] = keeper

# same-basename groups (possible forks)
by_name = defaultdict(list)
for r in rows:
    by_name[Path(r["rel"]).name].append(r["rel"])
name_dupes = {k: v for k, v in by_name.items() if len(v) > 1}

by_layer = defaultdict(lambda: [0, 0])
for r in rows:
    by_layer[r["layer"]][0] += 1
    by_layer[r["layer"]][1] += r["size"]

lines = [
    "# workflow_16s triage (draft)",
    "",
    "Heuristic classification of 684 modules into ampliconflow layers, with",
    "duplicate detection. Source: workflow_16s/src/workflow_16s @ de25d93.",
    "Status column is a first pass; deep reads refine the adopt list.",
    "",
    "## Layer totals",
    "",
    "| layer | modules | bytes | suggested status |",
    "|---|---:|---:|---|",
]
for layer, (n, b) in sorted(by_layer.items(), key=lambda kv: -kv[1][1]):
    lines.append(f"| {layer} | {n} | {b} | {STATUS.get(layer, 'review')} |")

lines += ["", "## Identical-content duplicate groups", ""]
if dupe_groups:
    for group in sorted(dupe_groups, key=lambda g: -len(g))[:40]:
        lines.append(f"- {len(group)} copies: " + ", ".join(f"`{g}`" for g in sorted(group)))
else:
    lines.append("- none")

lines += ["", "## Same-basename groups (possible forks)", ""]
for name, rels in sorted(name_dupes.items())[:40]:
    lines.append(f"- `{name}`: " + ", ".join(f"`{r}`" for r in sorted(rels)))

lines += [
    "",
    "## Modules",
    "",
    "| module | bytes | defs | classes | layer | status | note |",
    "|---|---:|---:|---:|---|---|---|",
]
for r in sorted(rows, key=lambda r: (r["layer"], -r["size"])):
    note = f"duplicate of {dupe_of[r['rel']]}" if r["rel"] in dupe_of else r["doc"]
    lines.append(
        f"| `{r['rel']}` | {r['size']} | {r['defs']} | {r['classes']} | "
        f"{r['layer']} | {STATUS.get(r['layer'], 'review')} | {note} |"
    )

out.parent.mkdir(parents=True, exist_ok=True)
out.write_text("\n".join(lines) + "\n", encoding="utf-8")

print(f"wrote {out}")
print(f"modules={len(rows)} layers={len(by_layer)} identical_dupe_groups={len(dupe_groups)} basename_groups={len(name_dupes)}")
print("--- layer totals ---")
for layer, (n, b) in sorted(by_layer.items(), key=lambda kv: -kv[1][1]):
    print(f"{n:>4} modules {b:>9,} bytes  {layer:>12}  -> {STATUS.get(layer, 'review')}")
print("--- biggest identical-content duplicate groups ---")
for group in sorted(dupe_groups, key=lambda g: -len(g))[:10]:
    print(f"  {len(group)}x: {', '.join(sorted(group)[:3])}{' ...' if len(group) > 3 else ''}")
