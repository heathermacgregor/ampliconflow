"""Inventory the existing workflow_16s source tree (read-only) into a code map."""
import re
import sys
from pathlib import Path

src = Path(sys.argv[1])
out = Path(sys.argv[2])

TOPICS = {
    "sources: ENA/SRA/NCBI accessions & fetch": r"ena|sra|ncbi|entrez|efetch|esearch|biosample|bioproject",
    "denoise/table engines": r"qiime|dada2|vsearch|cutadapt|fastq_mergepairs|cluster|otu|asv",
    "publication metadata": r"publication|pubmed|pmc|europepmc|doi|citation|crossref",
    "environmental / geo enrichment": r"environment|latitude|longitude|\bgeo\b|soil|climate|georoc|gee_",
    "primer / 16S QC": r"primer|probe|iupac|16s|region|subfragment|vregion",
    "metadata / protocols": r"metadata|protocol|manifest|barcode",
}

rows = []
topic_hits = {k: [] for k in TOPICS}

oddities = []
for p in sorted(src.rglob("*.py")):
    if "__pycache__" in p.parts:
        continue
    if not p.is_file():
        oddities.append(f"{p.relative_to(src)} (not a file)")
        continue
    try:
        text = p.read_text(errors="replace")
    except OSError as exc:  # unreadable entry - report, do not crash
        oddities.append(f"{p.relative_to(src)} (unreadable: {exc})")
        continue
    rel = str(p.relative_to(src))
    defs = len(re.findall(r"^def ", text, re.M))
    classes = len(re.findall(r"^class ", text, re.M))
    m = re.search(r'^\s*(?:"""|\'\'\')(.*)$', text, re.M)
    doc = m.group(1).strip()[:90] if m else ""
    rows.append((rel, len(text), defs, classes, doc))
    low = text.lower()
    for label, pat in TOPICS.items():
        if re.search(pat, low):
            topic_hits[label].append(rel)

lines = [
    "# workflow_16s code map",
    "",
    "Read-only inventory produced for the ampliconflow adoption.",
    "Source: `workflow_16s/src/workflow_16s` at rev `de25d93` (2026-07-17).",
    f"Modules: {len(rows)}. Source bytes: {sum(r[1] for r in rows)}.",
    "",
    "| module | bytes | defs | classes | first docstring line |",
    "|---|---:|---:|---:|---|",
]
for rel, size, defs, classes, doc in rows:
    lines.append(f"| `{rel}` | {size} | {defs} | {classes} | {doc} |")

lines += ["", "## Oddities (non-file or unreadable *.py entries)", ""]
if oddities:
    for item in oddities:
        lines.append(f"- {item}")
else:
    lines.append("- none")

lines += ["", "## Topic index", ""]
for label, files in topic_hits.items():
    lines.append(f"**{label}** ({len(files)} modules)")
    lines.append("")
    for f in files:
        lines.append(f"- `{f}`")
    lines.append("")

out.parent.mkdir(parents=True, exist_ok=True)
out.write_text("\n".join(lines) + "\n", encoding="utf-8")

print(f"wrote {out} modules={len(rows)} bytes={sum(r[1] for r in rows)}")
print("--- modules sorted by size ---")
for rel, size, defs, classes, doc in sorted(rows, key=lambda r: -r[1]):
    print(f"{size:>7}  {defs:>4}d {classes:>2}c  {rel}")
print("--- topic coverage ---")
for label, files in topic_hits.items():
    print(f"{len(files):>4}  {label}")
print("--- oddities ---")
for item in oddities:
    print(item)
