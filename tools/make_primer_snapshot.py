"""Extract the legacy primer DB into a packaged JSON snapshot (source read-only)."""
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

src_file = Path(sys.argv[1]).resolve()  # workflow_16s/src/workflow_16s/primer_db.py
out = Path(sys.argv[2])                 # ampliconflow/data/primer_snapshot.json

spec = importlib.util.spec_from_file_location("legacy_primer_db", src_file)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

entries = [dict(e) for e in mod.PRIMER_DB]
names = [e["name"] for e in entries]
dupes = sorted({n for n in names if names.count(n) > 1})

repo_root = src_file.parents[2]
try:
    rev = subprocess.run(
        ["git", "-C", str(repo_root), "rev-parse", "--short", "HEAD"],
        capture_output=True, text=True, check=True,
    ).stdout.strip()
except Exception:
    rev = "unknown"

payload = {
    "source": {
        "path": str(src_file),
        "revision": rev,
        "origin": "probeBase (https://probebase.net) via workflow_16s primer_db.py",
        "citation": "Greuter et al. 2016 NAR; Loy et al. 2007 NAR; Loy et al. 2003 NAR",
        "note": "Read-only snapshot extracted for ampliconflow. See PROVENANCE.md.",
    },
    "snapshot_date": "2026-09-09",
    "count": len(entries),
    "unique_names": len(set(names)),
    "duplicate_names": dupes,
    "fields": sorted({k for e in entries for k in e}),
    "entries": entries,
}

out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
print(f"wrote {out}")
print(f"entries={len(entries)} unique={len(set(names))} dup_names={len(dupes)}")
print("sha256:", hashlib.sha256(out.read_bytes()).hexdigest()[:16])
