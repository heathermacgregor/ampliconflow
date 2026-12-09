"""Convert a folder of PDFs into plain text, with an index that says what each one is.

Papers arrive in a Downloads folder, often several layers deep, often twice under different
names. This walks the tree, fingerprints each file so a duplicate is converted once, extracts
the text, and writes an index that names the DOI and any ENA/SRA accessions it found. The text
is what the local model reads; the index is how a release is matched to its paper.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

ACCESSION = re.compile(r"\b((?:PRJ(?:EB|NA|DB)\d{3,})|(?:SAM[END][A-Z]?\d{4,})|"
                       r"(?:(?:SRR|ERR|DRR)\d{5,}))\b")
DOI = re.compile(r"\b(10\.\d{4,9}/[-._;()/:A-Za-z0-9]+)\b")


def _extract(path: Path) -> tuple[str, int]:
    from pypdf import PdfReader

    reader = PdfReader(str(path))
    pages = []
    for page in reader.pages:
        try:
            pages.append(page.extract_text() or "")
        except Exception:
            pages.append("")
    return "\n\n".join(pages), len(reader.pages)


def _slug(name: str, limit: int = 60) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()
    return cleaned[:limit] or "paper"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()

    root = args.root
    out = args.out or (Path("/home/macgregor/.openclaw/workspace/papers_text"))
    out.mkdir(parents=True, exist_ok=True)
    pdfs = sorted(path for path in root.rglob("*.pdf") if path.is_file())
    if args.limit:
        pdfs = pdfs[: args.limit]

    rows = []
    seen: dict[str, str] = {}
    converted = skipped = failed = 0
    for position, pdf in enumerate(pdfs, start=1):
        digest = hashlib.sha256(pdf.read_bytes()).hexdigest()
        if digest in seen:
            skipped += 1
            continue
        try:
            text, pages = _extract(pdf)
        except Exception as error:
            failed += 1
            rows.append({"source": str(pdf), "sha256": digest, "status": "failed",
                         "detail": f"{type(error).__name__}: {error}"})
            continue
        if len(text.strip()) < 400:
            failed += 1
            rows.append({"source": str(pdf), "sha256": digest, "status": "no_text",
                         "pages": pages, "chars": len(text)})
            continue
        stem = f"{digest[:12]}-{_slug(pdf.stem)}{'.md'}"
        target = out / stem
        # A markdown wrapper keeps the provenance and the page count with the text.
        target.write_text(
            f"---\nsource: {pdf}\nsha256: {digest}\npages: {pages}\n---\n\n" + text,
            encoding="utf-8")
        seen[digest] = stem
        converted += 1
        accessions = sorted(set(ACCESSION.findall(text)))[:12]
        doios = sorted(set(DOI.findall(text)))[:3]
        rows.append({"source": str(pdf), "sha256": digest, "status": "ok", "text": stem,
                     "pages": pages, "chars": len(text),
                     "accessions": ",".join(accessions), "doi": ",".join(doios)})
        if position % 25 == 0:
            print(f"{position}/{len(pdfs)} converted={converted} skipped={skipped} failed={failed}",
                  flush=True)

    index = out / "index.tsv"
    columns = ["source", "sha256", "status", "text", "pages", "chars", "accessions", "doi"]
    with index.open("w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(name, "")) for name in columns) + "\n")
    print(json.dumps({"pdfs": len(pdfs), "converted": converted, "duplicates": skipped,
                      "failed": failed, "index": str(index)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
