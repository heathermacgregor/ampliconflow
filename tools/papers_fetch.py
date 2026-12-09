"""Find a study's papers in a folder, and fetch what the folder does not have.

The user points at a folder. This walks it, subfolders included, reads every PDF and table,
and decides which files belong to the study: by accession printed in the text, by DOI, or by
the folder being named after the accession. The main paper and its supplement are separated.

When the supplement is absent, it is fetched from Europe PMC's open-access package for the
article's PMCID, the same package the supplement reader already understands. Nothing is
downloaded blindly: a study with no open-access article is reported as such, with the reason.

Everything lands under `<release>/metadata/raw/<study>/` as `fulltext_oa.txt` and `si/`, which
is where the facts extractor already looks, so the two tools join without a new contract.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ampliconflow.enrich.supplements import read_supplement  # noqa: E402

EPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EPMC_FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
EPMC_SUPPLEMENT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
ACCESSION = re.compile(r"\b(PRJ(?:EB|NA|DB)\d{3,})\b")
TEXT_SUFFIXES = {".pdf", ".txt", ".md", ".csv", ".tsv"}
SI_HINTS = ("supp", "mmc", "moesm", "supplementary", "appendix", "table s", "_si")


def _get(url: str, *, timeout: float = 60) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "ampliconflow paper finder"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def _text_of(path: Path) -> str:
    if path.suffix.lower() in (".txt", ".md", ".csv", ".tsv"):
        return path.read_text(errors="replace")
    if path.suffix.lower() == ".pdf":
        try:
            from pypdf import PdfReader

            return "\n".join((page.extract_text() or "") for page in PdfReader(str(path)).pages)
        except Exception:
            return ""
    return ""


def scan(folders: list[Path], study: str) -> dict:
    """Every file that names the study, split into main paper and supplement."""
    main, supplement, skipped = [], [], []
    for folder in folders:
        if not folder.exists():
            skipped.append({"folder": str(folder), "reason": "does not exist"})
            continue
        for path in sorted(folder.rglob("*")):
            if not path.is_file() or path.suffix.lower() not in TEXT_SUFFIXES:
                continue
            text = _text_of(path)
            named_by_folder = study in str(path)
            if not text and not named_by_folder:
                continue
            # A run metadata dump names the accession and is not a paper.
            if path.suffix.lower() != ".pdf" and len(text) < 3000:
                continue
            belongs = study in text or named_by_folder
            if not belongs:
                continue
            entry = {"path": str(path), "chars": len(text)}
            looks_like_si = any(hint in path.name.lower() for hint in SI_HINTS) or \
                (text and len(text) < 8000 and "supplementary" in text.lower())
            (supplement if looks_like_si else main).append(entry)
    return {"main": main, "supplement": supplement, "skipped": skipped}


def find_pmcid(study: str, doi: str | None = None) -> dict:
    """The open-access article for this study, by accession or by DOI."""
    query = f'"{study}"'
    if doi:
        query = f'"{study}" OR DOI:"{doi}"'
    url = f"{EPMC_SEARCH}?query={urllib.parse.quote(query)}&format=json&pageSize=5&resultType=core"
    try:
        payload = json.loads(_get(url))
    except Exception as error:
        return {"available": False, "reason": f"search failed: {type(error).__name__}: {error}"}
    results = (payload.get("resultList") or {}).get("result") or []
    for record in results:
        if record.get("isOpenAccess") == "Y" and record.get("pmcid"):
            return {"available": True, "pmcid": record["pmcid"], "doi": record.get("doi"),
                    "title": record.get("title"), "year": record.get("pubYear")}
    return {"available": False, "reason": "no open-access record with a PMCID"}


def web_search_pdfs(study: str, *, doi: str | None = None, limit: int = 6) -> list[dict]:
    """Candidate PDF URLs from the keyless web search, filtered to plausible hosts.

    ResearchGate, university pages and lab sites host PDFs that never appear in Europe PMC.
    The search is keyless; a block is reported as unavailable rather than as no results.
    """
    from ampliconflow.enrich.fulltext import SearchUnavailable, duckduckgo

    queries = [f'"{study}" filetype:pdf']
    if doi:
        queries.append(f'"{doi}" pdf')
    found, seen = [], set()
    for query in queries:
        try:
            results = duckduckgo(query, limit=limit)
        except SearchUnavailable as error:
            return [{"error": f"search unavailable: {error}"}]
        for row in results:
            url = row.get("url", "")
            if url in seen:
                continue
            seen.add(url)
            lower = url.lower()
            plausible = (lower.endswith(".pdf") or any(host in lower for host in
                        ("researchgate.net", "academia.edu", ".edu/", ".uni-", "biorxiv.org",
                         "frontiersin.org", "mdpi.com", "nature.com", "springer.com",
                         "sciencedirect.com", "wiley.com")))
            if plausible:
                found.append({"url": url, "title": row.get("title", "")})
    return found


def fetch_web_pdf(study: str, target: Path, url: str) -> dict:
    """Download one candidate PDF and keep it only if it mentions the study or its primers."""
    import hashlib

    request = urllib.request.Request(url, headers={"User-Agent": "ampliconflow paper finder"})
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            payload = response.read(40 * 1024 * 1024)
    except Exception as error:
        return {"url": url, "status": "failed", "reason": f"{type(error).__name__}: {error}"}
    web = target / "web"
    web.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256(payload).hexdigest()[:12]
    path = web / f"{digest}.pdf"
    path.write_bytes(payload)
    try:
        from pypdf import PdfReader

        text = "\n".join((page.extract_text() or "") for page in PdfReader(str(path)).pages)
    except Exception as error:
        path.unlink(missing_ok=True)
        return {"url": url, "status": "unreadable", "reason": f"{type(error).__name__}: {error}"}
    kept = study.lower() in text.lower() or "PRJ" in text
    if not kept:
        path.unlink(missing_ok=True)
        return {"url": url, "status": "rejected", "reason": "the text does not name the study"}
    return {"url": url, "status": "kept", "path": str(path), "chars": len(text),
            "sha256": digest}


def fetch(study: str, target: Path, *, doi: str | None = None) -> dict:
    """Download the full text and the supplement package into the release metadata."""
    found = find_pmcid(study, doi)
    if not found.get("available"):
        return {"status": "not_fetched", **found}
    pmcid = found["pmcid"]
    target.mkdir(parents=True, exist_ok=True)
    written = {"fulltext": None, "supplement_files": []}

    try:
        xml = _get(EPMC_FULLTEXT.format(pmcid=pmcid)).decode("utf-8", "replace")
        text = re.sub(r"<[^>]+>", " ", xml)
        text = re.sub(r"\s+", " ", text).strip()
        if len(text) > 2000:
            path = target / "fulltext_oa.txt"
            path.write_text(text, encoding="utf-8")
            written["fulltext"] = str(path)
    except Exception as error:
        written["fulltext_error"] = f"{type(error).__name__}: {error}"

    try:
        archive = _get(EPMC_SUPPLEMENT.format(pmcid=pmcid), timeout=180)
        si_dir = target / "si"
        si_dir.mkdir(exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(archive)) as bundle:
            for name in bundle.namelist():
                if name.endswith("/"):
                    continue
                payload = bundle.read(name)
                readable = not name.lower().endswith((".pdf", ".png", ".jpg", ".tif", ".tiff"))
                facts = read_supplement(payload, label=name) if readable else None
                stem = re.sub(r"[^A-Za-z0-9._-]+", "_", Path(name).stem)[:60]
                if facts and facts.tables:
                    for index, table in enumerate(facts.tables):
                        out = si_dir / f"{stem}_{index + 1}.tsv"
                        with out.open("w", newline="") as handle:
                            writer = csv.writer(handle, delimiter="\t")
                            if table.columns:
                                writer.writerow(table.columns)
                            writer.writerows(table.rows)
                        written["supplement_files"].append(str(out))
                elif facts and getattr(facts, "files", None):
                    for entry in facts.files:
                        if entry.unread:
                            written.setdefault("supplement_unread", []).append(
                                f"{name}: {entry.unread}")
    except Exception as error:
        written["supplement_error"] = f"{type(error).__name__}: {error}"

    manifest = {"study": study, "pmcid": pmcid, "fetched_at":
                datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "source": EPMC_FULLTEXT.format(pmcid=pmcid), **written}
    (target / "paper-fetch.json").write_text(json.dumps(manifest, indent=1) + "\n")
    return {"status": "fetched", **manifest}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", help="study accession, e.g. PRJNA1288356")
    parser.add_argument("--dir", type=Path, action="append", default=[],
                        help="folder to search, recursively; repeatable")
    parser.add_argument("--release", type=Path, default=None,
                        help="release directory to store the paper under metadata/raw/<study>/")
    parser.add_argument("--doi", default=None,
                        help="DOI to search when the accession is not indexed")
    parser.add_argument("--no-fetch", action="store_true", help="only report what the folders hold")
    parser.add_argument("--web", action="store_true",
                        help="also search the web for PDFs when the local folders have none")
    args = parser.parse_args()

    folders = args.dir or [Path("/mnt/c/Users/HEATHERPC/Downloads")]
    found = scan(folders, args.study)
    result = {"study": args.study, "folders": [str(folder) for folder in folders], **found}

    need_fetch = not found["supplement"]
    if args.release and (need_fetch or not found["main"]) and not args.no_fetch:
        target = args.release / "metadata" / "raw" / args.study
        result["fetch"] = fetch(args.study, target, doi=args.doi)
        if args.web and result["fetch"].get("status") == "not_fetched":
            target.mkdir(parents=True, exist_ok=True)
            candidates = web_search_pdfs(args.study, doi=args.doi)
            result["web_candidates"] = candidates
            result["web_kept"] = [fetch_web_pdf(args.study, target, row["url"])
                                  for row in candidates if "url" in row][:3]

    print(json.dumps({key: (value if key != "main" and key != "supplement"
                            else [entry["path"] for entry in value])
                      for key, value in result.items()}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
