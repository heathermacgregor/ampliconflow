"""Download run reads from a metadata source, cheaply (P6).

Efficacy and a small footprint: stream to disk (never buffer a whole file), skip a file
that is already complete, verify the archive md5 the source provides, retry transient
failures with backoff, and remove partial files on failure so a rerun is clean. A bounded
number of files download at a time, which is plenty for ENA.

Files keep the source's own name (`ERR1_1.fastq.gz`), so discovery groups mates by run
accession without extra bookkeeping, and nothing is decompressed or duplicated.
"""

from __future__ import annotations

import hashlib
import time
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import httpx

from .errors import SourceError
from .mirrors import DEFAULT_FASTERQ, fetch_run_from_ncbi
from .models import Run
from .qc.marker import foreign_marker

PART_SUFFIX = ".part"
DEFAULT_RETRIES = 3
DEFAULT_TIMEOUT = 120.0

# Amplicon reads are what this pipeline processes, and the archive labels them AMPLICON. A
# study can carry WGS, RNA-Seq or bisulfite runs beside its 16S ones (PRJEB64334: 1,508 runs,
# ~892 WGS), and downloading those is waste at best and terabytes at worst. Only a strategy
# the archive declares is judged; a run the archive does not label is kept, because "not said"
# is not "not amplicon".
AMPLICON_STRATEGIES: tuple[str, ...] = ("AMPLICON",)

# A run above this many reads is not downloaded unless the caller raises or clears the cap.
# Amplicon runs go from thousands to a few million reads; the cap catches the run that is
# really a metagenome wearing an amplicon label, and the deeply sequenced amplicon run that
# would dominate a task. 0 turns the cap off.
DEFAULT_MAX_READS_PER_RUN = 20_000_000


def select_runs(
    runs: Sequence[Run],
    *,
    strategies: Sequence[str] = AMPLICON_STRATEGIES,
    max_reads_per_run: int | None = DEFAULT_MAX_READS_PER_RUN,
    marker_gate: bool = True,
    expected_marker: str = "16S",
) -> tuple[list[Run], list[tuple[str, str]]]:
    """Split runs into (keep, dropped) by declared library strategy and a read cap.

    `dropped` carries (accession, reason) so the caller can say what it skipped and why. An
    empty `strategies` keeps every strategy; an empty or zero `max_reads_per_run` keeps every
    size. A run with no declared strategy or no read count is kept on that axis: the archive
    not saying is not evidence that the run is the wrong kind.
    """
    wanted = {s.strip().upper() for s in strategies if s and s.strip()}
    keep: list[Run] = []
    dropped: list[tuple[str, str]] = []
    for run in runs:
        strategy = (run.library_strategy or "").strip()
        if wanted and strategy and strategy.upper() not in wanted:
            dropped.append((run.accession, f"library_strategy {strategy} is not amplicon"))
            continue
        # A mixed-marker study says so in its own text: PRJNA188932 declares 12 chitinase
        # runs beside 14 16S ones, all AMPLICON. Dropped before the download, like the
        # strategy filter, because the cost is the download (qc/marker.py).
        foreign = foreign_marker(run.description, expected_marker) if marker_gate else None
        if foreign:
            dropped.append(
                (run.accession, f"the run's own text names {foreign}, not {expected_marker}")
            )
            continue
        if max_reads_per_run and run.read_count and run.read_count > max_reads_per_run:
            dropped.append(
                (run.accession, f"{run.read_count} reads is above the {max_reads_per_run} cap")
            )
            continue
        keep.append(run)
    return keep, dropped


def md5_file(path: str | Path) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def local_name(url: str) -> str:
    """The file name a URL points at (the accession and mate suffix come from here)."""
    return url.rstrip("/").rsplit("/", 1)[-1]


def download_file(
    url: str,
    dest: str | Path,
    *,
    md5: str | None = None,
    client: httpx.Client | None = None,
    retries: int = DEFAULT_RETRIES,
    timeout: float = DEFAULT_TIMEOUT,
    sleep=time.sleep,
) -> dict:
    """Download one file to `dest`, atomically and idempotently. Returns a record."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file():
        if md5 is None:
            size = dest.stat().st_size
            return {"url": url, "path": str(dest), "bytes": size, "skipped": True, "md5_ok": None}
        if md5_file(dest) == md5:
            size = dest.stat().st_size
            return {"url": url, "path": str(dest), "bytes": size, "skipped": True, "md5_ok": True}

    part = dest.with_name(dest.name + PART_SUFFIX)
    own = client is None
    active = client or httpx.Client(follow_redirects=True, timeout=timeout)
    last: Exception | None = None
    try:
        for attempt in range(1, retries + 1):
            try:
                with active.stream("GET", url) as response:
                    response.raise_for_status()
                    size = 0
                    with open(part, "wb") as handle:
                        for chunk in response.iter_bytes():
                            handle.write(chunk)
                            size += len(chunk)
                if md5 is not None and md5_file(part) != md5:
                    raise SourceError(f"md5 mismatch for {url}")
                part.replace(dest)
                return {
                    "url": url,
                    "path": str(dest),
                    "bytes": size,
                    "skipped": False,
                    "md5_ok": None if md5 is None else True,
                }
            except (httpx.HTTPError, OSError, SourceError) as error:
                last = error
                part.unlink(missing_ok=True)
                if attempt < retries:
                    sleep(attempt)
        raise SourceError(f"download failed after {retries} attempt(s): {url}: {last}")
    finally:
        if own:
            active.close()


def _tasks(runs, dest_dir) -> list[tuple[str, Path, str | None, str]]:
    dest = Path(dest_dir)
    tasks: list[tuple[str, Path, str | None, str]] = []
    for run in runs:
        checksums = list(getattr(run, "checksums", []) or [])
        for index, url in enumerate(run.urls):
            md5 = checksums[index] if index < len(checksums) and checksums[index] else None
            tasks.append((url, dest / local_name(url), md5, run.accession))
    return tasks


def _one(task, client, retries):
    url, dest, md5, accession = task
    try:
        record = download_file(url, dest, md5=md5, client=client, retries=retries)
    except SourceError as error:
        record = {
            "url": url,
            "path": str(dest),
            "bytes": 0,
            "skipped": False,
            "md5_ok": None,
            "error": str(error),
        }
    return {**record, "accession": accession}


def download_study(
    runs,
    dest_dir,
    *,
    jobs: int = 4,
    retries: int = DEFAULT_RETRIES,
    fallback: bool = True,
    fasterq_dump: str = DEFAULT_FASTERQ,
) -> dict:
    """Download every run's reads under `dest_dir`. Returns a summary of the transfer.

    A run whose ENA files all fail is retried once from NCBI SRA (mirrors.fetch_run_from_ncbi).
    Those files are recorded `md5_ok=None` and `source="ncbi-sra"`, because NCBI serves `.sra`
    and there is no ENA checksum to check against. `fallback=False` restores ENA-only.
    """
    tasks = _tasks(runs, dest_dir)
    if not tasks:
        return {
            "files": 0,
            "bytes": 0,
            "skipped": 0,
            "failed": 0,
            "fallback_runs": 0,
            "fallback_failed": 0,
            "results": [],
        }
    with httpx.Client(follow_redirects=True, timeout=DEFAULT_TIMEOUT) as client:
        with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
            results = list(pool.map(lambda task: _one(task, client, retries), tasks))
        # A file that failed every per-attempt retry gets one more pass, serially, before the
        # study is allowed to fail. ENA drops connections in bursts; by the time a run of four
        # thousand files ends, the burst is over, and a second pass costs only the misses.
        missed = [task for task, item in zip(tasks, results, strict=True) if "error" in item]
        if missed:
            retry_results = [_one(task, client, retries) for task in missed]
            retried = iter(retry_results)
            results = [next(retried) if "error" in item else item
                       for item in results]

    fallback_runs: list[dict] = []
    if fallback:
        failed = [item for item in results if "error" in item]
        for accession in dict.fromkeys(item["accession"] for item in failed):
            record = fetch_run_from_ncbi(accession, dest_dir, fasterq_dump=fasterq_dump)
            fallback_runs.append(record)
            if record.get("ok"):
                results = [
                    item
                    for item in results
                    if not (item["accession"] == accession and "error" in item)
                ]
                results.extend({**item, "accession": accession} for item in record["files"])

    failed = [item for item in results if "error" in item]
    return {
        "files": len(results),
        "bytes": sum(item["bytes"] for item in results),
        "skipped": sum(1 for item in results if item["skipped"]),
        "failed": len(failed),
        "failed_samples": [{"url": item.get("url"), "error": str(item.get("error"))[:160]}
                           for item in failed[:5]],
        "fallback_runs": sum(1 for record in fallback_runs if record.get("ok")),
        "fallback_failed": sum(1 for record in fallback_runs if not record.get("ok")),
        "results": results,
    }
