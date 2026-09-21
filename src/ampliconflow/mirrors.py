"""A second read source for a run whose primary archive host is unreachable.

The first read source is ENA: its metadata gives an https URL per file plus an md5, and
``download.download_file`` fetches it. ENA's file host (ftp.sra.ebi.ac.uk) has gone unreachable
for long stretches, and a failed download is today a hard failure for the whole run. This
module adds the NCBI fallback: the SRA Object Data Store (ODP) serves the same run as a `.sra`
archive, which fasterq-dump expands to fastq.

What differs, stated rather than hidden:

- NCBI serves `.sra`, not the ENA `.fastq.gz`, so there is no ENA md5 to check. A fallback file
  is recorded with ``md5_ok=None`` and ``source="ncbi-sra"``, and is never claimed verified.
- The reads are the same ones (ENA mirrors NCBI); only the container is ours.
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import httpx

from .errors import SourceError

ODP_URL = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{accession}/{accession}"
DEFAULT_FASTERQ = "fasterq-dump"
DEFAULT_RETRIES = 3


def odp_url(accession: str) -> str:
    """The object-store URL of a run's `.sra` archive."""
    return ODP_URL.format(accession=accession)


def tool_available(tool: str = DEFAULT_FASTERQ) -> bool:
    """True when fasterq-dump can be run (on PATH, or an explicit path)."""
    return bool(shutil.which(tool)) or Path(tool).is_file()


def _download_sra(
    accession: str,
    dest: Path,
    *,
    client: httpx.Client,
    retries: int,
    timeout: float,
    sleep=time.sleep,
) -> int:
    url = odp_url(accession)
    part = dest.with_name(dest.name + ".part")
    last: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            with client.stream("GET", url) as response:
                response.raise_for_status()
                size = 0
                with open(part, "wb") as handle:
                    for chunk in response.iter_bytes():
                        handle.write(chunk)
                        size += len(chunk)
            part.replace(dest)
            return size
        except (httpx.HTTPError, OSError) as error:
            last = error
            part.unlink(missing_ok=True)
            if attempt < retries:
                sleep(attempt)
    raise SourceError(f"ncbi fallback: cannot fetch {url}: {last}")


def _gzip(src: Path, dest: Path) -> int:
    with open(src, "rb") as fh, gzip.open(dest, "wb", compresslevel=6) as out:
        shutil.copyfileobj(fh, out)
    return dest.stat().st_size


def _mate_paths(accession: str, out_dir: Path, dest_dir: Path) -> list[tuple[Path, Path]]:
    """(produced fastq, destination .fastq.gz) pairs: both mates, then the single-end name."""
    return [
        (out_dir / f"{accession}_1.fastq", dest_dir / f"{accession}_1.fastq.gz"),
        (out_dir / f"{accession}_2.fastq", dest_dir / f"{accession}_2.fastq.gz"),
        (out_dir / f"{accession}.fastq", dest_dir / f"{accession}.fastq.gz"),
    ]


def fetch_run_from_ncbi(
    accession: str,
    dest_dir: str | Path,
    *,
    client: httpx.Client | None = None,
    fasterq_dump: str = DEFAULT_FASTERQ,
    retries: int = DEFAULT_RETRIES,
    timeout: float = 600.0,
    sleep=time.sleep,
) -> dict:
    """Fetch one run as fastq.gz from NCBI SRA. Never raises; returns a record.

    Keys: accession, source, ok, bytes, files (download-style records), error.
    """
    dest = Path(dest_dir)
    dest.mkdir(parents=True, exist_ok=True)
    base = {"accession": accession, "source": "ncbi-sra", "bytes": 0, "files": []}

    if not tool_available(fasterq_dump):
        return {**base, "ok": False, "error": f"{fasterq_dump} not found; cannot expand .sra"}

    own = client is None
    active = client or httpx.Client(follow_redirects=True, timeout=timeout)
    work = Path(tempfile.mkdtemp(prefix=f"ncbi-{accession}-"))
    try:
        sra = work / f"{accession}.sra"
        size = _download_sra(
            accession, sra, client=active, retries=retries, timeout=timeout, sleep=sleep
        )
        out = work / "fastq"
        out.mkdir()
        proc = subprocess.run(
            [
                fasterq_dump,
                "--split-files",
                "-e",
                "2",
                "-t",
                str(work),
                "-O",
                str(out),
                str(sra),
            ],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            return {
                **base,
                "ok": False,
                "error": f"fasterq-dump exit {proc.returncode}: {proc.stderr.strip()[:200]}",
            }
        records = []
        written = 0
        for produced, target in _mate_paths(accession, out, dest):
            if not produced.is_file():
                continue
            written += _gzip(produced, target)
            records.append(
                {
                    "url": f"ncbi:{accession}",
                    "path": str(target),
                    "bytes": target.stat().st_size,
                    "skipped": False,
                    "md5_ok": None,
                    "source": "ncbi-sra",
                }
            )
        if not records:
            return {**base, "ok": False, "error": "fasterq-dump produced no fastq"}
        return {**base, "ok": True, "bytes": written, "sra_bytes": size, "files": records}
    except (SourceError, OSError) as error:
        return {**base, "ok": False, "error": str(error)}
    finally:
        if own:
            active.close()
        shutil.rmtree(work, ignore_errors=True)
