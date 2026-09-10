"""Local directory source: FASTQ files on disk, described honestly.

A local directory carries no metadata, so the conventions below are explicit rather than
implied, and nothing is invented:

- Each file is one mate of one run. The run accession is the file name with the mate
  suffix removed (`_1`, `_2`, `_R1`, `_R2`, or nothing for single-end).
- The sample accession equals the run accession, because a directory holds no sample
  linkage.
- The study accession is the directory name when it looks like an accession
  (`PRJ...`, `ERP...`, `SRP...`, `DRP...`), otherwise the directory basename.
- Read counts are counted up to a cap and reported as a lower bound once the cap is
  reached, because counting a 20 GB file to be exact is not worth it at discovery time.

Files that are neither FASTQ nor gzipped FASTQ are ignored, so a directory can hold logs
and intermediates without confusing discovery.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import dnaio

from ..models import DataSource, LibraryLayout, Run, Sample, Study

DEFAULT_PATTERN = "*.fastq*"
DEFAULT_READ_CAP = 1_000

SEQUENCE_SUFFIXES = (
    ".fastq.gz",
    ".fq.gz",
    ".fastq",
    ".fq",
    ".fasta.gz",
    ".fa.gz",
    ".fasta",
    ".fa",
)

_ACCESSION = re.compile(r"^(?:PRJ[ENSD][A-Z]?\d+|E[RS]P\d+|SRP\d+|DRP\d+)$", re.IGNORECASE)
_MATE_SUFFIXES = (
    (re.compile(r"([._-])R1$", re.IGNORECASE), 1),
    (re.compile(r"([._-])R2$", re.IGNORECASE), 2),
    (re.compile(r"([._-])1$"), 1),
    (re.compile(r"([._-])2$"), 2),
)


@dataclass(frozen=True)
class RunFiles:
    """One run's files, as found on disk."""

    accession: str
    files: tuple[Path, ...]
    layout: LibraryLayout
    read_count: int | None
    read_count_capped: bool


@dataclass
class LocalBundle:
    """What discovery produced."""

    study: Study
    samples: tuple[Sample, ...] = ()
    runs: tuple[Run, ...] = ()
    files: dict[str, tuple[Path, ...]] = field(default_factory=dict)
    capped: frozenset[str] = frozenset()

    @property
    def run_files(self) -> tuple[RunFiles, ...]:
        by_accession: dict[str, list[Path]] = {}
        for accession, paths in self.files.items():
            by_accession.setdefault(accession, []).extend(paths)
        runs = {run.accession: run for run in self.runs}
        return tuple(
            RunFiles(
                accession=accession,
                files=tuple(sorted(paths)),
                layout=runs[accession].layout,
                read_count=runs[accession].read_count,
                read_count_capped=accession in self.capped,
            )
            for accession, paths in sorted(by_accession.items())
        )


def _run_stem(path: Path) -> str:
    """File name with the sequence suffix removed, leaving any mate suffix in place."""
    name = path.name
    for suffix in SEQUENCE_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def _split_mate(stem: str) -> tuple[str, int | None]:
    for pattern, mate in _MATE_SUFFIXES:
        if pattern.search(stem):
            return pattern.sub("", stem), mate
    return stem, None


def _count_reads(path: Path, cap: int) -> tuple[int | None, bool]:
    """Reads in a file, counted up to `cap`. Returns (count, capped)."""
    count = 0
    try:
        with dnaio.open(str(path)) as handle:
            for _ in handle:
                count += 1
                if count >= cap:
                    return count, True
    except (OSError, ValueError, EOFError):
        return None, False
    return count, False


def discover(
    path: str | Path,
    *,
    pattern: str = DEFAULT_PATTERN,
    read_cap: int = DEFAULT_READ_CAP,
) -> LocalBundle:
    """Find runs under a directory, without inventing metadata."""
    root = Path(path)
    if not root.exists():
        raise FileNotFoundError(f"no such directory: {root}")
    directory = root if root.is_dir() else root.parent

    grouped: dict[str, list[Path]] = {}
    for candidate in sorted(directory.glob(pattern)):
        if not candidate.is_file():
            continue
        if not candidate.name.endswith(SEQUENCE_SUFFIXES):
            continue
        accession, _ = _split_mate(_run_stem(candidate))
        grouped.setdefault(accession, []).append(candidate)

    study_accession = directory.name
    samples: list[Sample] = []
    runs: list[Run] = []
    files: dict[str, tuple[Path, ...]] = {}
    capped: set[str] = set()
    for accession, paths in sorted(grouped.items()):
        mates = {_split_mate(_run_stem(p))[1] for p in paths}
        layout = LibraryLayout.PAIRED if len(paths) > 1 or mates == {1, 2} else LibraryLayout.SINGLE
        count, hit_cap = _count_reads(paths[0], read_cap)
        if hit_cap:
            capped.add(accession)
        samples.append(Sample(accession=accession, study_accession=study_accession))
        runs.append(
            Run(
                accession=accession,
                sample_accession=accession,
                layout=layout,
                read_count=count,
                urls=[str(p) for p in paths],
            )
        )
        files[accession] = tuple(paths)

    title = f"local files under {directory.name}"
    study = Study(
        accession=study_accession,
        source=DataSource.LOCAL,
        title=title,
        sample_count=len(samples),
    )
    return LocalBundle(
        study=study, samples=tuple(samples), runs=tuple(runs), files=files, capped=frozenset(capped)
    )


def likely_accession(stem: str) -> bool:
    """Whether a name looks like an archive accession, used only for reporting."""
    return bool(_ACCESSION.match(stem))


class LocalSource:
    """StudySource over a local directory."""

    name = "local"

    def __init__(self, path: str | Path, *, read_cap: int = DEFAULT_READ_CAP):
        self.path = Path(path)
        self.read_cap = read_cap
        self._bundle: LocalBundle | None = None

    @property
    def bundle(self) -> LocalBundle:
        if self._bundle is None:
            self._bundle = discover(self.path, read_cap=self.read_cap)
        return self._bundle

    def fetch_study(self, accession: str | None = None) -> Study:  # noqa: ARG002
        return self.bundle.study

    def fetch_samples(self, study_accession: str | None = None) -> list[Sample]:  # noqa: ARG002
        return list(self.bundle.samples)

    def fetch_runs(self, study_accession: str | None = None) -> list[Run]:  # noqa: ARG002
        return list(self.bundle.runs)

    def search(self, **filters) -> list[Study]:  # noqa: ARG002
        raise NotImplementedError("a local directory is not a discovery source")
