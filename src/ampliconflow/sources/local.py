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

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

import dnaio

from ..errors import SourceError
from ..models import DataSource, LibraryLayout, Run, Sample, Study

DEFAULT_PATTERN = "*.fastq*"
DEFAULT_READ_CAP = 1_000
SAMPLESHEET_SUFFIXES = (".tsv", ".csv")

# Accepted header spellings, so a hand-written sheet does not need our exact names.
_COLUMN_ALIASES: dict[str, set[str]] = {
    "sample": {"sample", "sample_id", "sample_accession", "sample-name", "sampleid", "name"},
    "r1": {"r1", "read1", "read_1", "forward", "fwd", "file1", "fastq_1"},
    "r2": {"r2", "read2", "read_2", "reverse", "rev", "file2", "fastq_2"},
    "study": {"study", "study_accession", "study_id", "project"},
}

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


def _mate_sort_key(path: Path) -> tuple[int, str]:
    """Order a run's files as mate 1, mate 2, then unlabelled.

    Lexicographic order puts "SRR1.fastq.gz" before "SRR1_1.fastq.gz", so a run
    carrying an unlabelled file plus a _1/_2 pair was read as two mate-1 files
    and failed with "mates are out of sync".
    """
    _, mate = _split_mate(_run_stem(path))
    return (0 if mate == 1 else 1 if mate == 2 else 2, path.name)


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
                files=tuple(sorted(paths, key=_mate_sort_key)),
                layout=runs[accession].layout,
                read_count=runs[accession].read_count,
                read_count_capped=accession in self.capped,
            )
            for accession, paths in sorted(by_accession.items())
        )


# A file that came out of this pipeline carries its stage in the name, and feeding trimmed
# reads back in made the sample `SRR34420672.trimmed`. That string became a column of the
# count table and would have become a sample ID in a release.
STAGE_SUFFIXES = (".trimmed", ".merged", ".filt", ".filtered", ".merge", ".trim")

# A directory named for the study plus a stage, `PRJNA1288356_trimmed`, is still that study.
# Without this the release was published as dataset `PRJNA1288356_trimmed`.
_ACCESSION_PREFIX = re.compile(r"^(PRJ[A-Z]{2}\d+|SAM[A-Z]?\d+|SR[RP]\d+|ERR\d+|DRR\d+)")


def study_accession_from(text: str) -> str:
    """The accession at the start of a directory or file name, when there is one."""
    match = _ACCESSION_PREFIX.match(text)
    return match.group(1) if match else text


def _run_stem(path: Path) -> str:
    """File name with the sequence suffix removed, leaving any mate suffix in place."""
    name = path.name
    for suffix in SEQUENCE_SUFFIXES:
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    else:
        name = path.stem
    for suffix in STAGE_SUFFIXES:
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name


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


def _delimiter(path: Path) -> str:
    return "\t" if path.suffix.lower() == ".tsv" else ","


def _cell(row: list[str], columns: dict[str, int | None], key: str) -> str:
    index = columns.get(key)
    return row[index].strip() if index is not None and index < len(row) else ""


def _column_index(header: list[str], wanted: set[str]) -> int | None:
    lowered = {name.strip().lower(): index for index, name in enumerate(header)}
    for alias in wanted:
        if alias in lowered:
            return lowered[alias]
    return None


def read_samplesheet(path: str | Path, *, read_cap: int = DEFAULT_READ_CAP) -> LocalBundle:
    """A TSV/CSV samplesheet as a bundle: one row is one sample with one or two reads.

    Headers are matched loosely (sample/sample_id, r1/read1, r2/read2, study), paths are
    resolved relative to the sheet, and a missing file or column is an error naming the
    line, so the failure is actionable rather than a later crash.
    """
    sheet = Path(path)
    if not sheet.exists():
        raise FileNotFoundError(f"no such samplesheet: {sheet}")
    with sheet.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter=_delimiter(sheet))
        try:
            header = next(reader)
        except StopIteration as error:
            raise SourceError(f"{sheet} is empty") from error
        columns = {key: _column_index(header, aliases) for key, aliases in _COLUMN_ALIASES.items()}
        missing = [key for key in ("sample", "r1") if columns[key] is None]
        if missing:
            raise SourceError(
                f"{sheet}: missing column(s) {', '.join(missing)}; recognised headers include "
                "sample/sample_id, r1/read1, r2/read2, study"
            )
        rows = [
            (line, row)
            for line, row in enumerate(reader, start=2)
            if any(cell.strip() for cell in row)
        ]

    directory = sheet.parent
    samples: list[Sample] = []
    runs: list[Run] = []
    files: dict[str, tuple[Path, ...]] = {}
    capped: set[str] = set()
    study_accession = study_accession_from(sheet.stem)

    for line, row in rows:
        accession = _cell(row, columns, "sample")
        if not accession:
            raise SourceError(f"{sheet}: line {line} has no sample id")
        mates = [
            (directory / _cell(row, columns, key)).resolve()
            for key in ("r1", "r2")
            if _cell(row, columns, key)
        ]
        for mate in mates:
            if not mate.is_file():
                raise SourceError(f"{sheet}: line {line} points at a missing file: {mate}")
        layout = LibraryLayout.PAIRED if len(mates) > 1 else LibraryLayout.SINGLE
        count, hit_cap = _count_reads(mates[0], read_cap)
        if hit_cap:
            capped.add(accession)
        if _cell(row, columns, "study"):
            study_accession = _cell(row, columns, "study")
        samples.append(Sample(accession=accession, study_accession=study_accession))
        runs.append(
            Run(
                accession=accession,
                sample_accession=accession,
                layout=layout,
                read_count=count,
                urls=[str(mate) for mate in mates],
            )
        )
        files[accession] = tuple(mates)

    if not samples:
        raise SourceError(f"{sheet}: no samples found")
    study = Study(
        accession=study_accession,
        source=DataSource.LOCAL,
        title=f"local reads from {sheet.name}",
        sample_count=len(samples),
    )
    return LocalBundle(
        study=study, samples=tuple(samples), runs=tuple(runs), files=files, capped=frozenset(capped)
    )


def discover(
    path: str | Path,
    *,
    pattern: str = DEFAULT_PATTERN,
    read_cap: int = DEFAULT_READ_CAP,
    study_accession: str | None = None,
) -> LocalBundle:
    """Find runs under a directory, or read a samplesheet when given a file.

    `study_accession` names the study when the directory does not (a downloaded reads dir
    is `reads/`, not the accession); without it the directory name is used.
    """
    root = Path(path)
    if root.is_file() and root.suffix.lower() in SAMPLESHEET_SUFFIXES:
        return read_samplesheet(root, read_cap=read_cap)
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

    study_accession = study_accession or study_accession_from(directory.name)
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
