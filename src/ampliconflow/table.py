"""Feature tables: the product of the P1.5 path (docs/engines-plan.md, DESIGN section 19).

vsearch writes a read-to-feature mapping (a `.uc` file) and, given a reference, taxonomy
(``--sintax --tabbedout``). Parsing those is pure and fixture-testable. Assembling a
features x samples count table and writing it as parquet+zstd (through
``storage.formats.write_table``) is the table stage's job.

Only summaries survive: the legacy tree kept multi-GB ``.uc`` files (11 GB on LUCAS),
while here the count table is the artifact and the mapping is intermediate. Every table
records the engine and reference that produced it, because an assignment only means
something against a named reference.
"""

from __future__ import annotations

import re

from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import dnaio

from .storage import formats

# The sintax rank letters mapped to readable column names.
SINTAX_RANKS: dict[str, str] = {
    "d": "domain",
    "p": "phylum",
    "c": "class",
    "o": "order",
    "f": "family",
    "g": "genus",
    "s": "species",
}


def feature_id(label: str) -> str:
    """The stable feature id from a vsearch label or FASTA header.

    vsearch appends abundance annotations (``;size=123``). The id is the first
    whitespace-delimited token with any trailing ``;``-annotation stripped, so the
    centroid header and the ``.uc`` target label normalise to the same string.
    """
    tokens = label.split()
    token = tokens[0] if tokens else label
    return token.split(";")[0]


@dataclass(frozen=True)
class Feature:
    """One feature: its id and representative sequence."""

    id: str
    sequence: str


def read_features(path: str | Path) -> list[Feature]:
    """Representative sequences from a (optionally gzipped) FASTA, in file order."""
    features: list[Feature] = []
    seen: set[str] = set()
    with dnaio.open(str(path)) as reader:
        for record in reader:
            fid = feature_id(record.name)
            if fid in seen:
                continue
            seen.add(fid)
            features.append(Feature(id=fid, sequence=record.sequence))
    return features


# The vsearch `.uc` column layout, 0-based: 0 type, 1 cluster, 2 length, 3 identity,
# 4 strand, 5 qlo, 6 tlo, 7 alignment, 8 query label, 9 target label. On an `H` line the
# target is the feature. Reading column 2 (as this function once did) keys the counts by a
# number, so every later lookup against a feature id misses and the table comes out empty.
UC_TARGET_COLUMN = 9


def parse_uc(path: str | Path) -> dict[str, int]:
    """Count target features among the hit (``H``) records of a vsearch ``.uc`` file.

    Only ``H`` records count; ``N`` (no hit) and the ``S``/``C`` records are ignored.
    """
    counts: Counter[str] = Counter()
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("H"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= UC_TARGET_COLUMN:
                continue
            counts[feature_id(fields[UC_TARGET_COLUMN])] += 1
    return dict(counts)


def parse_sintax(path: str | Path) -> dict[str, str]:
    """Feature id -> taxonomy string from a vsearch ``--tabbedout`` file."""
    taxonomy: dict[str, str] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            taxonomy[feature_id(fields[0])] = fields[1].strip()
    return taxonomy


CONFIDENCE_RE = re.compile(r"([^(),]+?)\(([0-9.]+)\)\s*$")


def split_confidence(assignment: str) -> dict[str, float]:
    """The per-rank bootstrap values in a sintax assignment (`d:Bacteria(1.00),p:...(0.93)`)."""
    scores: dict[str, float] = {}
    for part in assignment.split(","):
        prefix, _, name = part.partition(":")
        # SINTAX_RANKS maps the letter to the rank name; SINTAX_LETTERS is its inverse.
        rank = SINTAX_RANKS.get(prefix.strip().lower())
        if rank is None:
            continue
        match = CONFIDENCE_RE.search(name.strip())
        if match:
            try:
                scores[rank] = float(match.group(2))
            except ValueError:
                continue
    return scores


def parse_sintax_confidences(path: str | Path) -> dict[str, dict[str, float]]:
    """Feature id -> rank -> bootstrap, from the same `--tabbedout` column as the taxonomy.

    vsearch writes both in column 2 (`d:Bacteria(1.00),p:Actinobacteria(0.93),...`). The
    pipeline used to strip the numbers and keep the names; the numbers are what let a consumer
    filter a weak assignment, and they are already on disk.
    """
    confidences: dict[str, dict[str, float]] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            scores = split_confidence(fields[1])
            if scores:
                confidences[feature_id(fields[0])] = scores
    return confidences


# The name each sintax rank letter carries, inverted for the QIIME-style prefixes.
SINTAX_LETTERS: dict[str, str] = {name: letter for letter, name in SINTAX_RANKS.items()}
QIIME_RANKS: dict[str, str] = {
    "d": "domain",
    "k": "domain",
    "p": "phylum",
    "c": "class",
    "o": "order",
    "f": "family",
    "g": "genus",
    "s": "species",
}


def qiime_taxonomy(text: str) -> str:
    """A ``d__Bacteria; p__Chloroflexi`` taxonomy string as sintax (``d:Bacteria,p:Chloroflexi``).

    Empty levels and ``Unassigned`` are dropped; a label the reference does carry (even
    ``uncultured``) is kept as it stands, because it is what the file says.
    This is how a legacy workflow_16s h5ad's ``Taxon`` column becomes a taxonomy the rest
    of the pipeline can split.
    """
    parts: list[str] = []
    for chunk in (text or "").split(";"):
        chunk = chunk.strip()
        if not chunk or chunk.lower() == "unassigned":
            continue
        prefix, separator, name = chunk.partition("__")
        rank = QIIME_RANKS.get(prefix.strip().lower())
        clean = name.strip() if separator else chunk
        if rank is None or not clean or clean.lower() in ("unassigned", "none"):
            continue
        parts.append(f"{SINTAX_LETTERS[rank]}:{clean}")
    return ",".join(parts)


def strip_confidence(name: str) -> str:
    """Drop the sintax bootstrap suffix: vsearch writes ``Bacteria(0.93)``."""
    name = name.strip()
    if name.endswith(")") and "(" in name:
        name = name[: name.rindex("(")].strip()
    return name


def split_taxonomy(assignment: str) -> dict[str, str | None]:
    """Split a sintax assignment (``d:Bacteria,p:...``) into ranked names."""
    ranks: dict[str, str | None] = {name: None for name in SINTAX_RANKS.values()}
    for part in assignment.split(","):
        prefix, _, name = part.partition(":")
        rank = SINTAX_RANKS.get(prefix.strip().lower())
        clean = strip_confidence(name)
        if rank is not None and clean:
            ranks[rank] = clean
    return ranks


@dataclass
class FeatureTable:
    """A features x samples count table, with sequences and taxonomy to match."""

    features: list[Feature]
    samples: list[str]
    counts: dict[str, dict[str, int]] = field(default_factory=dict)
    taxonomy: dict[str, str] = field(default_factory=dict)
    # Per-rank SINTAX bootstrap, feature -> rank -> confidence, when the assignment carried it.
    taxonomy_confidence: dict[str, dict[str, float]] = field(default_factory=dict)

    @property
    def total_reads(self) -> int:
        return sum(sum(per_sample.values()) for per_sample in self.counts.values())

    def count(self, sample: str, fid: str) -> int:
        return self.counts.get(sample, {}).get(fid, 0)


def build_table(
    features: list[Feature],
    per_sample_hits: dict[str, dict[str, int]],
    taxonomy: dict[str, str] | None = None,
    taxonomy_confidence: dict[str, dict[str, float]] | None = None,
) -> FeatureTable:
    """Assemble a table from ordered features and per-sample feature counts."""
    samples = sorted(per_sample_hits)
    counts = {sample: dict(per_sample_hits[sample]) for sample in samples}
    return FeatureTable(
        features=sorted(features, key=lambda feature: feature.id),
        samples=samples,
        counts=counts,
        taxonomy=dict(taxonomy or {}),
        taxonomy_confidence={k: dict(v) for k, v in (taxonomy_confidence or {}).items()},
    )


def count_columns(table: FeatureTable) -> dict[str, list]:
    """The wide count table: one row per feature, one column per sample."""
    columns: dict[str, list] = {
        "feature_id": [feature.id for feature in table.features],
        "sequence": [feature.sequence for feature in table.features],
        "taxonomy": [table.taxonomy.get(feature.id) for feature in table.features],
    }
    for sample in table.samples:
        counts = table.counts.get(sample, {})
        columns[sample] = [counts.get(feature.id, 0) for feature in table.features]
    return columns


def taxonomy_columns(table: FeatureTable) -> dict[str, list]:
    """The taxonomy table: one row per feature, one column per rank."""
    columns: dict[str, list] = {"feature_id": [feature.id for feature in table.features]}
    for name in SINTAX_RANKS.values():
        columns[name] = [
            split_taxonomy(table.taxonomy.get(feature.id, ""))[name] for feature in table.features
        ]
    columns["assignment"] = [table.taxonomy.get(feature.id) for feature in table.features]
    if table.taxonomy_confidence:
        for name in SINTAX_RANKS.values():
            columns[f"{name}_confidence"] = [
                (table.taxonomy_confidence.get(feature.id) or {}).get(name)
                for feature in table.features
            ]
    return columns


def read_dada2_seqtab(path: str | Path) -> dict[str, dict[str, int]]:
    """DADA2's `seqtab.tsv` (features x samples) to per-sample feature counts.

    `write.table(..., col.names=NA)` writes a header whose first field is empty, then the
    sample names, and one row per ASV with its id in the first column.
    """
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines:
        return {}
    header = lines[0].split("\t")
    samples = [name for name in header[1:] if name]
    out: dict[str, dict[str, int]] = {sample: {} for sample in samples}
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) < 2 or not parts[0]:
            continue
        fid = feature_id(parts[0])
        for sample, value in zip(samples, parts[1:], strict=False):
            if value in ("", "NA"):
                continue
            count = int(float(value))
            if count:
                out[sample][fid] = count
    return out


def write_count_table(path: str | Path, table: FeatureTable) -> Path:
    """Write the count table as parquet+zstd (the canonical store)."""
    return formats.write_table(path, count_columns(table))


def write_taxonomy_table(path: str | Path, table: FeatureTable) -> Path:
    """Write the taxonomy assignments as parquet, one row per feature."""
    return formats.write_table(path, taxonomy_columns(table))


def read_count_table(path: str | Path) -> FeatureTable:
    """Read a count table back (used to resume a finished run without the mapping)."""
    source = Path(path)
    data = (
        formats.read_table(source)
        if source.name.endswith(".parquet")
        else formats.read_delimited(source)
    )
    ids = list(data["feature_id"])
    sequences = list(data.get("sequence", [""] * len(ids)))
    meta = {"feature_id", "sequence", "taxonomy"}
    samples = sorted(key for key in data if key not in meta)
    taxonomy = {
        fid: assignment
        for fid, assignment in zip(ids, data.get("taxonomy", [None] * len(ids)), strict=True)
        if assignment
    }
    counts = {
        sample: {
            fid: int(value)
            for fid, value in zip(ids, data[sample], strict=True)
            if value not in ("", None)
        }
        for sample in samples
    }
    features = [
        Feature(id=fid, sequence=sequence) for fid, sequence in zip(ids, sequences, strict=True)
    ]
    return FeatureTable(features=features, samples=samples, counts=counts, taxonomy=taxonomy)
