"""Core data model. Everything downstream speaks these types."""

from __future__ import annotations

from datetime import date, datetime
from enum import Enum
from typing import Any

from pydantic import BaseModel, Field


class DataSource(str, Enum):
    LOCAL = "local"
    ENA = "ena"
    SRA = "sra"


class GeoSource(str, Enum):
    METADATA = "metadata"
    PUBLICATION = "publication"
    NONE = "none"


class TargetGene(str, Enum):
    RRNA_16S = "16S"
    RRNA_18S = "18S"
    ITS = "ITS"
    RRNA_23S = "23S"
    COI = "COI"


class LibraryLayout(str, Enum):
    SINGLE = "single"
    PAIRED = "paired"


class Sample(BaseModel):
    accession: str
    study_accession: str
    source: DataSource | None = None  # which archive the sample came from
    latitude: float | None = None
    longitude: float | None = None
    geo_source: GeoSource = GeoSource.NONE
    environment: str | None = None
    attributes: dict[str, str] = Field(default_factory=dict)


class Run(BaseModel):
    accession: str
    sample_accession: str
    source: DataSource | None = None  # which archive the run came from
    layout: LibraryLayout = LibraryLayout.SINGLE
    read_count: int | None = None
    urls: list[str] = Field(default_factory=list)
    checksums: list[str] = Field(default_factory=list)
    # The archive's declared library strategy (AMPLICON, WGS, RNA-Seq, ...). It is what tells
    # an amplicon run from a metagenomic one before the download; `None` means the archive did
    # not say, which is not the same as "not amplicon" and is never dropped on this axis.
    library_strategy: str | None = None
    # The run's own descriptive text (design description, titles, aliases). It is where a
    # mixed-marker submission says so: 12 chitinase runs beside 14 16S ones are all
    # AMPLICON, and only the text separates them before the download (qc/marker.py).
    description: str | None = None


class Study(BaseModel):
    accession: str
    source: DataSource
    bioproject: str | None = None  # the shared key across archives (PRJEB/PRJNA)
    title: str | None = None
    platform: str | None = None
    publication_ids: list[str] = Field(default_factory=list)
    sample_count: int = 0


class QcVerdict(BaseModel):
    run_accession: str
    target_gene: TargetGene | None = None
    primers: list[str] = Field(default_factory=list)
    subfragment: str | None = None
    subfragment_confidence: float | None = None
    # Where the region came from: "declared" when the metadata or the paper states it,
    # "inferred" when the span alignment guessed it. Only a declared region may split a study
    # on its own; an inferred one has to earn the split with a balanced group.
    subfragment_source: str | None = None
    platform: str | None = None
    chemistry: str | None = None
    # Where `chemistry` came from: `archive_metadata` (the declared instrument model decides)
    # or `detected_from_reads` (a base-composition fingerprint, which is weaker evidence and
    # must not split a study into methods of its own; see qc/cohorts.py).
    chemistry_source: str | None = None
    confidence: float = 0.0
    passed: bool = False
    evidence: list[str] = Field(default_factory=list)


class FeatureTable(BaseModel):
    """The feature table a run produced (docs/engines-plan.md)."""

    engine: str
    engine_version: str | None = None
    mode: str = "asv"
    identity: float = 0.97
    min_feature_size: int = 8
    reference: str | None = None
    reference_sha256: str | None = None
    reference_size_bytes: int | None = None
    read_source: str | None = None
    sintax_cutoff: float | None = None
    # Per-rank SINTAX bootstrap, feature -> rank -> confidence. Kept rather than dropped:
    # vsearch writes it in the same tabbedout column the taxonomy comes from, and a consumer
    # should be able to apply its own cutoff instead of accepting ours.
    taxonomy_confidence: dict[str, dict[str, float]] = Field(default_factory=dict)
    features: int = 0
    samples: int = 0
    reads_mapped: int = 0
    chimeras: int | None = None
    chimera_rate: float | None = None
    chimera_method: str | None = None
    artifacts: dict[str, str] = Field(default_factory=dict)


class SelectionSet(BaseModel):
    query: dict = Field(default_factory=dict)
    created_at: date
    studies: list[Study] = Field(default_factory=list)
    samples: list[Sample] = Field(default_factory=list)
    verdicts: list[QcVerdict] = Field(default_factory=list)


class RunManifest(BaseModel):
    study_accession: str
    dataset_id: str | None = None  # the release name; defaults to the study accession
    producer: str | None = None  # who processed the data, when not this pipeline
    stages: list[str] = Field(default_factory=list)
    artifacts: dict[str, str] = Field(default_factory=dict)
    tool_versions: dict[str, str] = Field(default_factory=dict)
    exit_status: int = 0
    created_at: datetime | None = None
    per_run: dict[str, str] = Field(default_factory=dict)
    # The file each run's reads were taken from for the feature stages (accession -> path).
    # Recorded per run because "mixed" at the study level cannot answer which runs were
    # trimmed, which is exactly the question a batch column raises later.
    read_inputs: dict[str, str] = Field(default_factory=dict)
    verdicts: dict[str, QcVerdict] = Field(default_factory=dict)
    counts: dict[str, int] = Field(default_factory=dict)
    thresholds: dict[str, float] = Field(default_factory=dict)
    cohorts: list[str] = Field(default_factory=list)
    notes: list[str] = Field(default_factory=list)
    # Runs the identity check called not_16S, dropped before the feature stages (accession ->
    # reason). Their QC reports stay on disk as the evidence; their data is not released.
    excluded_runs: dict[str, str] = Field(default_factory=dict)
    feature_table: FeatureTable | None = None
    # When a study mixes methods, one feature table per method group (label -> the counts
    # path), because runs in different groups must not share ASVs. Empty when not mixed.
    group_tables: dict[str, str] = Field(default_factory=dict)
    # Every processing variable is a batch effect (primers, engine, reference, thresholds,
    # read source). This block records them once, so a downstream meta-analysis can attribute
    # a difference to the pipeline rather than to biology.
    processing: dict[str, Any] = Field(default_factory=dict)
