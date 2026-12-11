"""The P1.5 feature stages: denoise -> cluster -> taxonomy -> table (docs/engines-plan.md).

These turn trimmed reads (one file per sample) into a feature table through an engine. No
engine is imported by `core`: the stage picks the backend by name, requires it, and records
its version in the manifest. Every stage is skipped when its artifact already exists, and a
finished run resumes from the count table, so repeated calls do not repeat work.

Intermediates (the per-sample uniques and the ``.uc`` mapping) are deleted at stage end
unless ``keep_intermediates`` is set (DESIGN section 19). The kept artifacts are the pooled
features FASTA, the count table, and - when a reference is given - the taxonomy table.
"""

from __future__ import annotations

import shutil
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import dnaio

from . import engines, table, tree
from .engines.dada2 import Dada2
from .engines.vsearch import Vsearch
from .errors import EngineError, EngineNotAvailable
from .refs import taxonomy as taxonomy_refs
from .storage import formats

DENOISE_DIR = "denoise"
CLUSTER_DIR = "cluster"
TAXONOMY_DIR = "taxonomy"
TABLE_DIR = "table"
STATE_NAME = "features_state.json"

# The table suffix per requested format. CSV/TSV are explicit exports, so they gzip.
TABLE_SUFFIX = {"parquet": ".parquet", "csv": ".csv.gz", "tsv": ".tsv.gz"}

# The stage order, and the name each contributes to the manifest.
STAGES = ("denoise", "cluster", "taxonomy", "table")


@dataclass
class FeatureRun:
    """What a feature run produced, for the manifest."""

    engine: str
    mode: str
    identity: float
    min_feature_size: int
    engine_version: str | None
    reference: str | None
    reference_sha256: str | None = None
    reference_size_bytes: int | None = None
    read_source: str | None = None
    sintax_cutoff: float = 0.80
    stages: list[str] = field(default_factory=list)
    features: int = 0
    samples: int = 0
    reads_mapped: int = 0
    chimeras: int | None = None
    chimera_rate: float | None = None
    chimera_method: str | None = None
    # The alignment and phylogeny that travel with the table, and why they are absent when
    # they are (mafft or fasttree not installed, or a tree that failed).
    taxonomy_confidence: dict[str, dict[str, float]] = field(default_factory=dict)
    # Columns the engine named something we could not map, matched by position instead.
    sample_names_unmapped: int = 0
    alignment: str | None = None
    tree: str | None = None
    tree_method: str | None = None
    tree_versions: dict[str, str | None] = field(default_factory=dict)
    tree_skipped: str | None = None
    artifacts: dict[str, str] = field(default_factory=dict)

    def to_json(self) -> dict:
        return {
            "engine": self.engine,
            "engine_version": self.engine_version,
            "mode": self.mode,
            "identity": self.identity,
            "min_feature_size": self.min_feature_size,
            "reference": self.reference,
            "reference_sha256": self.reference_sha256,
            "reference_size_bytes": self.reference_size_bytes,
            "read_source": self.read_source,
            "sintax_cutoff": self.sintax_cutoff,
            "features": self.features,
            "samples": self.samples,
            "reads_mapped": self.reads_mapped,
            "chimeras": self.chimeras,
            "chimera_rate": self.chimera_rate,
            "chimera_method": self.chimera_method,
            "taxonomy_confidence": {k: dict(v) for k, v in self.taxonomy_confidence.items()},
            "sample_names_unmapped": self.sample_names_unmapped,
            "alignment": self.alignment,
            "tree": self.tree,
            "tree_method": self.tree_method,
            "tree_versions": dict(self.tree_versions),
            "tree_skipped": self.tree_skipped,
            "artifacts": self.artifacts,
        }


def _backend(engine: str, *, runner: engines.Runner | None, finder, threads: int) -> Vsearch:
    if engine != "vsearch":
        raise EngineNotAvailable(
            f"engine '{engine}' has no feature backend yet; only 'vsearch' is wired"
        )
    engines.require("vsearch", finder=finder)
    return Vsearch(runner=runner, threads=threads)


def _write_fasta(source: str | Path, dest: Path) -> None:
    """Convert a (gzipped) FASTQ to FASTA. vsearch dereplication wants FASTA, not FASTQ."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dnaio.open(str(source)) as reader, open(dest, "w", encoding="utf-8") as out:
        for record in reader:
            out.write(f">{record.name}\n{record.sequence}\n")


def _concat(paths: list[Path], dest: Path) -> None:
    with open(dest, "wb") as out:
        for path in paths:
            with open(path, "rb") as handle:
                shutil.copyfileobj(handle, out)


def _cleanup(paths: list[Path]) -> None:
    for path in paths:
        Path(path).unlink(missing_ok=True)


def _count_fasta(path: Path) -> int:
    """Records in a FASTA file, or 0 when it does not exist (a resume, an empty result)."""
    if not path.exists():
        return 0
    try:
        return len(table.read_features(path))
    except Exception:
        return 0


def _chimera_stats(run: FeatureRun, cluster_dir: Path) -> None:
    """Read the chimera and non-chimera counts from files, for a resumed run."""
    chimeras = _count_fasta(cluster_dir / "features.chimeras.fa")
    kept = _count_fasta(cluster_dir / "features.nonchimera.fa")
    total = chimeras + kept
    run.chimeras = chimeras if total else None
    run.chimera_rate = (chimeras / total) if total else None


def _restore_sample_names(
    per_sample: Mapping[str, dict[str, int]], samples: Mapping[str, object]
) -> tuple[dict[str, dict[str, int]], int]:
    """The DADA2 table's columns are the filtered file names; name them by sample again.

    The denoise script filters each input to `<sample>.filt.fastq.gz` and dereplicates
    those, so `seqtab.tsv` comes back with the file names as its samples. Taken as they
    are, every per-run join in the release misses: measured on the acceptance run,
    `runs.parquet` carried `ERR16746767.filt.fastq.gz` as the accession, `region` and
    `identity` were null, and the release quality gate refused the release at
    `qc_pass_rate 0/2`. The sample keys are known here, so the names are mapped back.
    """
    known = {f"{sample}.filt": sample for sample in samples}
    ordered = list(samples)
    renamed: dict[str, dict[str, int]] = {}
    unmapped = 0
    for position, (name, counts) in enumerate(per_sample.items()):
        stem = Path(name).name
        if stem.endswith(".gz"):
            stem = stem[: -len(".gz")]
        if stem.endswith((".fastq", ".fq")):
            stem = stem.rsplit(".", 1)[0]
        sample = known.get(stem)
        if sample is None:
            # A name we cannot map must not break every join in the release: measured on thar,
            # the engine returned a column called "V1" (it invented names for an unnamed input
            # vector) and the release could not match a single run, refusing at qc_pass_rate
            # 0/1. The manifest order is known here and the table's columns come back in it, so
            # the position is the fallback, and the caller records how often it was needed.
            sample = ordered[position] if position < len(ordered) else name
            unmapped += 1
        renamed[sample] = counts
    return renamed, unmapped


def _tree_stage(
    run: FeatureRun,
    features_path: Path,
    out_dir: Path,
    *,
    do_tree: bool,
    runner: engines.Runner | None,
    finder,
    threads: int,
    force: bool,
) -> None:
    """Align the features and build the tree, or record why that did not happen.

    A missing aligner is not a failed study: the table is the product, and a run without a
    tree still releases. It says so in `tree_skipped`, so the absence is visible rather than
    silent.
    """
    if not do_tree:
        run.tree_skipped = "tree not requested"
        return
    try:
        result = tree.build_tree(
            features_path,
            out_dir / tree.TREE_DIR,
            runner=runner,
            finder=finder,
            threads=threads,
            force=force,
        )
    except EngineError as error:
        run.tree_skipped = f"tree failed: {error}"
        return
    if result is None:
        run.tree_skipped = f"{tree.ALIGNER} and {tree.BUILDER} are not installed"
        return
    run.alignment = result.alignment
    run.tree = result.tree
    run.tree_method = result.method
    run.tree_versions = dict(result.versions)
    run.stages.append("tree")


def _params(mode: str, identity: float, min_feature_size: int, reference: str | None) -> dict:
    return {
        "mode": mode,
        "identity": identity,
        "min_feature_size": min_feature_size,
        "reference": reference,
    }


def _resume(out_dir: Path, params: dict, counts_path: Path) -> dict | None:
    """The saved state when it matches this run's parameters, else None."""
    state_path = out_dir / STATE_NAME
    if not counts_path.exists() or not state_path.exists():
        return None
    try:
        state = __import__("json").loads(state_path.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        return None
    if state.get("params") != params:
        return None
    return state


def run_feature_stages(
    samples: Mapping[str, str | Path],
    out: str | Path,
    *,
    engine: str = "vsearch",
    taxonomy_ref: str | Path | None = None,
    mode: str = "asv",
    identity: float = 0.97,
    min_feature_size: int = 8,
    sintax_cutoff: float = 0.80,
    table_format: str = "parquet",
    keep_intermediates: bool = False,
    force: bool = False,
    runner: engines.Runner | None = None,
    finder=engines.which,
    threads: int = 2,
    filters: Mapping[str, Any] | None = None,
    with_tree: bool = True,
) -> FeatureRun:
    """Run the four stages over per-sample reads and write a feature table.

    `samples` maps a run accession to its (trimmed or merged) reads. A run resumes from
    the count table when it exists and the parameters match, unless `force` is set.
    `filters` maps a run to its `qc.filters.FilterChoice` (or an equivalent object), which
    the DADA2 stage passes to `filterAndTrim` per sample.
    """
    if mode not in ("asv", "otu"):
        raise EngineError(f"unknown table mode: {mode!r} (expected 'asv' or 'otu')")
    if table_format not in TABLE_SUFFIX:
        raise EngineError(
            f"unknown table format: {table_format!r} (expected ', '.join(TABLE_SUFFIX))"
        )
    out_dir = Path(out)
    reference = str(taxonomy_ref) if taxonomy_ref is not None else None
    if engine == "dada2":
        return _run_dada2(
            samples,
            out_dir,
            filters=filters,
            mode=mode,
            identity=identity,
            min_feature_size=min_feature_size,
            reference=reference,
            sintax_cutoff=sintax_cutoff,
            table_format=table_format,
            keep_intermediates=keep_intermediates,
            force=force,
            runner=runner,
            finder=finder,
            threads=threads,
            do_tree=with_tree,
        )
    backend = _backend(engine, runner=runner, finder=finder, threads=threads)
    version = engines.version("vsearch", runner=runner, finder=finder)
    run = FeatureRun(
        engine=engine,
        mode=mode,
        identity=identity,
        min_feature_size=min_feature_size,
        engine_version=version,
        reference=reference,
        sintax_cutoff=sintax_cutoff,
    )
    params = _params(mode, identity, min_feature_size, reference)

    denoise_dir = out_dir / DENOISE_DIR
    cluster_dir = out_dir / CLUSTER_DIR
    taxonomy_dir = out_dir / TAXONOMY_DIR
    table_dir = out_dir / TABLE_DIR
    suffix = TABLE_SUFFIX[table_format]
    counts_path = table_dir / f"counts{suffix}"
    taxonomy_path = table_dir / f"taxonomy{suffix}"
    features_path = cluster_dir / "features.fa"

    if not force:
        state = _resume(out_dir, params, counts_path)
        if state is not None:
            feature_table = table.read_count_table(counts_path)
            run.stages = list(state.get("stages", STAGES))
            _chimera_stats(run, cluster_dir)
            _summarise(run, feature_table, features_path, counts_path, taxonomy_path, reference)
            return run

    # 1. denoise: convert to FASTA, then dereplicate each sample to uniques.
    fastas: dict[str, Path] = {}
    uniques: dict[str, Path] = {}
    for accession, reads in samples.items():
        fasta_path = denoise_dir / f"{accession}.fasta"
        dest = denoise_dir / f"{accession}.uniques.fa"
        fastas[accession] = fasta_path
        uniques[accession] = dest
        if force or not fasta_path.exists():
            _write_fasta(reads, fasta_path)
        if force or not dest.exists():
            backend.dereplicate(fasta_path, dest)
    run.stages.append("denoise")

    # 2. cluster: pool the uniques and cluster to features (UNOISE3 or identity), then
    # remove chimeras. Chimeras are PCR artifacts that inflate richness, so every feature
    # set is filtered before it is mapped or labelled (QC-1); the rate is recorded.
    if force or not features_path.exists():
        cluster_dir.mkdir(parents=True, exist_ok=True)
        pooled = cluster_dir / "pooled.uniques.fa"
        _concat(list(uniques.values()), pooled)
        if mode == "asv":
            backend.unoise(pooled, features_path, min_size=min_feature_size)
        else:
            backend.cluster(pooled, features_path, identity=identity)
    nonchimera_path = cluster_dir / "features.nonchimera.fa"
    chimera_path = cluster_dir / "features.chimeras.fa"
    if force or not nonchimera_path.exists():
        if mode == "otu" and reference is not None:
            backend.uchime_ref(features_path, Path(reference), nonchimera_path, chimera_path)
            run.chimera_method = "uchime_ref"
        else:
            backend.uchime_denovo(features_path, nonchimera_path, chimera_path)
            run.chimera_method = "uchime3_denovo"
    features_path = nonchimera_path
    _chimera_stats(run, cluster_dir)
    run.stages.append("cluster")
    features = table.read_features(features_path)

    # 3. taxonomy: against a named reference (P1.4 supplies it; skipped without one).
    taxonomy: dict[str, str] = {}
    taxonomy_confidence: dict[str, dict[str, float]] = {}
    tax_path = taxonomy_dir / "features.tax.tsv"
    taxonomy_ran = False
    if reference is not None:
        if force or not tax_path.exists():
            taxonomy_ran = True
            taxonomy_dir.mkdir(parents=True, exist_ok=True)
            backend.taxonomy(features_path, Path(reference), tax_path, cutoff=sintax_cutoff)
        taxonomy = table.parse_sintax(tax_path)
        # The same column carries the per-rank bootstrap; keep it, so a consumer can apply its
        # own cutoff instead of accepting ours (the legacy kept it too).
        taxonomy_confidence = table.parse_sintax_confidences(tax_path)
        run.stages.append("taxonomy")

    # 4. table: map each sample's reads to the features, then write the count table.
    per_sample: dict[str, dict[str, int]] = {}
    uc_paths: list[Path] = []
    for accession in samples:
        uc_path = denoise_dir / f"{accession}.map.uc"
        uc_paths.append(uc_path)
        if force or not uc_path.exists():
            backend.map_reads(fastas[accession], features_path, uc_path, identity=identity)
        per_sample[accession] = table.parse_uc(uc_path)
    feature_table = table.build_table(features, per_sample, taxonomy, taxonomy_confidence)
    # A taxonomy rerun must rewrite the table beside the counts. Gating both on the counts
    # alone meant a corrected reference changed the TSV and left the released taxonomy table
    # untouched, which is how an empty taxonomy survived a rerun.
    if force or not counts_path.exists() or taxonomy_ran:
        table_dir.mkdir(parents=True, exist_ok=True)
        if table_format == "parquet":
            table.write_count_table(counts_path, feature_table)
            table.write_taxonomy_table(taxonomy_path, feature_table)
        else:
            formats.write_delimited(counts_path, table.count_columns(feature_table))
            formats.write_delimited(taxonomy_path, table.taxonomy_columns(feature_table))
    run.stages.append("table")

    _summarise(run, feature_table, features_path, counts_path, taxonomy_path, reference)
    _tree_stage(
        run,
        features_path,
        out_dir,
        do_tree=with_tree,
        runner=runner,
        finder=finder,
        threads=threads,
        force=force,
    )
    if not keep_intermediates:
        _cleanup(
            [*fastas.values(), *uniques.values(), *uc_paths, cluster_dir / "pooled.uniques.fa"]
        )
    _write_state(out_dir, params, run.stages)
    return run


def _run_dada2(
    samples: Mapping[str, str | Path],
    out_dir: Path,
    *,
    filters: Mapping[str, Any] | None = None,
    do_tree: bool = True,
    mode: str,
    identity: float,
    min_feature_size: int,
    reference: str | None,
    sintax_cutoff: float,
    table_format: str,
    keep_intermediates: bool,
    force: bool,
    runner: engines.Runner | None,
    finder,
    threads: int,
) -> FeatureRun:
    """The DADA2 ASV path: one container makes the ASVs and the table (docs/dada2-plan.md).

    DADA2 owns denoise -> table, so this path has no per-sample map-back. Taxonomy
    reuses the vsearch sintax step over the ASV FASTA. It resumes from the count table
    like the vsearch path.
    """
    Dada2.require(finder=finder)
    backend = Dada2(runner=runner, threads=threads)
    denoise_dir = out_dir / DENOISE_DIR
    cluster_dir = out_dir / CLUSTER_DIR
    taxonomy_dir = out_dir / TAXONOMY_DIR
    table_dir = out_dir / TABLE_DIR
    suffix = TABLE_SUFFIX[table_format]
    counts_path = table_dir / f"counts{suffix}"
    taxonomy_path = table_dir / f"taxonomy{suffix}"
    features_path = cluster_dir / "features.fa"
    seqtab_path = denoise_dir / "seqtab.tsv"
    asvs_path = denoise_dir / "asvs.fa"

    run = FeatureRun(
        engine="dada2",
        mode=mode,
        identity=identity,
        min_feature_size=min_feature_size,
        engine_version=backend.version(),
        reference=reference,
        sintax_cutoff=sintax_cutoff,
    )
    params = _params(mode, identity, min_feature_size, reference)

    if not force:
        state = _resume(out_dir, params, counts_path)
        if state is not None:
            feature_table = table.read_count_table(counts_path)
            run.stages = list(state.get("stages", STAGES))
            _summarise(run, feature_table, features_path, counts_path, taxonomy_path, reference)
            return run

    if force or not seqtab_path.exists():
        denoise_dir.mkdir(parents=True, exist_ok=True)
        manifest = denoise_dir / "samples.tsv"
        # Columns: sample, reads, truncLen, maxEE, truncQ, minLen. The engine reads the last
        # four per sample, so one run's short low-quality tail cannot set another's length.
        rows = []
        for accession, path in samples.items():
            choice = (filters or {}).get(accession)
            rows.append(
                "\t".join(
                    [
                        str(accession),
                        str(Path(path)),
                        str(getattr(choice, "trunc_len", 0)),
                        str(getattr(choice, "max_ee", 2.0)),
                        str(getattr(choice, "trunc_q", 2)),
                        str(getattr(choice, "min_len", 20)),
                    ]
                )
            )
        manifest.write_text("".join(row + "\n" for row in rows), encoding="utf-8")
        backend.denoise(manifest, denoise_dir)
    run.stages.append("denoise")

    cluster_dir.mkdir(parents=True, exist_ok=True)
    if force or not features_path.exists():
        shutil.copyfile(asvs_path, features_path)
    run.stages.append("cluster")
    features = table.read_features(features_path)

    taxonomy: dict[str, str] = {}
    taxonomy_confidence: dict[str, dict[str, float]] = {}
    tax_path = taxonomy_dir / "features.tax.tsv"
    taxonomy_ran = False
    if reference is not None:
        if force or not tax_path.exists():
            taxonomy_ran = True
            taxonomy_dir.mkdir(parents=True, exist_ok=True)
            Vsearch(runner=runner, threads=threads).taxonomy(
                features_path, Path(reference), tax_path, cutoff=sintax_cutoff
            )
        taxonomy = table.parse_sintax(tax_path)
        # The same column carries the per-rank bootstrap; keep it, so a consumer can apply its
        # own cutoff instead of accepting ours (the legacy kept it too).
        taxonomy_confidence = table.parse_sintax_confidences(tax_path)
        run.stages.append("taxonomy")

    # DADA2 removes chimeras inside the engine (removeBimeraDenovo), so there is no
    # separate rate; record that it happened so the step is never silently absent.
    run.chimera_method = "removeBimeraDenovo"
    per_sample, unmapped = _restore_sample_names(table.read_dada2_seqtab(seqtab_path), samples)
    run.sample_names_unmapped = unmapped
    feature_table = table.build_table(features, per_sample, taxonomy, taxonomy_confidence)
    # A taxonomy rerun must rewrite the table beside the counts. Gating both on the counts
    # alone meant a corrected reference changed the TSV and left the released taxonomy table
    # untouched, which is how an empty taxonomy survived a rerun.
    if force or not counts_path.exists() or taxonomy_ran:
        table_dir.mkdir(parents=True, exist_ok=True)
        if table_format == "parquet":
            table.write_count_table(counts_path, feature_table)
            table.write_taxonomy_table(taxonomy_path, feature_table)
        else:
            formats.write_delimited(counts_path, table.count_columns(feature_table))
            formats.write_delimited(taxonomy_path, table.taxonomy_columns(feature_table))
    run.stages.append("table")

    _summarise(run, feature_table, features_path, counts_path, taxonomy_path, reference)
    _tree_stage(
        run,
        features_path,
        out_dir,
        do_tree=do_tree,
        runner=runner,
        finder=finder,
        threads=threads,
        force=force,
    )
    if not keep_intermediates:
        _cleanup([denoise_dir / "samples.tsv"])
    _write_state(out_dir, params, run.stages)
    return run


def _summarise(
    run: FeatureRun,
    feature_table: table.FeatureTable,
    features_path: Path,
    counts_path: Path,
    taxonomy_path: Path,
    reference: str | None,
) -> None:
    if reference is not None:
        found = taxonomy_refs.identity(reference)
        if found is not None:
            run.reference_sha256 = found["sha256"]
            run.reference_size_bytes = found["size_bytes"]
    run.features = len(feature_table.features)
    run.samples = len(feature_table.samples)
    run.reads_mapped = feature_table.total_reads
    # The per-rank bootstrap travels with the table, so the release can ship it beside the ranks.
    if getattr(feature_table, "taxonomy_confidence", None):
        run.taxonomy_confidence = {
            feature_id: dict(scores)
            for feature_id, scores in feature_table.taxonomy_confidence.items()
        }
    run.artifacts = {
        "features": str(features_path),
        "counts": str(counts_path),
        "taxonomy": str(taxonomy_path),
    }
    if reference is not None:
        run.artifacts["taxonomy_reference"] = reference


def _write_state(out_dir: Path, params: dict, stages: list[str]) -> None:
    formats.write_json(out_dir / STATE_NAME, {"params": params, "stages": list(stages)})
