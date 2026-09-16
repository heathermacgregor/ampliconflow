"""Tests for the P1.5 feature stages and the table writer (engine mocked in CI)."""

from __future__ import annotations

from pathlib import Path

import pytest

from ampliconflow import features, table
from ampliconflow.errors import EngineError, EngineNotAvailable
from ampliconflow.storage import formats

# What the fake vsearch writes, keyed by the output flag in argv.
_OUTPUTS = {
    "--output": ">u1;size=3\nACGTACGT\n>u2;size=1\nACGTACGA\n",
    "--centroids": ">f1;size=30\nACGTACGT\n>f2;size=12\nACGTACGA\n",
    "--nonchimeras": ">f1;size=30\nACGTACGT\n>f2;size=12\nACGTACGA\n",
    "--chimeras": ">c1;size=2\nACGTACGG\n",
    # The real vsearch layout: query in column 9, target in column 10.
    "--uc": (
        "S\t0\t8\t*\t*\t*\t*\t*\t*\t*\n"
        "H\t0\t8\t100.0\t+\t0\t0\t8\tread1\tf1;size=30\n"
        "H\t0\t8\t100.0\t+\t0\t0\t8\tread2\tf1;size=30\n"
        "H\t0\t8\t100.0\t+\t0\t0\t8\tread3\tf2;size=12\n"
    ),
    "--tabbedout": "f1\td:Bacteria,p:Pseudomonadota\nf2\td:Bacteria,p:Actinomycetota\n",
}


def make_runner(calls: list[list[str]]):
    """A fake vsearch: writes canned output to the file each output flag names."""

    def runner(argv: list[str]) -> tuple[int, str, str]:
        calls.append(argv)
        for flag, content in _OUTPUTS.items():
            if flag in argv:
                dest = Path(argv[argv.index(flag) + 1])
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_text(content)
        return 0, "", ""

    return runner


def finder(name: str) -> str | None:
    return "/usr/bin/" + name if name == "vsearch" else None


def build_samples(tmp_path: Path) -> dict[str, Path]:
    samples = {}
    for accession in ("S1", "S2"):
        path = tmp_path / f"{accession}.fa"
        path.write_text(">read1\nACGTACGT\n")
        samples[accession] = path
    return samples


# -- table parsing (pure) --------------------------------------------------------


def test_feature_id_strips_abundance_annotations() -> None:
    assert table.feature_id("f1;size=30") == "f1"
    assert table.feature_id("ASV_1 size=2") == "ASV_1"
    assert table.feature_id("plain") == "plain"


def test_parse_uc_reads_the_target_column(tmp_path: Path) -> None:
    """A line copied from real vsearch output: the target is column 10, not column 3."""
    path = tmp_path / "map.uc"
    path.write_text(
        "N\t*\t*\t*\t.\t*\t*\t*\tread0\t*\n"
        "H\t0\t40\t100.0\t+\t0\t0\t=\tread1\tERR1.5;size=10\n"
        "H\t0\t40\t100.0\t+\t0\t0\t=\tread2\tERR1.5;size=10\n"
    )
    assert table.parse_uc(path) == {"ERR1.5": 2}


def test_parse_uc_counts_only_hits(tmp_path: Path) -> None:
    path = tmp_path / "map.uc"
    path.write_text(_OUTPUTS["--uc"])
    assert table.parse_uc(path) == {"f1": 2, "f2": 1}


def test_parse_sintax_reads_the_assignment(tmp_path: Path) -> None:
    path = tmp_path / "tax.tsv"
    path.write_text(_OUTPUTS["--tabbedout"])
    assert table.parse_sintax(path) == {
        "f1": "d:Bacteria,p:Pseudomonadota",
        "f2": "d:Bacteria,p:Actinomycetota",
    }


def test_split_taxonomy_strips_the_bootstrap_suffix() -> None:
    ranks = table.split_taxonomy("d:Bacteria(0.93),p:Proteobacteria(0.39)")
    assert ranks["domain"] == "Bacteria"
    assert ranks["phylum"] == "Proteobacteria"


def test_split_taxonomy_maps_ranks() -> None:
    ranks = table.split_taxonomy("d:Bacteria,p:Firmicutes,c:Bacilli,g:Bacillus")
    assert ranks["domain"] == "Bacteria"
    assert ranks["class"] == "Bacilli"
    assert ranks["genus"] == "Bacillus"
    assert ranks["species"] is None


def test_build_and_write_count_table(tmp_path: Path) -> None:
    features_list = [
        table.Feature(id="f1", sequence="ACGT"),
        table.Feature(id="f2", sequence="ACGA"),
    ]
    built = table.build_table(
        features_list,
        {"S1": {"f1": 2, "f2": 1}, "S2": {"f1": 5}},
        {"f1": "d:Bacteria"},
    )
    assert built.total_reads == 8

    path = table.write_count_table(tmp_path / "counts.parquet", built)
    data = formats.read_table(path)
    assert data["feature_id"] == ["f1", "f2"]
    assert data["sequence"] == ["ACGT", "ACGA"]
    assert data["S1"] == [2, 1]
    assert data["S2"] == [5, 0]

    # Reading the table back reconstructs the same counts (used to resume).
    restored = table.read_count_table(path)
    assert restored.samples == ["S1", "S2"]
    assert restored.count("S1", "f2") == 1


def test_write_taxonomy_table_has_one_row_per_feature(tmp_path: Path) -> None:
    features_list = [table.Feature(id="f1", sequence="ACGT")]
    assignment = "d:Bacteria,p:Proteobacteria"
    built = table.build_table(features_list, {"S1": {"f1": 1}}, {"f1": assignment})
    path = table.write_taxonomy_table(tmp_path / "tax.parquet", built)
    data = formats.read_table(path)
    assert data["feature_id"] == ["f1"]
    assert data["domain"] == ["Bacteria"]
    assert data["phylum"] == ["Proteobacteria"]
    assert data["species"] == [None]


# -- the four stages -------------------------------------------------------------


def test_feature_stages_run_and_build_a_table(tmp_path: Path) -> None:
    samples = build_samples(tmp_path)
    calls: list[list[str]] = []
    run = features.run_feature_stages(
        samples,
        tmp_path / "out",
        taxonomy_ref=tmp_path / "ref.udb",
        runner=make_runner(calls),
        finder=finder,
    )

    assert run.stages == ["denoise", "cluster", "taxonomy", "table"]
    assert run.engine == "vsearch"
    assert run.reference == str(tmp_path / "ref.udb")
    assert (run.features, run.samples) == (2, 2)
    assert run.reads_mapped == 6  # each of 2 samples maps f1=2, f2=1

    data = formats.read_table(tmp_path / "out" / "table" / "counts.parquet")
    assert data["feature_id"] == ["f1", "f2"]
    assert data["S1"] == [2, 1]
    assert data["S2"] == [2, 1]

    flags = {flag for argv in calls for flag in argv if flag.startswith("--")}
    assert {"--derep_fulllength", "--cluster_unoise", "--usearch_global", "--sintax"} <= flags


def test_intermediates_are_deleted_unless_kept(tmp_path: Path) -> None:
    samples = build_samples(tmp_path)
    out = tmp_path / "out"
    features.run_feature_stages(samples, out, runner=make_runner([]), finder=finder)
    assert not (out / "denoise" / "S1.uniques.fa").exists()
    assert not (out / "denoise" / "S1.map.uc").exists()
    assert not (out / "cluster" / "pooled.uniques.fa").exists()
    # The kept artifacts are the features and the two tables.
    assert (out / "cluster" / "features.fa").exists()
    assert (out / "table" / "counts.parquet").exists()

    kept = tmp_path / "kept"
    features.run_feature_stages(
        samples, kept, keep_intermediates=True, runner=make_runner([]), finder=finder
    )
    assert (kept / "denoise" / "S1.uniques.fa").exists()
    assert (kept / "denoise" / "S1.map.uc").exists()


def test_second_run_resumes_from_the_count_table(tmp_path: Path) -> None:
    samples = build_samples(tmp_path)
    out = tmp_path / "out"
    features.run_feature_stages(
        samples, out, taxonomy_ref=tmp_path / "ref.udb", runner=make_runner([]), finder=finder
    )

    calls: list[list[str]] = []
    resumed = features.run_feature_stages(
        samples, out, taxonomy_ref=tmp_path / "ref.udb", runner=make_runner(calls), finder=finder
    )
    assert resumed.stages == ["denoise", "cluster", "taxonomy", "table"]
    assert resumed.features == 2
    # No stage ran again: the only engine call allowed is the version probe.
    flags = {flag for argv in calls for flag in argv if flag.startswith("--")}
    assert flags <= {"--version"}


def test_taxonomy_is_skipped_without_a_reference(tmp_path: Path) -> None:
    run = features.run_feature_stages(
        build_samples(tmp_path), tmp_path / "out", runner=make_runner([]), finder=finder
    )
    assert run.stages == ["denoise", "cluster", "table"]
    assert "taxonomy_reference" not in run.artifacts


def test_otu_mode_uses_identity_clustering(tmp_path: Path) -> None:
    calls: list[list[str]] = []
    features.run_feature_stages(
        build_samples(tmp_path),
        tmp_path / "out",
        mode="otu",
        runner=make_runner(calls),
        finder=finder,
    )
    flags = {flag for argv in calls for flag in argv if flag.startswith("--")}
    assert "--cluster_size" in flags
    assert "--cluster_unoise" not in flags


def test_missing_engine_raises_actionably(tmp_path: Path) -> None:
    with pytest.raises(EngineNotAvailable):
        features.run_feature_stages(
            build_samples(tmp_path),
            tmp_path / "out",
            runner=make_runner([]),
            finder=lambda name: None,
        )
    with pytest.raises(EngineNotAvailable):
        features.run_feature_stages(
            build_samples(tmp_path), tmp_path / "out", engine="dada2", finder=finder
        )


def test_csv_table_format_round_trips(tmp_path: Path) -> None:
    run = features.run_feature_stages(
        build_samples(tmp_path),
        tmp_path / "out",
        table_format="csv",
        runner=make_runner([]),
        finder=finder,
    )
    counts = tmp_path / "out" / "table" / "counts.csv.gz"
    assert counts.exists()
    assert run.artifacts["counts"].endswith("counts.csv.gz")
    data = formats.read_delimited(counts)
    assert data["feature_id"] == ["f1", "f2"]
    assert data["S1"] == ["2", "1"]
    restored = table.read_count_table(counts)
    assert restored.count("S1", "f1") == 2


def test_unknown_table_format_raises(tmp_path: Path) -> None:
    with pytest.raises(EngineError):
        features.run_feature_stages(
            build_samples(tmp_path), tmp_path / "out", table_format="xlsx", finder=finder
        )


def test_reads_are_converted_to_fasta_for_the_engine(tmp_path: Path) -> None:
    calls: list[list[str]] = []
    features.run_feature_stages(
        build_samples(tmp_path),
        tmp_path / "out",
        keep_intermediates=True,
        runner=make_runner(calls),
        finder=finder,
    )
    derep = next(call for call in calls if "--derep_fulllength" in call)
    mapped = next(call for call in calls if "--usearch_global" in call)
    assert derep[2].endswith(".fasta")  # argv[0] is the binary, argv[1] the flag
    assert mapped[2].endswith(".fasta")
    assert (tmp_path / "out" / "denoise" / "S1.fasta").exists()


def test_chimera_removal_is_recorded(tmp_path: Path) -> None:
    calls: list[list[str]] = []
    run = features.run_feature_stages(
        build_samples(tmp_path), tmp_path / "out", runner=make_runner(calls), finder=finder
    )
    flags = {flag for argv in calls for flag in argv if flag.startswith("--")}
    assert "--uchime3_denovo" in flags  # ASV path filters chimeras
    assert run.chimera_method == "uchime3_denovo"
    assert run.chimeras == 1
    assert run.chimera_rate is not None and 0 < run.chimera_rate < 1


def test_otu_mode_uses_reference_chimera_filtering(tmp_path: Path) -> None:
    calls: list[list[str]] = []
    features.run_feature_stages(
        build_samples(tmp_path),
        tmp_path / "out",
        mode="otu",
        taxonomy_ref=tmp_path / "ref.udb",
        runner=make_runner(calls),
        finder=finder,
    )
    flags = {flag for argv in calls for flag in argv if flag.startswith("--")}
    assert "--uchime_ref" in flags
    assert "--uchime3_denovo" not in flags


def test_the_dada2_manifest_carries_one_filter_row_per_sample(tmp_path):
    """The engine filters per sample: one run's bad tail must not set another's length."""
    from ampliconflow.qc.filters import FilterChoice

    reads = {}
    for accession in ("R1", "R2"):
        path = tmp_path / f"{accession}.fastq.gz"
        path.write_text("")
        reads[accession] = path
    choices = {
        "R1": FilterChoice(trunc_len=200, max_ee=2.0, trunc_q=2, min_len=20, reason="R1"),
        "R2": FilterChoice(trunc_len=0, max_ee=3.0, trunc_q=2, min_len=25, reason="R2"),
    }
    out = tmp_path / "out"

    # only the denoise stage is exercised: the run stops as soon as the engine is called
    called: list[list[str]] = []

    def runner(argv):
        called.append(argv)
        return 1, "", "engine stopped here"

    import pytest

    from ampliconflow import features
    from ampliconflow.errors import EngineError

    with pytest.raises(EngineError):
        features.run_feature_stages(
            reads,
            out,
            engine="dada2",
            runner=runner,
            finder=lambda name: "/usr/bin/" + name,
            filters=choices,
        )

    manifest = (out / "denoise" / "samples.tsv").read_text().strip().splitlines()
    assert manifest[0].split("\t")[2:] == ["200", "2.0", "2", "20"]
    assert manifest[1].split("\t")[2:] == ["0", "3.0", "2", "25"]


def test_sintax_confidences_are_kept_not_stripped(tmp_path):
    """vsearch writes the per-rank bootstrap in the same column as the taxonomy.

    Measured on thar with vsearch 2.31.0: column 2 is
    `d:Bacteria(1.00),p:Actinobacteria(1.00),...,s:Streptomyces_albidoflavus(0.30)`, and the
    pipeline used to keep only the names.
    """
    from ampliconflow import table as table_module

    tax = tmp_path / "features.tax.tsv"
    tax.write_text(
        "ASV_1\td:Bacteria(1.00),p:Actinobacteria(1.00),c:Actinomycetia(1.00),"
        "o:Streptomycetales(0.93),f:Streptomycetaceae(0.93),g:Streptomyces(0.93),"
        "s:Streptomyces_albidoflavus(0.30)\t+\td:Bacteria,p:Actinobacteria\n"
        "ASV_2\td:Bacteria(1.00),p:Pseudomonadota(1.00)\t+\td:Bacteria,p:Pseudomonadota\n",
        encoding="utf-8",
    )

    scores = table_module.parse_sintax_confidences(tax)

    assert scores["ASV_1"]["domain"] == 1.0
    assert scores["ASV_1"]["species"] == 0.30
    assert scores["ASV_1"]["order"] == 0.93
    assert "species" not in scores["ASV_2"]  # not assigned, so no confidence either
    # the plain taxonomy is still parsed from the same file
    assert table_module.parse_sintax(tax)["ASV_1"].startswith("d:Bacteria(1.00)")


def test_the_taxonomy_table_carries_confidence_columns():
    from ampliconflow import table as table_module

    features = [table_module.Feature("ASV_1", "ACGT")]
    built = table_module.build_table(
        features,
        {"S1": {"ASV_1": 5}},
        {"ASV_1": "d:Bacteria(1.00),p:Actinobacteria(0.93)"},
        {"ASV_1": {"domain": 1.0, "phylum": 0.93}},
    )

    columns = table_module.taxonomy_columns(built)

    assert columns["phylum_confidence"] == [0.93]
    assert columns["species_confidence"] == [None]
