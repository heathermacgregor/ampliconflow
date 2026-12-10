"""Tests for the publish step (pipeline run directory -> release contract layout)."""

import gzip
import json

import pyarrow.parquet as pq

from ampliconflow.errors import ConfigError
from ampliconflow.publish import install_release, write_release
from ampliconflow.storage import formats

FEATURES = ["OTU_1", "OTU_2", "OTU_3"]
SEQUENCES = ["ACGT", "ACGA", "ACGG"]
TAXONOMY = {
    "OTU_1": "d:Bacteria,p:Pseudomonadota,g:Escherichia",
    "OTU_2": "d:Bacteria,p:Bacillota,g:Bacillus",
    "OTU_3": "d:Bacteria,p:Pseudomonadota,g:Pseudomonas",
}


def _run_dir(tmp_path, *, matrix, runs, samples, study="PRJTEST", verdicts=True):
    """A synthetic pipeline run directory: manifest, count table and ingest metadata."""
    run_dir = tmp_path / "run"
    (run_dir / "table").mkdir(parents=True)
    (run_dir / "metadata").mkdir()
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {
            "feature_id": FEATURES,
            "sequence": SEQUENCES,
            "taxonomy": [TAXONOMY[fid] for fid in FEATURES],
            **{run: column for run, column in zip(runs, matrix, strict=True)},
        },
    )
    manifest = {
        "study_accession": study,
        "created_at": "2026-09-12T00:00:00+00:00",
        "tool_versions": {"ampliconflow": "0.1.0"},
        "counts": {run: sum(column) for run, column in zip(runs, matrix, strict=True)},
        "feature_table": {
            "engine": "vsearch",
            "mode": "asv",
            "artifacts": {"counts": "table/counts.parquet"},
        },
    }
    if verdicts:
        manifest["verdicts"] = {
            run: {
                "run_accession": run,
                "target_gene": "16S",
                "primers": ["515F", "926R"],
                "subfragment": "V4-V5",
                "passed": True,
            }
            for run in runs
        }
    (run_dir / "manifest.json").write_text(json.dumps(manifest))
    (run_dir / "metadata" / f"{study}.runs.json").write_text(
        json.dumps(
            {
                run: {
                    "run_accession": run,
                    "sample_accession": samples[run],
                    "instrument_model": "Illumina MiSeq",
                    "library_layout": "PAIRED",
                }
                for run in runs
            }
        )
    )
    (run_dir / "metadata" / f"{study}.samples.json").write_text(
        json.dumps(
            {
                sample: {
                    "sample_accession": sample,
                    "lat": "37.18",
                    "lon": "-91.17",
                    "environment_biome": "seawater",
                    "collection_date": "2019-06",
                }
                for sample in set(samples.values())
            }
        )
    )
    return run_dir


def test_write_release_layout_and_counts(tmp_path):
    run_dir = _run_dir(
        tmp_path,
        matrix=[[5, 0, 3], [0, 7, 0]],
        runs=["SRR1_1", "SRR1_2"],
        samples={"SRR1_1": "ERS1", "SRR1_2": "ERS1"},
    )
    out = tmp_path / "release"

    manifest = write_release(
        run_dir, out, dataset_id="PRJTEST", title="Test study", publication_min_reads=1
    )

    assert manifest["counts"] == {
        "studies": 1,
        "samples": 1,
        "runs": 2,
        "features": 3,
        "reads": 15,
    }
    assert manifest["pipeline_version"] == "0.1.0"
    assert manifest["created_at"] == "2026-09-12"
    for expected in (
        "manifest.json",
        "summary.json",
        "checksums.txt",
        "studies.parquet",
        "samples.parquet",
        "runs.parquet",
        "features.parquet",
        "tables/PRJTEST.parquet",
        "sequences/PRJTEST.fasta.gz",
    ):
        assert (out / expected).exists(), expected

    runs = pq.read_table(out / "runs.parquet").to_pydict()
    assert runs["run_accession"] == ["SRR1_1", "SRR1_2"]
    assert runs["sample_accession"] == ["ERS1", "ERS1"]
    assert runs["read_count"] == [8, 7]
    assert runs["region"] == ["V4-V5", "V4-V5"]
    assert runs["primers"] == [["515F", "926R"], ["515F", "926R"]]

    samples = pq.read_table(out / "samples.parquet").to_pydict()
    assert samples["sample_accession"] == ["ERS1"]
    assert samples["geo_source"] == ["metadata"]
    assert samples["latitude"] == [37.18]
    assert samples["environment_term"] == ["seawater"]
    assert samples["collection_date"] == ["2019-06"]

    features = pq.read_table(out / "features.parquet").to_pydict()
    assert features["genus"] == ["Escherichia", "Bacillus", "Pseudomonas"]
    assert features["phylum"] == ["Pseudomonadota", "Bacillota", "Pseudomonadota"]

    table = pq.read_table(out / "tables" / "PRJTEST.parquet").to_pydict()
    assert table["sample_index"] == [0, 0, 0]
    assert table["feature_index"] == [0, 1, 2]
    assert table["count"] == [5, 7, 3]

    with gzip.open(out / "sequences" / "PRJTEST.fasta.gz", "rt") as handle:
        fasta = handle.read()
    assert ">OTU_1\nACGT\n" in fasta

    summary = json.loads((out / "summary.json").read_text())
    assert summary["reads_per_sample"] == {"min": 15, "median": 15, "max": 15}
    assert summary["top_phylum"][0] == {"name": "Pseudomonadota", "reads": 8}
    assert summary["top_genus"][0] == {"name": "Bacillus", "reads": 7}

    # Chart-ready series: per-sample reads and a ranked abundance curve.
    assert summary["sample_reads"] == [{"sample_accession": "ERS1", "reads": 15}]
    assert summary["rank_abundance_features"] == 3
    assert summary["rank_abundance"] == [
        {"feature_id": "OTU_2", "reads": 7, "genus": "Bacillus"},
        {"feature_id": "OTU_1", "reads": 5, "genus": "Escherichia"},
        {"feature_id": "OTU_3", "reads": 3, "genus": "Pseudomonas"},
    ]

    checksums = (out / "checksums.txt").read_text().strip().splitlines()
    assert len(checksums) == len(manifest["files"])
    assert all(len(line.split("  ")[0]) == 64 for line in checksums)


def test_runs_of_one_sample_aggregate(tmp_path):
    # The count table is keyed by run; the release tables samples, so runs merge.
    run_dir = _run_dir(
        tmp_path,
        matrix=[[5, 0, 3], [0, 7, 0]],
        runs=["SRR1_1", "SRR1_2"],
        samples={"SRR1_1": "ERS1", "SRR1_2": "ERS2"},
    )
    out = tmp_path / "release"
    manifest = write_release(run_dir, out, publication_min_reads=1)

    assert manifest["counts"]["samples"] == 2
    samples = pq.read_table(out / "samples.parquet").to_pydict()
    assert samples["sample_accession"] == ["ERS1", "ERS2"]
    table = pq.read_table(out / "tables" / "PRJTEST.parquet").to_pydict()
    counts = {0: 0, 1: 0}
    for index, value in zip(table["sample_index"], table["count"], strict=True):
        counts[index] += value
    assert counts == {0: 8, 1: 7}


def test_manifest_carries_provenance_and_license(tmp_path):
    run_dir = _run_dir(
        tmp_path,
        matrix=[[5, 0, 3], [0, 7, 0]],
        runs=["SRR1_1", "SRR1_2"],
        samples={"SRR1_1": "ERS1", "SRR1_2": "ERS1"},
    )
    out = tmp_path / "release"
    manifest = write_release(
        run_dir,
        out,
        dataset_id="PRJTEST",
        license_id="CC0-1.0",
        citation="Someone 2026",
        pipeline_version="9.9.9",
        publication_min_reads=1,
    )
    assert manifest["license"]["id"] == "CC0-1.0"
    assert manifest["pipeline_version"] == "9.9.9"
    assert manifest["schema_version"] == "0.1"
    assert manifest["citation"] == "Someone 2026"


def test_missing_manifest_is_an_error(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    try:
        write_release(empty, tmp_path / "release", publication_min_reads=1)
    except ConfigError as error:
        assert "manifest" in str(error)
    else:  # pragma: no cover - the call must raise
        raise AssertionError("expected ConfigError")


def test_install_release_copies_only_the_site_files(tmp_path):
    run_dir = _run_dir(
        tmp_path,
        matrix=[[5, 0, 3], [0, 7, 0]],
        runs=["SRR1_1", "SRR1_2"],
        samples={"SRR1_1": "ERS1", "SRR1_2": "ERS1"},
    )
    out = tmp_path / "release"
    write_release(run_dir, out, dataset_id="PRJTEST", publication_min_reads=1)

    site = tmp_path / "site"
    destination = install_release(out, site)

    assert destination == site / "src" / "data" / "releases" / "PRJTEST-20260912"
    assert (destination / "manifest.json").exists()
    assert (destination / "summary.json").exists()
    # the data files stay in the release directory, for the data store
    assert not (destination / "features.parquet").exists()
    assert not (destination / "tables").exists()


def test_a_paper_fills_the_gaps_and_the_release_says_so(tmp_path):
    """No coordinates in the archive, no primers in a verdict: the paper supplies both."""
    run_dir = tmp_path / "run"
    (run_dir / "table").mkdir(parents=True)
    (run_dir / "metadata").mkdir()
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {
            "feature_id": FEATURES,
            "sequence": SEQUENCES,
            "taxonomy": [TAXONOMY[fid] for fid in FEATURES],
            "DRR1": [5, 0, 3],
        },
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.0.1"},
                "feature_table": {
                    "engine": "vsearch",
                    "artifacts": {"counts": "table/counts.parquet"},
                },
            }
        )
    )
    # the archive carries no coordinates and no method
    (run_dir / "metadata" / "PRJTEST.runs.json").write_text(
        json.dumps({"DRR1": {"run_accession": "DRR1", "sample_accession": "SAMD1"}})
    )
    (run_dir / "metadata" / "PRJTEST.samples.json").write_text(
        json.dumps({"SAMD1": {"sample_accession": "SAMD1"}})
    )
    # what `ampflow enrich publications --run-dir` leaves behind
    (run_dir / "metadata" / "PRJTEST.enrichment.json").write_text(
        json.dumps(
            {
                "accession": "PRJTEST",
                "publications": [
                    {
                        "source": "europepmc",
                        "id": "1",
                        "doi": "10.1/abc",
                        "title": "A paper",
                        "year": 2024,
                        # a link needs the paper's own text to name the accession (2026-09-28)
                        "abstract": "The raw reads are archived under PRJTEST.",
                    }
                ],
                "protocol": {
                    "primers": {"value": ["515F", "806R"], "source": "publication"},
                    "subfragment": {"value": "V4", "source": "publication"},
                },
                "coordinates": [{"latitude": 37.182, "longitude": -91.174, "snippet": "37.182 N"}],
            }
        )
    )
    out = tmp_path / "release"

    manifest = write_release(run_dir, out, publication_min_reads=1)

    samples = pq.read_table(out / "samples.parquet").to_pydict()
    assert samples["geo_source"] == ["publication"]
    assert samples["latitude"] == [37.182]

    runs = pq.read_table(out / "runs.parquet").to_pydict()
    assert runs["primers"] == [["515F", "806R"]]
    assert runs["region"] == ["V4"]

    summary = json.loads((out / "summary.json").read_text())
    # the read accounting must reconcile with the counts it explains, by construction
    assert summary["read_accounting"]["released_reads"] == summary["counts"]["reads"]
    assert summary["read_accounting"]["released_samples"] == summary["counts"]["samples"]
    assert "study_warnings" in summary
    assert summary["publication"]["doi"] == "10.1/abc"
    assert summary["enrichment"]["source"] == "publication"
    assert summary["enrichment"]["coordinates"] is True
    assert manifest["publication"]["doi"] == "10.1/abc"


def test_per_sample_paper_values_reach_the_release(tmp_path):
    """The linked supplement rows land on the sample they belong to, with the source said."""
    run_dir = tmp_path / "run"
    (run_dir / "table").mkdir(parents=True)
    (run_dir / "metadata").mkdir()
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {
            "feature_id": FEATURES,
            "sequence": SEQUENCES,
            "taxonomy": [TAXONOMY[fid] for fid in FEATURES],
            "DRR1": [5, 0, 3],
        },
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.0.1"},
                "feature_table": {
                    "engine": "vsearch",
                    "artifacts": {"counts": "table/counts.parquet"},
                },
            }
        )
    )
    (run_dir / "metadata" / "PRJTEST.runs.json").write_text(
        json.dumps({"DRR1": {"run_accession": "DRR1", "sample_accession": "SAMD1"}})
    )
    # the archive has no coordinates, no date, no depth for this sample
    (run_dir / "metadata" / "PRJTEST.samples.json").write_text(
        json.dumps({"SAMD1": {"sample_accession": "SAMD1"}})
    )
    # ... but the paper's linked row does
    (run_dir / "metadata" / "PRJTEST.enrichment.json").write_text(
        json.dumps(
            {
                "accession": "PRJTEST",
                "publications": [{"source": "europepmc", "id": "1", "doi": "10.1/abc", "abstract": "Reads are archived under PRJTEST."}],
                "samples": {
                    "SAMD1": {
                        "Soil Community": "S49",
                        "Latitude": "35.4255166",
                        "Longitude": "-106.6498",
                        "Altitude": "5405",
                        "Collection Date": "43300",
                        "Depth": "0-2cm",
                    }
                },
                "link": {"linked": 1, "strategies": {"label": 1}},
            }
        )
    )
    out = tmp_path / "release"

    manifest = write_release(run_dir, out, publication_min_reads=1)

    samples = pq.read_table(out / "samples.parquet").to_pydict()
    assert samples["geo_source"] == ["publication"]
    assert samples["latitude"] == [35.4255166]
    assert samples["longitude"] == [-106.6498]
    assert samples["collection_date"] == ["2018-07-19"]  # the Excel serial, converted
    assert samples["depth"] == ["0-2cm"]
    assert samples["altitude"] == ["5405"]
    assert samples["soil_community"] == ["S49"]

    summary = json.loads((out / "summary.json").read_text())
    assert summary["enrichment"]["samples_linked"] == 1
    assert "depth" in summary["enrichment"]["sample_fields"]
    assert "depth" in manifest["enrichment"]["sample_fields"]


def test_a_mixed_study_ships_one_table_per_method_group(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "metadata").mkdir(parents=True)
    formats.write_table(
        run_dir / "groups" / "v4" / "counts.parquet",
        {"feature_id": ["F1"], "sequence": ["ACGT"], "taxonomy": ["d:Bacteria,p:A"], "R1": [10]},
    )
    formats.write_table(
        run_dir / "groups" / "v3v4" / "counts.parquet",
        {"feature_id": ["F1"], "sequence": ["TTTT"], "taxonomy": ["d:Bacteria,p:B"], "R2": [7]},
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "counts": {"R1": 10, "R2": 7},
                "group_tables": {
                    "16S V4 [515F, 806R]": "groups/v4/counts.parquet",
                    "16S V3-V4 [341F, 806R]": "groups/v3v4/counts.parquet",
                },
                "verdicts": {
                    "R1": {"run_accession": "R1", "target_gene": "16S", "subfragment": "V4"},
                    "R2": {"run_accession": "R2", "target_gene": "16S", "subfragment": "V3-V4"},
                },
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {
            "R1": {"run_accession": "R1", "sample_accession": "S1", "library_layout": "PAIRED"},
            "R2": {"run_accession": "R2", "sample_accession": "S2", "library_layout": "PAIRED"},
        },
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json",
        {"S1": {"sample_accession": "S1"}, "S2": {"sample_accession": "S2"}},
    )
    out = tmp_path / "release"

    manifest = write_release(run_dir, out, dataset_id="PRJTEST", publication_min_reads=1)

    # one table per group, keyed by the group slug, so unlike runs never share a feature
    names = sorted(path.name for path in (out / "tables").glob("*.parquet"))
    assert len(names) == 2
    assert all(name.startswith("PRJTEST.") for name in names)
    # Each count table also ships as BIOM v2.1, one per group, from the same data.
    biom = sorted(path.name for path in (out / "tables").glob("*.biom.gz"))
    assert len(biom) == 2
    runs = pq.read_table(out / "runs.parquet").to_pydict()
    assert "method_group" in runs
    assert len(set(runs["method_group"])) == 2
    listed = {entry["path"] for entry in manifest["files"]}
    assert all(f"tables/{name}" in listed for name in names + biom)


def test_summary_reports_taxonomy_and_the_depth_floor(tmp_path):
    run_dir = _run_dir(
        tmp_path,
        matrix=[[5, 0, 3], [0, 7, 0]],
        runs=["SRR1_1", "SRR1_2"],
        samples={"SRR1_1": "ERS1", "SRR1_2": "ERS1"},
    )
    out = tmp_path / "release"
    write_release(run_dir, out, dataset_id="PRJTEST", publication_min_reads=5)

    summary = json.loads((out / "summary.json").read_text())
    assert summary["depth_floor"] == 5
    assert summary["excluded_samples"] == []
    # every feature has a domain, so nothing went unclassified at that rank
    assert summary["taxonomy"]["unclassified"]["domain"]["features"] == 0
    assert summary["taxonomy"]["flagged"] is False
    assert set(summary["taxonomy"]["unclassified"]) == {
        "domain",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "species",
    }


def test_samples_below_the_publication_floor_are_excluded_and_named(tmp_path):
    """A shallow sample is dropped from the release and named with the reason, not silently
    kept, and it does not refuse the study: that is what kept whole studies out before.

    Measured: PRJEB102573 has runs with 2, 3 and 5 reads, and PRJEB100783 tossed 40 runs and
    was still refused at the gate.
    """
    run_dir = _run_dir(
        tmp_path,
        matrix=[[5, 0, 3], [0, 7, 0]],
        runs=["SRR1_1", "SRR1_2"],
        samples={"SRR1_1": "ERS1", "SRR1_2": "ERS2"},
    )
    out = tmp_path / "release"

    write_release(run_dir, out, dataset_id="PRJTEST", publication_min_reads=8)

    summary = json.loads((out / "summary.json").read_text())
    assert summary["excluded_samples"] == [
        {
            "sample_accession": "ERS2",
            "reads": 7,
            "reason": "below the 8-read depth floor",
        }
    ]
    # the shallow sample is not in the release, the deep one is
    samples = pq.read_table(out / "samples.parquet").to_pydict()["sample_accession"]
    assert "ERS2" not in samples and "ERS1" in samples
    assert summary["counts"]["samples"] == 1


def test_a_blank_control_is_labelled_and_excluded(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "table").mkdir(parents=True)
    (run_dir / "metadata").mkdir()
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {
            "feature_id": FEATURES,
            "sequence": SEQUENCES,
            "taxonomy": [TAXONOMY[fid] for fid in FEATURES],
            "R1": [10, 0, 0],
            "R2": [2, 1, 0],
        },
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "feature_table": {
                    "engine": "vsearch",
                    "artifacts": {"counts": "table/counts.parquet"},
                },
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {
            "R1": {"run_accession": "R1", "sample_accession": "S1"},
            "R2": {"run_accession": "R2", "sample_accession": "NEG1"},
        },
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json",
        {
            "S1": {"sample_accession": "S1"},
            "NEG1": {"sample_accession": "NEG1", "sample_title": "negative control"},
        },
    )
    out = tmp_path / "release"

    write_release(run_dir, out, dataset_id="PRJTEST", publication_min_reads=1)

    samples = pq.read_table(out / "samples.parquet").to_pydict()
    flags = dict(zip(samples["sample_accession"], samples["is_control"], strict=True))
    assert flags == {"NEG1": True, "S1": False}

    summary = json.loads((out / "summary.json").read_text())
    assert summary["controls"]["samples"] == ["NEG1"]
    assert summary["controls"]["reads"] == 3
    assert summary["controls"]["contamination_estimate"] > 0
    assert summary["counts"]["reads"] == 10  # the control's reads are excluded

    table = pq.read_table(out / "tables" / "PRJTEST.parquet").to_pydict()
    assert set(table["sample_index"]) == {1}  # only S1 (index 1) is in the table


def test_release_surfaces_gate_warnings(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "table").mkdir(parents=True)
    (run_dir / "metadata").mkdir()
    (run_dir / "qc").mkdir()
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {
            "feature_id": FEATURES,
            "sequence": SEQUENCES,
            "taxonomy": [TAXONOMY[fid] for fid in FEATURES],
            "R1": [5, 0, 0],
        },
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "feature_table": {
                    "engine": "vsearch",
                    "artifacts": {"counts": "table/counts.parquet"},
                },
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {"R1": {"run_accession": "R1", "sample_accession": "S1"}},
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json", {"S1": {"sample_accession": "S1"}}
    )
    # A report that barely passed: one warn, one pass, no fail.
    formats.write_json(
        run_dir / "qc" / "R1.json",
        {
            "gate": {
                "passed": True,
                "checks": [
                    {"name": "base quality", "status": "warn", "detail": "Q30 low"},
                    {"name": "PhiX", "status": "pass", "detail": "0%"},
                ],
            }
        },
    )
    out = tmp_path / "release"

    write_release(run_dir, out, dataset_id="PRJTEST", publication_min_reads=1)

    runs = pq.read_table(out / "runs.parquet").to_pydict()
    assert runs["qc_warned"] == [1]
    assert runs["qc_failed"] == [0]

    summary = json.loads((out / "summary.json").read_text())
    assert summary["qc_warnings"]["runs"] == 1
    assert summary["qc_warnings"]["checks"] == {"base quality": 1}


def test_release_ships_biom_v21_ro_crate_and_mixs(tmp_path):
    """The exchange formats a meta-analysis needs: BIOM v2.1, an RO-Crate, MIxS-lite names."""
    run_dir = _run_dir(
        tmp_path,
        matrix=[[5, 0, 3], [0, 7, 0]],
        runs=["SRR1_1", "SRR1_2"],
        samples={"SRR1_1": "ERS1", "SRR1_2": "ERS1"},
    )
    out = tmp_path / "release"

    manifest = write_release(
        run_dir, out, dataset_id="PRJTEST", title="Test study", publication_min_reads=1
    )

    # BIOM v2.1: gzipped JSON, the shape QIIME 2, phyloseq and mothur read.
    with gzip.open(out / "tables" / "PRJTEST.biom.gz", "rt", encoding="utf-8") as handle:
        biom = json.load(handle)
    assert biom["format"] == "Biological Observation Matrix 2.1.0"
    assert biom["matrix_type"] == "sparse"
    assert biom["shape"] == [len(FEATURES), 1]
    assert [row["id"] for row in biom["rows"]] == FEATURES
    assert [column["id"] for column in biom["columns"]] == ["ERS1"]
    assert biom["rows"][0]["metadata"]["taxonomy"] == [
        "Bacteria",
        "Pseudomonadota",
        "Escherichia",
    ]
    assert sorted(biom["data"]) == [[0, 0, 5], [1, 0, 7], [2, 0, 3]]

    # RO-Crate 1.1: the release as a research object, every file hashed.
    crate = json.loads((out / "ro-crate-metadata.json").read_text())
    assert crate["@context"] == "https://w3id.org/ro/crate/1.1/context"
    root = next(item for item in crate["@graph"] if item["@id"] == "./")
    assert root["@type"] == "Dataset"
    assert {"@id": "summary.json"} in root["hasPart"]
    assert {"@id": "tables/PRJTEST.biom.gz"} in root["hasPart"]
    assert any(item.get("sha256") for item in crate["@graph"] if item["@type"] == "File")

    # MIxS-lite: the standards' names for environment, date and coordinates, and the
    # controlled term the vocabulary recognised (seawater is an alias of ENVO sea water).
    samples = pq.read_table(out / "samples.parquet").to_pydict()
    assert samples["env_medium"] == ["seawater"]
    assert samples["env_term"] == ["sea water"]
    assert samples["env_term_id"] == ["ENVO:00002149"]
    assert samples["collection_date"] == ["2019-06"]
    mixs = json.loads((out / "summary.json").read_text())["mixs"]
    assert mixs["profile"] == "MIxS-lite"
    assert mixs["vocabulary"]["mapped"] == 1
    assert mixs["vocabulary"]["samples"] == 1

    # C.9: the taxonomy as a plain TSV too (QIIME 2 import, mothur, a spreadsheet read this).
    with gzip.open(out / "taxonomy.tsv.gz", "rt", encoding="utf-8") as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle]
    assert rows[0][:2] == ["feature_id", "sequence_hash"]
    assert rows[0][-1] == "assignment"
    assert [row[0] for row in rows[1:]] == FEATURES
    domain = rows[0].index("domain")
    genus = rows[0].index("genus")
    assert rows[1][domain] == "Bacteria"
    assert rows[1][genus] == "Escherichia"

    listed = {entry["path"] for entry in manifest["files"]}
    assert "tables/PRJTEST.biom.gz" in listed
    assert "ro-crate-metadata.json" in listed
    assert "taxonomy.tsv.gz" in listed


def test_the_release_says_which_runs_were_excluded_as_not_16s(tmp_path):
    """A study ships fewer runs than the archive holds; the summary says which and why."""
    run_dir = tmp_path / "run"
    (run_dir / "metadata").mkdir(parents=True)
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {"feature_id": ["F1"], "sequence": ["ACGT"], "taxonomy": ["d:Bacteria,p:A"], "R1": [10]},
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "counts": {"R1": 10, "R2": 7},
                "excluded_runs": {"R2": "not 16S by primer (0.0% of reads matched)"},
                "verdicts": {"R1": {"run_accession": "R1", "target_gene": "16S"}},
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {"R1": {"run_accession": "R1", "sample_accession": "S1", "library_layout": "PAIRED"}},
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json",
        {"S1": {"sample_accession": "S1"}},
    )

    write_release(run_dir, tmp_path / "release", dataset_id="PRJTEST", publication_min_reads=1)

    summary = json.loads((tmp_path / "release" / "summary.json").read_text())
    assert summary["excluded_runs"] == {"R2": "not 16S by primer (0.0% of reads matched)"}


def test_the_release_reports_per_sample_diversity(tmp_path):
    """A consumer should not have to recompute richness and Shannon from the table."""
    run_dir = tmp_path / "run"
    (run_dir / "metadata").mkdir(parents=True)
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {
            "feature_id": ["F1", "F2", "F3"],
            "sequence": ["ACGT", "ACGA", "ACGG"],
            "taxonomy": ["d:Bacteria,p:A", "d:Bacteria,p:A", "d:Bacteria,p:B"],
            "S1": [10, 10, 10],  # even: three features, equal counts
            "S2": [30, 0, 0],  # one feature only: evenness 0
        },
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "counts": {"R1": 30, "R2": 30},
                "verdicts": {
                    "R1": {"run_accession": "R1", "target_gene": "16S", "subfragment": "V4"},
                    "R2": {"run_accession": "R2", "target_gene": "16S", "subfragment": "V4"},
                },
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {
            "R1": {"run_accession": "R1", "sample_accession": "S1", "library_layout": "PAIRED"},
            "R2": {"run_accession": "R2", "sample_accession": "S2", "library_layout": "PAIRED"},
        },
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json",
        {"S1": {"sample_accession": "S1"}, "S2": {"sample_accession": "S2"}},
    )

    write_release(run_dir, tmp_path / "release", dataset_id="PRJTEST", publication_min_reads=1)

    summary = json.loads((tmp_path / "release" / "summary.json").read_text())
    diversity = summary["diversity"]["samples"]
    assert diversity["S1"]["richness"] == 3
    assert diversity["S1"]["evenness"] == 1.0
    assert abs(diversity["S1"]["shannon"] - 1.0986) < 0.001
    assert diversity["S2"] == {"richness": 1, "shannon": 0.0, "evenness": 0.0}
    assert "Shannon" in summary["diversity"]["method"]


def test_the_release_reports_qc_per_method_group(tmp_path):
    """One weak group among clean ones should be visible, not averaged into one rate."""
    run_dir = tmp_path / "run"
    (run_dir / "metadata").mkdir(parents=True)
    formats.write_table(
        run_dir / "groups" / "v4" / "counts.parquet",
        {"feature_id": ["F1"], "sequence": ["ACGT"], "taxonomy": ["d:Bacteria,p:A"], "R1": [10]},
    )
    formats.write_table(
        run_dir / "groups" / "v3v4" / "counts.parquet",
        {"feature_id": ["F2"], "sequence": ["TTTT"], "taxonomy": ["d:Bacteria,p:B"], "R2": [7]},
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "counts": {"R1": 10, "R2": 7},
                "group_tables": {
                    "16S V4 [515F, 806R]": "groups/v4/counts.parquet",
                    "16S V3-V4 [341F, 806R]": "groups/v3v4/counts.parquet",
                },
                "verdicts": {
                    "R1": {"run_accession": "R1", "target_gene": "16S", "subfragment": "V4"},
                    "R2": {"run_accession": "R2", "target_gene": "16S", "subfragment": "V3-V4"},
                },
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {
            "R1": {"run_accession": "R1", "sample_accession": "S1", "library_layout": "PAIRED"},
            "R2": {"run_accession": "R2", "sample_accession": "S2", "library_layout": "PAIRED"},
        },
    )
    # The per-run verdicts come from each run's QC report, not from the metadata table.
    (run_dir / "qc").mkdir(parents=True, exist_ok=True)
    formats.write_json(
        run_dir / "qc" / "R1.json",
        {
            "identity": {"call": "16S", "method": "alignment"},
            "gate": {"passed": True, "checks": []},
        },
    )
    formats.write_json(
        run_dir / "qc" / "R2.json",
        {
            "identity": {"call": "16S", "method": "alignment"},
            "gate": {"passed": False, "checks": []},
        },
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json",
        {"S1": {"sample_accession": "S1"}, "S2": {"sample_accession": "S2"}},
    )

    write_release(run_dir, tmp_path / "release", dataset_id="PRJTEST", publication_min_reads=1)

    summary = json.loads((tmp_path / "release" / "summary.json").read_text())
    by_group = summary["qc_by_group"]
    # A sample whose only run failed its own gate is excluded from the release, so its group is
    # not there: what remains is the group that passed, and the exclusion is named.
    assert len(by_group) == 1
    assert {entry["qc_pass_rate"] for entry in by_group.values()} == {1.0}
    assert all(entry["not_16S"] == 0 for entry in by_group.values())
    excluded = {(item["sample_accession"], item["reason"]) for item in summary["excluded_samples"]}
    assert excluded == {("S2", "every run of this sample failed its own quality gate")}
    samples = pq.read_table(tmp_path / "release" / "samples.parquet").to_pydict()
    assert "S2" not in samples["sample_accession"]


def test_features_more_prevalent_in_the_controls_are_flagged(tmp_path):
    """The decontam prevalence signature, flagged and counted, never removed."""
    run_dir = tmp_path / "run"
    (run_dir / "table").mkdir(parents=True)
    (run_dir / "metadata").mkdir()
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {
            "feature_id": FEATURES,
            "sequence": SEQUENCES,
            "taxonomy": [TAXONOMY[fid] for fid in FEATURES],
            "R1": [0, 10, 4],  # the sample: F2 and F3 only
            "R2": [5, 0, 1],  # the control: F1 and F3
        },
    )
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "counts": {"R1": 14, "R2": 6},
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {
            "R1": {"run_accession": "R1", "sample_accession": "S1"},
            "R2": {"run_accession": "R2", "sample_accession": "NEG1"},
        },
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json",
        {
            "S1": {"sample_accession": "S1"},
            "NEG1": {"sample_accession": "NEG1", "sample_title": "negative control"},
        },
    )
    out = tmp_path / "release"

    write_release(run_dir, out, dataset_id="PRJTEST", publication_min_reads=1)

    summary = json.loads((out / "summary.json").read_text())
    block = summary["contamination_by_feature"]
    # F1 is in the control and not the sample: the classic signature. F3 is in both at equal
    # prevalence, and F2 is only in the sample, so neither is flagged.
    assert block["features_flagged"] == 1
    assert block["top"][0]["feature_id"] == FEATURES[0]
    assert block["top"][0]["control_prevalence"] == 1.0
    assert block["top"][0]["sample_prevalence"] == 0.0
    assert "never removed" in block["rule"]

    features = pq.read_table(out / "features.parquet").to_pydict()
    flags = dict(zip(features["feature_id"], features["flagged_contaminant"], strict=True))
    assert flags[FEATURES[0]] is True
    assert flags[FEATURES[1]] is False and flags[FEATURES[2]] is False
    # the counts are untouched: the flag is information, not an edit
    table = pq.read_table(out / "tables" / "PRJTEST.parquet").to_pydict()
    assert sum(table["count"]) == 14


def test_the_release_states_its_methods_from_its_own_record(tmp_path):
    """A methods paragraph a reader can check against the manifest, not a claim."""
    run_dir = tmp_path / "run"
    (run_dir / "metadata").mkdir(parents=True)
    formats.write_table(
        run_dir / "table" / "counts.parquet",
        {"feature_id": ["F1"], "sequence": ["ACGT"], "taxonomy": ["d:Bacteria,p:A"], "R1": [1200]},
    )
    reference = tmp_path / "ref.udb"
    reference.write_text("reference")
    digest = formats.sha256_file(reference)
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "study_accession": "PRJTEST",
                "created_at": "2026-09-12T00:00:00+00:00",
                "tool_versions": {"ampliconflow": "0.1.0"},
                "counts": {"R1": 1200},
                "excluded_runs": {"R9": "not 16S by alignment (0.0% of reads matched)"},
                "verdicts": {
                    "R1": {"run_accession": "R1", "target_gene": "16S", "subfragment": "V4"}
                },
                "processing": {
                    "pipeline_version": "0.1.0",
                    "engine": "dada2",
                    "engine_version": "1.38.0",
                    "mode": "asv",
                    "read_source": "merged reads",
                    "chimera_method": "removeBimeraDenovo",
                    "reference": str(reference),
                    "reference_sha256": digest,
                    "sintax_cutoff": 0.8,
                    "filters": {
                        "R1": {
                            "trunc_len": 253,
                            "max_ee": 2.0,
                            "trunc_q": 2,
                            "min_len": 20,
                        }
                    },
                    "tree": {"method": "mafft --auto + fasttree -nt"},
                    "read_filter": {
                        "method": "vsearch --usearch_global",
                        "reads": 1000,
                        "kept": 990,
                        "share": 0.99,
                    },
                },
            }
        )
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.runs.json",
        {"R1": {"run_accession": "R1", "sample_accession": "S1", "library_layout": "PAIRED"}},
    )
    formats.write_json(
        run_dir / "metadata" / "PRJTEST.samples.json",
        {"S1": {"sample_accession": "S1"}},
    )
    (run_dir / "qc").mkdir(parents=True, exist_ok=True)
    formats.write_json(
        run_dir / "qc" / "R1.json",
        {
            "identity": {"call": "16S", "method": "alignment"},
            "gate": {"passed": True, "checks": []},
        },
    )

    write_release(run_dir, tmp_path / "release", dataset_id="PRJTEST", publication_min_reads=1)

    summary = json.loads((tmp_path / "release" / "summary.json").read_text())
    methods = summary["methods"]
    text = methods["text"]
    assert "dada2 1.38.0" in text
    assert "truncated to one length" in text and "253" in text
    assert "expected errors" in text
    assert str(reference) in text and "0.8" in text
    assert "mafft --auto + fasttree -nt" in text
    assert "990 of 1000 reads" in text
    assert "excluded as not 16S" in text
    assert "no model wrote this" in methods["source"]


def test_the_methods_sentence_states_the_truncation_method():
    """The table can be shared-minimum or untruncated, and the release must say which."""
    from ampliconflow.publish.release import truncation_sentence

    filters = {"R1": {"trunc_len": 0, "max_ee": 2.0, "trunc_q": 2, "min_len": 20}}
    varied = truncation_sentence(
        {
            "filters": filters,
            "truncation": {
                "groups": {
                    "study": {
                        "method": "no_truncation_variable_quality",
                        "spread_share": 0.6,
                        "chosen_trunc_len": 0,
                        "alternatives": {"shared_minimum": 100},
                    }
                }
            },
        }
    )
    assert "not truncated" in varied
    assert "100 bases" in varied

    shared = truncation_sentence(
        {
            "filters": {"R1": {**filters["R1"], "trunc_len": 163}},
            "truncation": {
                "groups": {
                    "study": {"method": "shared_minimum", "chosen_trunc_len": 163}
                }
            },
        }
    )
    assert "truncLen 163 bases" in shared


def test_qc_reports_are_keyed_by_run_not_by_file_stem(tmp_path):
    """`SRR1.trimmed.json` on disk must answer for run `SRR1`, or every run looks failed."""
    from ampliconflow.publish.release import _qc_reports_by_run

    qc = tmp_path / "qc"
    qc.mkdir()
    formats.write_json(qc / "SRR1.trimmed.json", {"gate": {"passed": True}})
    formats.write_json(qc / "SRR2.json", {"gate": {"passed": False}})

    reports = _qc_reports_by_run(tmp_path, {"SRR1": str(qc / "SRR1.trimmed.json")})

    assert reports["SRR1"]["gate"]["passed"] is True
    assert "SRR1.trimmed" not in reports
    assert reports["SRR2"]["gate"]["passed"] is False


def test_a_stage_suffix_is_not_part_of_the_release_identity() -> None:
    """A reads directory named PRJNA1288356_trimmed published a dataset of that name."""
    from ampliconflow.sources.local import study_accession_from

    assert study_accession_from("PRJNA1288356_trimmed") == "PRJNA1288356"


def test_manual_metadata_is_merged_by_accession(tmp_path):
    """Hand-collected metadata arrives as a sheet; the release records what it changed."""
    from ampliconflow.publish.release import merge_manual_metadata

    columns = {
        "sample_accession": ["S1", "S2"],
        "collection_date": [None, None],
        "ph": [None, None],
    }
    sheet = tmp_path / "meta.tsv"
    sheet.write_text(
        "sample_accession\tcollection_date\tph\tmetal_ppm\n"
        "S1\t2020-01-01\t7.2\t10\n"
        "S3\t2021-05-05\t6.0\t1\n"
    )

    frame, report = merge_manual_metadata(columns, sheet)

    assert frame["collection_date"] == ["2020-01-01", None]
    assert frame["ph"] == ["7.2", None]
    assert frame["metal_ppm"] == ["10", None]
    assert report["matched"] == 1 and report["unmatched"] == 1
    assert report["columns_added"] == ["metal_ppm"]
    assert report["key"] == "sample_accession"
    assert len(report["sha256"]) == 64


def test_the_metadata_key_can_be_named_explicitly(tmp_path):
    """A sheet keyed on a lab column must be usable without renaming it to an accession."""
    from ampliconflow.publish.release import merge_manual_metadata

    columns = {"sample_accession": ["S1", "S2"], "lab_code": ["JC1", "JC2"], "depth_cm": [None, None]}
    sheet = tmp_path / "meta.tsv"
    sheet.write_text("lab_code\tdepth_cm\nJC2\t30\n")

    frame, report = merge_manual_metadata(columns, sheet, key="lab_code")

    assert report["key"] == "lab_code"
    assert frame["depth_cm"] == [None, "30"]
