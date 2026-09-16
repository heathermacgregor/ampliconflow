"""Tests for the legacy workflow_16s h5ad importer and the producer label it sets."""

import json
from importlib.metadata import version

import anndata as ad
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp

from ampliconflow.errors import ConfigError
from ampliconflow.publish import legacy as legacy_module
from ampliconflow.publish import write_release
from ampliconflow.publish.legacy import (
    LEGACY_PRODUCER,
    dataset_id_for,
    import_legacy_h5ad,
)
from ampliconflow.publish.validate import validate_release
from ampliconflow.table import qiime_taxonomy


def _legacy_h5ad(tmp_path, name="PRJTEST.ILLUMINA.PAIRED.V4.h5ad"):
    matrix = sp.csr_matrix(np.array([[5, 0, 3], [0, 7, 0]], dtype=np.int32))
    obs = pd.DataFrame(
        {
            "run_accession": ["DRR1", "DRR2"],
            "sample_accession": ["SAMD1", "SAMD1"],
            "instrument_model": ["Illumina MiSeq", "Illumina MiSeq"],
            "library_layout": ["PAIRED", "PAIRED"],
            "read_count": [100, 200],
            "predicted_region": ["V4", "V4"],
            "lat": ["35.58", "35.58"],
            "lon": ["135.87", "135.87"],
            "environment_biome": ["meromictic lake biome"] * 2,
            "collection_date": ["2018-01-23"] * 2,
        },
        index=["DRR1", "DRR2"],
    )
    var = pd.DataFrame(
        {
            "Taxon": [
                "d__Bacteria; p__Pseudomonadota; g__Escherichia",
                "d__Bacteria; p__Bacillota; g__Bacillus",
                "d__Bacteria; p__Pseudomonadota; g__Pseudomonas",
            ],
            "sequence": ["ACGT", "ACGA", "ACGG"],
        },
        index=["aaa", "bbb", "ccc"],
    )
    path = tmp_path / name
    ad.AnnData(X=matrix, obs=obs, var=var).write_h5ad(path)
    return path


def test_qiime_taxonomy_becomes_sintax():
    assert (
        qiime_taxonomy("d__Bacteria; p__Chloroflexi; c__Anaerolineae; g__uncultured")
        == "d:Bacteria,p:Chloroflexi,c:Anaerolineae,g:uncultured"
    )
    assert qiime_taxonomy("Unassigned") == ""
    assert qiime_taxonomy("d__Bacteria; p__Bacillota; g__") == "d:Bacteria,p:Bacillota"


def test_import_writes_a_run_directory(tmp_path):
    h5ad = _legacy_h5ad(tmp_path)
    out = tmp_path / "run"
    summary = import_legacy_h5ad(h5ad, out)

    assert summary["study_accession"] == "PRJTEST"
    assert summary["dataset_id"] == "PRJTEST-V4"
    assert summary["runs"] == 2
    assert summary["samples"] == 1
    assert summary["features"] == 3
    assert summary["reads"] == 15
    assert summary["producer"] == LEGACY_PRODUCER

    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["producer"] == LEGACY_PRODUCER
    assert manifest["dataset_id"] == "PRJTEST-V4"
    assert manifest["study_accession"] == "PRJTEST"
    assert manifest["tool_versions"]["workflow_16s"] == "de25d93"
    assert manifest["counts"] == {"DRR1": 8, "DRR2": 7}
    for expected in (
        "table/counts.parquet",
        "metadata/PRJTEST.runs.json",
        "metadata/PRJTEST.samples.json",
    ):
        assert (out / expected).exists(), expected


def test_import_guards_against_a_compendium(tmp_path, monkeypatch):
    h5ad = _legacy_h5ad(tmp_path)
    monkeypatch.setattr(legacy_module, "MAX_CELLS", 3)
    try:
        import_legacy_h5ad(h5ad, tmp_path / "run")
    except ConfigError as error:
        assert "compendium" in str(error)
    else:  # pragma: no cover - the call must raise
        raise AssertionError("expected ConfigError")


def test_publish_labels_the_old_pipeline(tmp_path):
    h5ad = _legacy_h5ad(tmp_path)
    run_dir = tmp_path / "run"
    import_legacy_h5ad(h5ad, run_dir)
    out = tmp_path / "release"

    # the fixture's counts are tiny, and the depth floor excludes what it cannot carry
    manifest = write_release(run_dir, out, publication_min_reads=1)
    assert manifest["producer"] == LEGACY_PRODUCER
    # the data were not made by this pipeline, so the version is the producer's
    assert manifest["pipeline_version"] == LEGACY_PRODUCER
    assert manifest["published_with"] == version("ampliconflow")
    assert manifest["dataset_id"] == "PRJTEST-V4"
    assert manifest["study_accession"] == "PRJTEST"
    assert manifest["counts"] == {"studies": 1, "samples": 1, "runs": 2, "features": 3, "reads": 15}

    summary = json.loads((out / "summary.json").read_text())
    assert summary["producer"] == LEGACY_PRODUCER

    runs = pq.read_table(out / "runs.parquet").to_pydict()
    assert runs["region"] == ["V4", "V4"]
    assert runs["target_gene"] == ["16S", "16S"]
    assert runs["sample_accession"] == ["SAMD1", "SAMD1"]
    assert runs["instrument_model"] == ["Illumina MiSeq", "Illumina MiSeq"]

    features = pq.read_table(out / "features.parquet").to_pydict()
    assert features["genus"] == ["Escherichia", "Bacillus", "Pseudomonas"]
    assert features["phylum"] == ["Pseudomonadota", "Bacillota", "Pseudomonadota"]
    assert features["sequence_hash"][0] is not None

    samples = pq.read_table(out / "samples.parquet").to_pydict()
    assert samples["sample_accession"] == ["SAMD1"]
    assert samples["geo_source"] == ["metadata"]
    assert samples["latitude"] == [35.58]
    assert samples["environment_term"] == ["meromictic lake biome"]

    assert (out / "sequences" / "PRJTEST-V4.fasta.gz").exists()


def test_dataset_id_disambiguates_two_files_of_one_study(tmp_path):
    first = _legacy_h5ad(tmp_path, name="PRJTEST.ILLUMINA.PAIRED.V4.h5ad")
    # a lone file keeps the plain study-region id
    assert dataset_id_for(first) == "PRJTEST-V4"
    second = _legacy_h5ad(tmp_path, name="PRJTEST.PAIRED.ILLUMINA.V4.h5ad")
    ids = {dataset_id_for(first), dataset_id_for(second)}
    assert len(ids) == 2
    assert all(identifier.startswith("PRJTEST-V4") for identifier in ids)


def test_validator_reports_a_tampered_release(tmp_path):
    run_dir = _legacy_h5ad(tmp_path)
    import_legacy_h5ad(run_dir, tmp_path / "run")
    out = tmp_path / "release"
    write_release(tmp_path / "run", out)
    # write_release validates its own output
    assert validate_release(out) == []

    (out / "samples.parquet").unlink()
    problems = validate_release(out)
    assert any("samples.parquet" in problem for problem in problems)
    assert any("is missing" in problem for problem in problems)
