from datetime import date

from ampliconflow.models import DataSource, GeoSource, Sample, SelectionSet, Study


def test_study_and_sample_roundtrip():
    study = Study(accession="PRJEB21351", source=DataSource.ENA, sample_count=1)
    sample = Sample(
        accession="SAMEA1",
        study_accession="PRJEB21351",
        latitude=48.3,
        longitude=-1.1,
        geo_source=GeoSource.METADATA,
    )
    sel = SelectionSet(
        query={"region": "V4"},
        created_at=date(2026, 9, 9),
        studies=[study],
        samples=[sample],
    )
    assert sel.samples[0].geo_source == GeoSource.METADATA
    assert sel.model_dump()["studies"][0]["accession"] == "PRJEB21351"
