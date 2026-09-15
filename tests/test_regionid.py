"""Region identification: the decision rules, and the refusals to decide.

A wrong region label is worse than an absent one, so most of these tests assert that the
code says `unknown` and shows why, rather than picking a winner.
"""

from pathlib import Path

from ampliconflow.qc.regionid import (
    DATABASE,
    FULL_LENGTH,
    PRIMERS,
    RegionCall,
    call_from_databases,
    measure_regions,
    resolve_region,
)


def test_a_clear_winner_is_called_with_its_evidence():
    call = call_from_databases({"V1-V3": 0.02, "V3-V4": 0.03, "V3-V5": 0.04, "V4": 0.93})
    assert call.region == "V4" and call.source == DATABASE and call.known
    assert call.confidence == 0.93
    assert call.evidence[0].region == "V4"          # strongest evidence first
    assert "93.0% of reads hit the V4 database" in call.note


def test_two_databases_close_together_are_not_decided():
    call = call_from_databases({"V3-V4": 0.71, "V4": 0.62, "V1-V3": 0.01, "V3-V5": 0.02})
    assert call.region is None and call.source != DATABASE
    assert "V3-V4 71.0% is within 20% of V4 62.0%" in call.note
    assert len(call.evidence) == 4                  # every rate is kept, not just the winner


def test_nothing_above_the_floor_is_unknown_not_a_guess():
    call = call_from_databases({"V4": 0.31, "V3-V4": 0.28})
    assert call.region is None
    assert "no database reached 50% of reads" in call.note
    assert "best V4 31.0%" in call.note


def test_every_database_hit_means_full_length_not_the_top_scorer():
    call = call_from_databases({"V1-V3": 0.62, "V3-V4": 0.88, "V3-V5": 0.79, "V4": 0.95})
    assert call.region == FULL_LENGTH and call.source == DATABASE
    assert "full-length amplicon" in call.note


def test_no_measurements_is_unknown():
    call = call_from_databases({})
    assert call.region is None and call.evidence == ()
    assert "no region database was measured" in call.note


def test_primers_win_and_a_disagreement_is_recorded_not_hidden():
    database = call_from_databases({"V4": 0.9, "V3-V4": 0.05})
    call = resolve_region("V3-V4", database)
    assert call.region == "V3-V4" and call.source == PRIMERS and call.confidence == 1.0
    assert call.conflict == "primers say V3-V4, database says V4"
    assert "primers kept" in call.note
    assert call.evidence == database.evidence       # the database evidence is still attached


def test_primers_fill_a_gap_left_by_an_undecided_database():
    call = resolve_region("V4", call_from_databases({"V4": 0.2}))
    assert call.region == "V4" and call.source == PRIMERS and call.conflict is None


def test_the_database_speaks_when_the_primers_are_silent():
    database = call_from_databases({"V4": 0.93, "V3-V4": 0.02})
    call = resolve_region(None, database)
    assert call is database or (call.region == "V4" and call.source == DATABASE)


def test_measure_regions_aligns_against_every_database(tmp_path: Path):
    """The runner is faked: one `.uc` per database, with a real hit count behind the rate."""
    from ampliconflow.qc.regionid import REGION_DATABASES

    rates = {"V1-V3": 1, "V3-V4": 2, "V3-V5": 3, "V4": 97}
    reads = tmp_path / "reads.fasta"
    reads.write_text(">r1\nACGT\n")
    seen: list[str] = []
    by_stem = {database: region for region, database in REGION_DATABASES.items()}

    def runner(argv: list[str]) -> tuple[int, str, str]:
        database = Path(argv[argv.index("--db") + 1])
        out = Path(argv[argv.index("--uc") + 1])
        seen.append(database.stem)
        hits = rates[by_stem[database.stem]]          # the fake db name is the real one
        out.write_text("".join(f"H\t{i}\n" for i in range(hits))
                       + "".join(f"N\t{i}\n" for i in range(100 - hits)))
        return 0, "", ""

    databases = {region: f"/refs/{REGION_DATABASES[region]}.udb" for region in rates}
    call = measure_regions(reads, databases=databases, runner=runner)
    assert sorted(seen) == ["gsr-v1-v3", "gsr-v3-v4", "gsr-v3-v5", "gsr-v4"]
    assert call.region == "V4" and call.source == DATABASE
    assert round(call.confidence, 2) == 0.97
    assert {item.region for item in call.evidence} == set(rates)
    assert all(item.reads == 100 for item in call.evidence)
    assert call.evidence[0].region == "V4" and call.evidence[0].database.endswith("gsr-v4.udb")


def test_the_call_serializes_for_the_release(tmp_path: Path):
    call = resolve_region("V4", call_from_databases({"V4": 0.93, "V3-V4": 0.02}))
    payload = call.as_dict()
    assert payload["region"] == "V4" and payload["source"] == PRIMERS
    assert payload["evidence"][0]["region"] == "V4"
    assert RegionCall(None).as_dict()["source"] == "none"
