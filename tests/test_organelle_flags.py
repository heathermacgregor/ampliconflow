"""Organelles are marked, never removed, so the counts stay auditable."""

from __future__ import annotations

from ampliconflow.publish.release import organelle_of


def test_chloroplast_named_at_class_is_marked() -> None:
    record = {"phylum": "Cyanobacteria", "class": "Chloroplast", "genus": None}
    assert organelle_of(record) == "chloroplast"


def test_mitochondria_named_at_family_is_marked() -> None:
    record = {"phylum": "Proteobacteria", "class": "Alphaproteobacteria",
              "family": "Mitochondria"}
    assert organelle_of(record) == "mitochondria"


def test_the_assignment_text_alone_is_enough() -> None:
    record = {"phylum": None, "assignment": "k__Fungi;p__Ascomycota;g__Mitochondria"}
    assert organelle_of(record) == "mitochondria"


def test_an_ordinary_taxon_is_left_alone() -> None:
    assert organelle_of({"phylum": "Ascomycota", "genus": "Fusarium"}) == ""
    assert organelle_of({"phylum": "Chloroflexi", "genus": None}) == ""  # not a chloroplast
