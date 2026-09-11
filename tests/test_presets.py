"""Tests for machine detection, presets and quality warnings (no run needed)."""

from __future__ import annotations

import pytest

from ampliconflow import advice, presets, resources
from ampliconflow.config import Settings
from ampliconflow.errors import ConfigError

GIB = 1024**3


def test_suggest_preset_follows_the_machine() -> None:
    assert resources.suggest_preset(resources.Machine(16, 32 * GIB)) == "thorough"
    assert resources.suggest_preset(resources.Machine(4, 16 * GIB)) == "balanced"
    assert resources.suggest_preset(resources.Machine(2, 4 * GIB)) == "small-machine"
    assert resources.suggest_preset(resources.Machine(1, None)) == "small-machine"


def test_suggest_threads_leaves_a_core_and_caps() -> None:
    assert resources.suggest_threads(resources.Machine(1)) == 1
    assert resources.suggest_threads(resources.Machine(4)) == 3
    assert resources.suggest_threads(resources.Machine(64)) == resources.MAX_AUTO_THREADS


def test_auto_resolves_against_the_machine() -> None:
    resolved = presets.resolve("auto", resources.Machine(2, 4 * GIB))
    assert resolved.name == "auto"
    assert resolved.settings["threads"] == 1
    assert resolved.settings["max_reads"] == 1_000


def test_unknown_preset_raises() -> None:
    with pytest.raises(ConfigError):
        presets.resolve("nope")


def test_balanced_has_no_warnings() -> None:
    assert advice.warnings_for(Settings(), resources.Machine(16, 32 * GIB)) == []


def test_fast_preset_flags_quality_loss() -> None:
    settings = Settings().model_copy(update=presets.resolve("fast").settings)
    codes = {w.code for w in advice.warnings_for(settings, resources.Machine(16, 32 * GIB))}
    assert "TB001" in codes  # min_feature_size 20 discards rare ASVs


def test_warning_rules_fire() -> None:
    settings = Settings(max_reads=50, do_trim=False, engine="vsearch")
    codes = {w.code for w in advice.warnings_for(settings, resources.Machine(2))}
    assert {"QC001", "TR001", "TB003"} <= codes


def test_oversubscription_warns() -> None:
    settings = Settings(threads=8)
    codes = {w.code for w in advice.warnings_for(settings, resources.Machine(2))}
    assert "RS001" in codes
