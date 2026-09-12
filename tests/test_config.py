"""Tests for configuration, including the user-settable scratch directory."""

import json
import tempfile

from click.testing import CliRunner

from ampliconflow.cli import main
from ampliconflow.config import Config, resolve_config


def test_tmp_path_defaults_under_system_temp():
    resolved = Config().tmp_path()
    assert resolved.is_dir()
    assert resolved.name == "ampliconflow"
    assert str(resolved).startswith(tempfile.gettempdir())


def test_tmp_path_honours_explicit_directory(tmp_path):
    scratch = tmp_path / "scratch"
    resolved = Config(tmp_dir=scratch).tmp_path()
    assert resolved == scratch
    assert resolved.is_dir()


def test_env_var_sets_default_tmp_dir(monkeypatch, tmp_path):
    monkeypatch.setenv("AMPLICONFLOW_TMP_DIR", str(tmp_path / "env-scratch"))
    config = Config()
    assert config.tmp_dir == tmp_path / "env-scratch"
    assert config.tmp_path() == tmp_path / "env-scratch"


def test_explicit_value_overrides_env(monkeypatch, tmp_path):
    monkeypatch.setenv("AMPLICONFLOW_TMP_DIR", str(tmp_path / "from-env"))
    assert Config(tmp_dir=tmp_path / "explicit").tmp_dir == tmp_path / "explicit"


def test_cli_flag_reaches_config(tmp_path):
    target = tmp_path / "cli-scratch"
    result = CliRunner().invoke(main, ["--tmp-dir", str(target), "config", "show"])
    assert result.exit_code == 0
    assert f"tmp_dir: {target}" in result.output
    assert target.is_dir()


def test_config_show_defaults_to_system_temp():
    result = CliRunner().invoke(main, ["config", "show"])
    assert result.exit_code == 0
    assert "ampliconflow" in result.output
    assert "root:" in result.output


def test_config_file_sets_settings_and_preset(tmp_path):
    config_file = tmp_path / "config.toml"
    config_file.write_text("[settings]\nmax_reads = 750\nthreads = 3\n")
    cfg = resolve_config(config_path=config_file, env={})
    assert cfg.settings.max_reads == 750
    assert cfg.settings.threads == 3
    assert cfg.config_path == config_file


def test_environment_overrides_the_config_file(tmp_path):
    config_file = tmp_path / "config.toml"
    config_file.write_text("[settings]\nmax_reads = 750\n")
    cfg = resolve_config(config_path=config_file, env={"AMPLICONFLOW_MAX_READS": "123"})
    assert cfg.settings.max_reads == 123


def test_file_beats_preset_but_preset_survives(tmp_path):
    config_file = tmp_path / "config.toml"
    config_file.write_text("[settings]\nmax_reads = 900\n")
    cfg = resolve_config(config_path=config_file, preset="fast", env={})
    assert cfg.preset == "fast"
    assert cfg.settings.max_reads == 900  # file wins over the preset
    assert cfg.settings.min_feature_size == 20  # preset value still applies


def test_absent_config_file_is_reported_as_none(tmp_path):
    cfg = resolve_config(config_path=tmp_path / "nope.toml", env={})
    assert cfg.config_path is None


def test_cli_lists_presets_and_suggests():
    runner = CliRunner()
    listed = runner.invoke(main, ["config", "presets"])
    assert listed.exit_code == 0
    assert "balanced" in listed.output and "auto" in listed.output
    suggested = runner.invoke(main, ["config", "suggest"])
    assert suggested.exit_code == 0
    assert "suggested preset:" in suggested.output


def test_preset_flag_reaches_show():
    result = CliRunner().invoke(main, ["--preset", "fast", "config", "show"])
    assert result.exit_code == 0
    assert "preset: fast" in result.output
    assert "min_feature_size: 20" in result.output


def test_config_show_json():
    result = CliRunner().invoke(main, ["--json", "config", "show"])
    assert result.exit_code == 0
    payload = json.loads(result.output)
    assert "settings" in payload
    assert payload["preset"]
