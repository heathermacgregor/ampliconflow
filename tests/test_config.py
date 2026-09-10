"""Tests for configuration, including the user-settable scratch directory."""

import tempfile

from click.testing import CliRunner

from ampliconflow.cli import main
from ampliconflow.config import Config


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
