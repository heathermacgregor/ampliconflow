from click.testing import CliRunner

from ampliconflow import __version__
from ampliconflow.cli import main


def test_help_lists_verbs():
    res = CliRunner().invoke(main, ["--help"])
    assert res.exit_code == 0
    for verb in ("find", "run", "analyze", "status", "cache", "refs"):
        assert verb in res.output


def test_version():
    res = CliRunner().invoke(main, ["--version"])
    assert res.exit_code == 0
    assert __version__ in res.output
