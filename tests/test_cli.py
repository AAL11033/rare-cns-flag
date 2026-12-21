import re

import pytest

from rareflag import cli


def _help(argv, capsys) -> str:
    with pytest.raises(SystemExit) as e:
        cli.main(argv)
    assert e.value.code == 0
    return capsys.readouterr().out


def test_help_prints_for_the_program_and_every_command(capsys):
    """argparse formats help texts with %, so a bare percent sign in one crashes --help."""
    top = _help(["--help"], capsys)
    assert "95% confidence intervals" in top
    commands = re.search(r"\{([^}]+)\}", top).group(1).split(",")
    assert {"benchmark", "open-test", "intervals", "smoke"} <= set(commands)
    for c in commands:
        assert c in _help([c, "--help"], capsys)
