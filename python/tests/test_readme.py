"""The README's Python runs and prints what the README says."""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import pytest

README = Path(__file__).resolve().parents[2] / "README.md"
BLOCK = re.compile(r"```python\n(.*?)```\n\n```text\n(.*?)```", re.S)
SHOWN = BLOCK.findall(README.read_text(encoding="utf-8"))


def test_every_python_block_shows_its_output() -> None:
    text = README.read_text(encoding="utf-8")
    assert len(SHOWN) == text.count("```python") > 0


@pytest.mark.parametrize(("code", "output"), SHOWN)
def test_the_readme_prints_what_it_says(code: str, output: str, tmp_path: Path) -> None:
    # Away from the checkout, as a user would: only the installed package.
    run = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=tmp_path, check=False
    )
    assert run.returncode == 0, run.stderr
    assert run.stdout == output
