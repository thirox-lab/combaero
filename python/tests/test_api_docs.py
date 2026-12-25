"""The code blocks of docs/API_PYTHON.md call what exists, with arguments it takes.

A block may be a fragment: a name the reader brings (`net`, `runner`, a file)
stops it, and that is no error, nor is `...` for arguments left out. A wrong function, argument, attribute or value
is. The orifice section printed arguments that no function took, and whoever
wrote code from it copied them.
"""

from __future__ import annotations

import contextlib
import io
import re
import textwrap
import warnings
from pathlib import Path

import pytest

DOC = Path(__file__).resolve().parents[2] / "docs" / "API_PYTHON.md"
PRELUDE = """
import math
import numpy as np
import combaero, combaero as cb
from combaero.heat_transfer import *
from combaero.network import *
from combaero.network.pressure_loss import *
air = X = X_air = cb.species.dry_air()
Y = Y_air = cb.species.dry_air_mass()
"""


def _blocks() -> list[tuple[int, str]]:
    text = DOC.read_text(encoding="utf-8")
    found = re.finditer(r"^([ ]*)```python\n(.*?)^[ ]*```", text, re.M | re.S)
    return [(text.count("\n", 0, m.start()) + 1, textwrap.dedent(m[2])) for m in found]


BLOCKS = _blocks()


def test_the_document_has_its_blocks() -> None:
    assert len(BLOCKS) > 100


@pytest.mark.parametrize(("line", "code"), BLOCKS, ids=[f"line{n}" for n, _ in BLOCKS])
def test_a_block_calls_what_exists(line: int, code: str, tmp_path: Path) -> None:
    program = compile(code, f"API_PYTHON.md:{line}", "exec")
    if re.search(r"[(,]\s*\.\.\.", code):
        return
    names: dict[str, object] = {"__name__": "__doc_block__"}
    exec(PRELUDE, names)  # noqa: S102
    with (
        contextlib.chdir(tmp_path),
        contextlib.redirect_stdout(io.StringIO()),
        warnings.catch_warnings(),
        contextlib.suppress(NameError, FileNotFoundError),
    ):
        warnings.simplefilter("ignore")
        exec(program, names)  # noqa: S102
