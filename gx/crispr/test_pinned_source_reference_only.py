# build-ok: shows the pinned upstream file is read as bytes and never imported
"""The pinned CRISPOR file is reference text, not a module.

Its upstream source imports a companion file that is no longer in the corpus, and it
is Python 2, so the pinned file must never be imported or executed:
the oracle only reads it as text and cuts the hit-score table out of it.
"""

from __future__ import annotations

import ast
import importlib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PINNED = REPO / "gx" / "corpus" / "crispr" / "crispor-v3.1.py"


def test_pinned_file_parses_as_text_and_carries_the_anchors_the_oracle_reads() -> None:
    text = PINNED.read_text()
    # Upstream is Python 2 (print statements): it cannot be imported by this interpreter.
    assert 'print "' in text
    for anchor in ("hitScoreM = ", "def calcHitScore(string1,string2):", "def calcMitGuideScore(hitSum):"):
        assert anchor in text


def test_oracle_imports_and_nothing_imports_the_pinned_file() -> None:
    importlib.import_module("crispr_oracle")
    for path in REPO.rglob("*.py"):
        if ".git" in path.parts or "node_modules" in path.parts or path == PINNED:
            continue
        for node in ast.walk(ast.parse(path.read_text(errors="ignore"))):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            assert not any(n.startswith("crispor") for n in names), f"{path} imports {names}"
