# build-ok: pins the window title wording to the landing-page tagline
"""The main window title names what the app is: a sequence editor and design toolkit."""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PyQt6.QtWidgets import QApplication  # noqa: E402

from gui import main_window as mw  # noqa: E402


def test_window_title_uses_the_tagline_words() -> None:
    _app = QApplication.instance() or QApplication([])
    title = mw.MainWindow(check_updates=False).windowTitle()
    assert "Sequence Editor and Design Toolkit" in title
    assert "gene editing" not in title.lower()
