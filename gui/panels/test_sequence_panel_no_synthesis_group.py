"""The Sequences tab shows no 'Export for Synthesis' group: nothing on screen offers a feature that opens onto a hold notice."""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from PyQt6.QtWidgets import QApplication, QGroupBox, QPushButton  # noqa: E402

from gui.panels import sequence_panel as sp  # noqa: E402


@pytest.fixture(scope="module")
def app() -> QApplication:
    return QApplication.instance() or QApplication([])


def test_no_synthesis_group_or_vendor_picker_is_on_the_tab(app: QApplication) -> None:
    panel = sp.SequencePanel()
    panel.show()
    titles = [g.title() for g in panel.findChildren(QGroupBox) if g.isVisible()]
    assert not [t for t in titles if "synthesis" in t.lower()], titles
    labels = [b.text() for b in panel.findChildren(QPushButton) if b.isVisible()]
    assert "Export…" not in labels, labels
    assert not (hasattr(panel, "_vendor_combo") and panel._vendor_combo.isVisible())
