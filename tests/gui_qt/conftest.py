"""Fixtures for the Qt GUI tests: run headless (offscreen) with one QApplication."""
import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")

DATA = os.path.join(os.path.dirname(__file__), "..", "data", "Faults_LiDAR.txt")


@pytest.fixture(scope="session")
def qapp():
    from fracpaqpy.gui.qt_app import make_app
    return make_app([])


@pytest.fixture
def window(qapp):
    from fracpaqpy.gui.qt_app import FracPaQWindow
    w = FracPaQWindow()
    w.show()
    qapp.processEvents()
    yield w
    w.pool.waitForDone()
    w.close()
    w.deleteLater()
    qapp.processEvents()


@pytest.fixture(scope="module")
def loaded(qapp):
    """One window with Faults_LiDAR.txt loaded, shared by a module's tests."""
    from fracpaqpy.gui.qt_app import FracPaQWindow
    from fracpaqpy.gui.controller import UNITS
    w = FracPaQWindow()
    w.show()
    # Faults_LiDAR is in metres; permeability needs a length unit (2026-11-21)
    w.widgets["unit"].setCurrentIndex(UNITS.index("m"))
    w.load(os.path.abspath(DATA))
    w.wait_idle()
    assert w.last_error is None, w.last_error
    yield w
    w.pool.waitForDone()
    w.close()
    w.deleteLater()
    qapp.processEvents()
