"""The FracPaQPy logo (2026-11-24): vector wordmark and icon in the window."""
import os

from fracpaqpy.gui import qt_app


def test_logo_files_present():
    for name in (qt_app.WORDMARK, qt_app.ICON, "fracpaqpy_icon_1024.png"):
        assert os.path.isfile(qt_app.resource(name)), name


def test_svg_rendered_at_requested_height(qapp):
    for name, height in ((qt_app.WORDMARK, 46), (qt_app.WORDMARK, 84), (qt_app.ICON, 48)):
        pix = qt_app._scaled_pixmap(name, height, None)
        assert not pix.isNull()
        assert pix.height() == height
    wordmark = qt_app._scaled_pixmap(qt_app.WORDMARK, 100, None)
    assert 4.5 < wordmark.width() / wordmark.height() < 5.3   # the wide panel


def test_window_shows_new_logo(window):
    icon = window.header_icon.pixmap()
    assert not icon.isNull()
    assert abs(icon.height() / icon.devicePixelRatio() - 48) < 1
    assert not window.windowIcon().isNull()


def test_missing_svg_falls_back_to_bitmap(qapp, monkeypatch):
    monkeypatch.setattr(qt_app, "_svg_pixmap", lambda path, height: qt_app.QPixmap())
    pix = qt_app._scaled_pixmap(qt_app.WORDMARK, 46, None)
    assert not pix.isNull()                     # the old FracPaQ bitmap
