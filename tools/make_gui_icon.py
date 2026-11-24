#!/usr/bin/env python3
"""Build the GUI application icon (fracpaqpy/gui/resources/fracpaqpy_icon_1024.png)
from the vector icon fracpaqpy_icon.svg: render it with Qt's SVG renderer
(what the GUI itself uses) inside a transparent margin, as macOS Dock icons
expect.  Re-run this whenever the SVG changes:

    QT_QPA_PLATFORM=offscreen python tools/make_gui_icon.py [path/to/icon.svg]

The SVG already draws its own rounded tile, so no tile is added here.
"""
import sys
from pathlib import Path

RES = Path(__file__).resolve().parents[1] / "fracpaqpy" / "gui" / "resources"
SIZE = 1024
MARGIN = 100           # transparent margin round the tile (Apple grid ~ 10 %)


def main(src=RES / "fracpaqpy_icon.svg"):
    from PySide6.QtCore import QRectF, Qt
    from PySide6.QtGui import QGuiApplication, QImage, QPainter
    from PySide6.QtSvg import QSvgRenderer

    app = QGuiApplication.instance() or QGuiApplication([])  # noqa: F841
    renderer = QSvgRenderer(str(src))
    if not renderer.isValid():
        sys.exit(f"cannot read {src}")
    icon = QImage(SIZE, SIZE, QImage.Format_ARGB32)
    icon.fill(Qt.transparent)
    painter = QPainter(icon)
    painter.setRenderHint(QPainter.Antialiasing)
    renderer.render(painter, QRectF(MARGIN, MARGIN, SIZE - 2 * MARGIN, SIZE - 2 * MARGIN))
    painter.end()
    out = RES / "fracpaqpy_icon_1024.png"
    icon.save(str(out))
    print(f"wrote {out}")


if __name__ == "__main__":
    main(*sys.argv[1:2])
