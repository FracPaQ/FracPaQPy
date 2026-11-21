#!/usr/bin/env python3
"""Regenerate docs/gui_screenshots/ from the Qt GUI, headless, on Faults_LiDAR.txt:

    python tools/gui_screenshots.py
"""
import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from fracpaqpy.gui.controller import UNITS  # noqa: E402
from fracpaqpy.gui.qt_app import FracPaQWindow, GROUPS, make_app  # noqa: E402

OUT = ROOT / "docs" / "gui_screenshots"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    app = make_app([])
    w = FracPaQWindow()
    w.resize(1500, 940)
    w.show()
    app.processEvents()

    def shot(name, group=None, action=None):
        if group is not None:
            w.group_buttons.button([g[0] for g in GROUPS].index(group)).click()
        if action is not None:
            w.plot_buttons[action].click()
            w.wait_idle()
            w.plots.setCurrentWidget(w.plot_tabs[action])
        app.processEvents()
        w.grab().save(str(OUT / name))
        print(OUT / name)

    shot("01_empty.png")
    # Faults_LiDAR is in metres; the K plots need a length unit (2026-11-21)
    w.widgets["unit"].setCurrentIndex(UNITS.index("m"))
    w.load(str(ROOT / "tests" / "data" / "Faults_LiDAR.txt"))
    w.wait_idle()
    shot("02_loaded_trace_map.png", "maps")
    shot("03_node_map.png", "network", "node_map")
    w.plot_buttons["graph_metrics"].click()
    w.wait_idle()
    shot("04_rose_diagram.png", "angles", "rose")
    w.plot_buttons["mle_ccdf"].click()
    w.wait_idle()
    shot("05_permeability.png", "flow", "perm_summary")
    shot("06_slip_tendency_rose.png", "geomech", "slip_rose")


if __name__ == "__main__":
    main()
