"""Dave's feedback (2026-11-20): Run controls in the lower left under a scrolling
Statistics panel, and a progress bar for slow steps such as the graphs."""
import os
import time

import networkx as nx
import numpy as np

from fracpaqpy.analysis.network import build_graph, classify_nodes
from fracpaqpy.core.io import load_node_file
from fracpaqpy.gui.controller import DEFAULTS, Session

DATA = os.path.join(os.path.dirname(__file__), "..", "data", "Faults_LiDAR.txt")


# ----------------------------------------------------------- analysis layer
def test_build_graph_progress_reports_and_keeps_result():
    net = classify_nodes(load_node_file(DATA))
    plain = build_graph(net)
    calls = []
    G = build_graph(net, progress=lambda done, total: calls.append((done, total)))
    assert nx.utils.graphs_equal(plain, G)
    assert calls[-1] == (net.n_traces, net.n_traces)
    done = [c[0] for c in calls]
    assert done == sorted(done) and all(t == net.n_traces for _, t in calls)
    assert 2 <= len(calls) <= 402                        # throttled to ~200-400 reports


def test_session_run_reports_stages():
    s = Session()
    s.load(os.path.abspath(DATA), dict(DEFAULTS))
    steps = []
    s.run("primal_graph", dict(DEFAULTS), step=lambda *a: steps.append(a))
    texts = [t for t, _, _ in steps]
    assert texts[0] == "Primal graph"
    assert "Classifying I/Y/X nodes" in texts
    assert "Building the primal graph" in texts
    counted = [(d, n) for t, d, n in steps if t == "Building the primal graph (traces)"]
    assert counted and counted[-1] == (214, 214)
    assert texts[-1] == "Drawing the plot"
    assert s._step is None                               # cleared after the action
    # Cached on the second run: no stage messages, only the action itself.
    again = []
    s.run("primal_graph", dict(DEFAULTS), step=lambda *a: again.append(a))
    assert [t for t, _, _ in again] == ["Primal graph"]


# -------------------------------------------------------------------- window
def _ancestors(widget):
    while widget is not None:
        yield widget
        widget = widget.parentWidget()


def test_run_controls_sit_lower_left_under_statistics(window):
    left = window.stats_table.parentWidget().parentWidget()      # the left column
    for w in (window.run_btn, window.tag_edit, window.format_combo, window.widgets["dpi"],
              window.progress):
        assert left in list(_ancestors(w)), w
        assert window.pages not in list(_ancestors(w))
    stats_y = window.stats_table.mapTo(window, window.stats_table.rect().topLeft()).y()
    run_y = window.run_btn.mapTo(window, window.run_btn.rect().topLeft()).y()
    assert run_y > stats_y


def test_progress_panel_fraction_busy_and_finished(window):
    window._task = {"label": "Primal graph", "t0": time.monotonic() - 75,
                    "action": None, "step": None}
    window._show_progress()
    assert window.progress.maximum() == 0                         # busy bar: no fraction yet
    assert window.elapsed_label.text() == "1 min 15 s"
    window._task["step"] = ("Building the primal graph (traces)", 1000, 4000)
    window._show_progress()
    assert window.progress.maximum() == 1000 and window.progress.value() == 250
    assert "1000 of 4000" in window.task_label.text()
    # Several actions: overall fraction combines the action and its step.
    window._task["action"] = (1, 4, "Primal graph")
    window._show_progress()
    assert window.progress.value() == round(1000 * (1 + 0.25) / 4)
    window._task = None


def test_slow_action_shows_finished_message(loaded):
    loaded.run_actions(["primal_graph"])
    loaded.wait_idle()
    assert loaded.last_error is None
    assert loaded.task_label.text().startswith("Primal graph: finished in")
    assert loaded.progress.maximum() == 1 and loaded.elapsed_label.text() == ""
