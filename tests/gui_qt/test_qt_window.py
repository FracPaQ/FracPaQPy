"""The Qt GUI end to end on Faults_LiDAR.txt: every controller action is
reachable from the window, draws a figure (or a table), and the numbers it
reports match the reference values in CLAUDE.md."""
import os

import pytest
from PySide6.QtWidgets import QMessageBox

from fracpaqpy.gui import controller
from fracpaqpy.gui.qt_app import GROUPS, PlotTab

PLOT_ACTIONS = [a.id for a in controller.ACTIONS if a.id != "summary"]


# ----------------------------------------------------------------- empty state
def test_window_starts_empty_and_disabled(window):
    assert window.windowTitle().startswith("FracPaQPy")
    assert not window.windowIcon().isNull()
    assert window.plots.count() == 0
    assert window.plot_stack.currentIndex() == 0            # placeholder logo
    assert not window.run_btn.isEnabled()
    assert not window.preview_btn.isEnabled()
    assert all(not b.isEnabled() for b in window.plot_buttons.values())
    assert window.browse_btn.isEnabled()


def test_application_name_and_icon(qapp):
    assert qapp.applicationName() == "FracPaQPy"
    assert not qapp.windowIcon().isNull()


def test_controls_cover_all_actions(window):
    """Each controller action has a Plot button and a Run checkbox in one of the
    analysis groups (summary fills the Statistics panel on loading)."""
    assert [g[1] for g in GROUPS] == ["Maps", "Lengths", "Angles", "Fluid flow", "Network"]
    assert set(window.plot_buttons) == set(PLOT_ACTIONS)
    assert set(window.plot_checks) == set(PLOT_ACTIONS)
    groups = {c.property("group") for c in window.plot_checks.values()}
    assert groups == {g[0] for g in GROUPS}


def test_params_round_trip_defaults(window):
    p = window.params()
    for key in ("scale", "hist_bins", "snap_radius", "sigma1", "aperture", "dpi",
                "mle_data", "aperture_mode", "censored", "y_is_north"):
        assert key in p
    assert p["radius"] == "" and p["n_circles"] == ""        # "automatic"
    assert p["mle_data"] == "trace" and p["aperture_mode"] == "constant"
    assert float(p["aperture"]) == 1e-3


# -------------------------------------------------------------------- loading
def test_load_fills_statistics_and_previews(loaded):
    t = loaded.stats_table
    stats = {t.item(r, 0).text(): t.item(r, 1).data(0x0100) for r in range(t.rowCount())}
    assert stats["Traces"] == 214
    assert loaded.path_edit.text() == "Faults_LiDAR.txt"
    assert "trace_map" in loaded.plot_tabs                   # automatic preview
    assert loaded.run_btn.isEnabled()
    assert all(b.isEnabled() for b in loaded.plot_buttons.values())


@pytest.mark.parametrize("action_id", PLOT_ACTIONS)
def test_every_action_through_the_ui(loaded, action_id):
    loaded.plot_buttons[action_id].click()
    loaded.wait_idle()
    assert loaded.last_error is None, loaded.last_error
    if action_id == "graph_metrics":                         # a table, no figure
        assert loaded.result("Network", "Dual nodes") == 214
    else:
        tab = loaded.plot_tabs[action_id]
        assert isinstance(tab, PlotTab)
        assert tab.figure.axes
        assert loaded.plots.currentWidget() is tab


def test_reference_values_in_results_table(loaded):
    for aid in ("node_map", "mle_ccdf", "perm_polar", "graph_metrics"):
        loaded.plot_buttons[aid].click()
        loaded.wait_idle()
    r = loaded.result
    assert (r("Network", "I-nodes"), r("Network", "Y-nodes"), r("Network", "X-nodes")) == \
        (286, 95, 9)
    assert r("Network", "CI") == pytest.approx(0.733, abs=5e-4)
    assert r("Network", "CY") == pytest.approx(0.244, abs=5e-4)
    assert r("Network", "CX") == pytest.approx(0.023, abs=5e-4)
    assert r("Network", "Dual edges") == 85
    assert r("MLE statistics", "xmin") == pytest.approx(18.94, abs=0.01)
    assert r("MLE statistics", "alpha") == pytest.approx(2.40, abs=0.005)
    assert r("Permeability", "K_max") == pytest.approx(1.07e-12, rel=5e-3)
    assert r("Permeability", "K_min") == pytest.approx(9.60e-14, rel=5e-3)
    assert r("Permeability", "Anisotropy K_max/K_min") == pytest.approx(11.2, abs=0.05)
    assert r("Permeability", "tr(F2)") == pytest.approx(0.247, abs=5e-4)
    log = loaded.log.toPlainText()
    assert "I = 286, Y = 95, X = 9" in log
    assert "CI = 0.733, CY = 0.244, CX = 0.023" in log


def test_run_ticked_draws_all_ticked(loaded):
    for c in loaded.plot_checks.values():
        c.setChecked(False)
    loaded._tick_group("angles", True)
    for aid in ("angle_hist", "rose", "crossplot"):
        tab = loaded.plot_tabs.pop(aid, None)
        if tab is not None:
            loaded.plots.removeTab(loaded.plots.indexOf(tab))
    loaded.run_btn.click()
    loaded.wait_idle()
    assert {"angle_hist", "rose", "crossplot"} <= set(loaded.plot_tabs)
    loaded._tick_group("angles", False)


def test_replotting_replaces_the_tab(loaded):
    loaded.plot_buttons["rose"].click()
    loaded.wait_idle()
    n = loaded.plots.count()
    loaded.widgets["rose_equal_area"].setChecked(True)
    loaded.plot_buttons["rose"].click()
    loaded.wait_idle()
    assert loaded.plots.count() == n
    assert "equal-area" in loaded.plot_tabs["rose"].figure.axes[0].get_title()
    loaded.widgets["rose_equal_area"].setChecked(False)


def test_param_error_shows_dialog(loaded, monkeypatch):
    shown = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: shown.append(a[2]))
    loaded.widgets["sigma1"].setValue(10.0)                  # sigma1 < sigma2
    loaded.plot_buttons["slip"].click()
    loaded.wait_idle()
    loaded.widgets["sigma1"].setValue(100.0)
    assert shown and "Sigma 1 must be greater" in shown[0]
    assert loaded.run_btn.isEnabled()                        # not stuck busy


def test_other_errors_go_to_the_log(loaded, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("kaboom")
    monkeypatch.setattr(loaded.session, "run", boom)
    loaded.plot_buttons["ternary"].click()                   # slow: background thread
    loaded.wait_idle()
    assert "ERROR in Ternary plot: kaboom" in loaded.log.toPlainText()
    assert "Traceback" in loaded.log.toPlainText()
    assert loaded.run_btn.isEnabled()
    loaded.last_error = None


# --------------------------------------------------------------------- saving
def test_save_figure_and_open_plots(loaded, tmp_path):
    loaded.plot_buttons["rose"].click()
    loaded.wait_idle()
    loaded.widgets["dpi"].setValue(100)
    out = loaded.save_figure(loaded.plot_tabs["rose"], str(tmp_path / "rose.png"))
    assert os.path.getsize(out) > 0
    saved = loaded.save_open_plots(str(tmp_path))
    assert len(saved) == loaded.plots.count()
    assert all(p.startswith(str(tmp_path / "Run1")) and os.path.isfile(p) for p in saved)


def test_exports(loaded, tmp_path):
    loaded.save_lengths(str(tmp_path))
    loaded.wait_idle()
    loaded.save_intensity(str(tmp_path))
    loaded.wait_idle()
    loaded.save_fit_report(str(tmp_path / "mle.txt"))
    loaded.wait_idle()
    for name in ("trace_lengths.txt", "segment_lengths.txt", "intensity_P21.txt",
                 "density_P20.txt", "mle.txt"):
        assert (tmp_path / name).is_file(), name


def test_run_all(loaded, tmp_path):
    loaded.widgets["dpi"].setValue(60)
    loaded.run_all(str(tmp_path))
    loaded.wait_idle()
    assert loaded.last_error is None, loaded.last_error
    out = tmp_path / "Run1"
    pngs = {p.stem for p in out.glob("*.png")}
    assert pngs == {a for a in PLOT_ACTIONS if a != "graph_metrics"}
    assert (out / "mle_report.txt").is_file()
    loaded.widgets["dpi"].setValue(300)


def test_reload_on_coordinate_change(loaded):
    loaded.widgets["y_is_north"].setChecked(True)
    loaded.wait_idle()
    assert loaded.session.network is not None
    assert loaded.params()["y_is_north"] is True
    loaded.widgets["y_is_north"].setChecked(False)
    loaded.wait_idle()
    assert loaded.last_error is None
