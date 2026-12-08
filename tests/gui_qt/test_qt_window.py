"""The Qt GUI end to end on Faults_LiDAR.txt: every controller action is
reachable from the window, draws a figure (or a table), and the numbers it
reports match the Faults_LiDAR.txt reference values."""
import os

import numpy as np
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
    assert [g[1] for g in GROUPS] == ["Maps", "Lengths", "Angles", "Network",
                                      "Geomechanics", "Fluid flow"]
    group_of = {aid: c.property("group") for aid, c in window.plot_checks.items()}
    assert {group_of[a] for a in ("p21", "p20", "scan_circles", "node_map")} == {"network"}
    assert {group_of[a] for a in ("slip", "dilation", "slip_rose", "dilation_rose")} == \
        {"geomech"}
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
        assert loaded.result("Network", "Dual n_nodes") == 214   # set by graph_metrics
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
        (286, 142, 0)                    # Y counted per trace end (2026-11-21)
    assert r("Network", "CI") == pytest.approx(0.668, abs=5e-4)
    assert r("Network", "CY") == pytest.approx(0.332, abs=5e-4)
    assert r("Network", "CX") == 0.0
    # set by graph_metrics itself ("Dual edges" comes only from the dual
    # graph plots, so it depended on an earlier test having drawn one)
    assert r("Network", "Dual n_edges") == 85
    assert r("MLE statistics", "xmin") == pytest.approx(18.94, abs=0.01)
    assert r("MLE statistics", "alpha") == pytest.approx(2.40, abs=0.005)
    assert r("Permeability", "K_max") == pytest.approx(1.07e-12, rel=5e-3)
    assert r("Permeability", "K_min") == pytest.approx(9.60e-14, rel=5e-3)
    assert r("Permeability", "Anisotropy K_max/K_min") == pytest.approx(11.2, abs=0.05)
    assert r("Permeability", "tr(F2)") == pytest.approx(0.247, abs=5e-4)
    log = loaded.log.toPlainText()
    assert "I = 286, Y = 142, X = 0" in log
    assert "CI = 0.668, CY = 0.332, CX = 0.000" in log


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


def test_run_all_pdf(loaded, tmp_path):
    loaded.format_combo.setCurrentIndex(loaded.format_combo.findData("pdf"))
    loaded.run_all(str(tmp_path))
    loaded.wait_idle()
    loaded.format_combo.setCurrentIndex(0)
    assert loaded.last_error is None, loaded.last_error
    pdfs = {p.stem for p in (tmp_path / "Run1").glob("*.pdf")}
    assert pdfs == {a for a in PLOT_ACTIONS if a != "graph_metrics"}


def test_reload_on_coordinate_change(loaded):
    loaded.widgets["y_is_north"].setChecked(True)
    loaded.wait_idle()
    assert loaded.session.network is not None
    assert loaded.params()["y_is_north"] is True
    loaded.widgets["y_is_north"].setChecked(False)
    loaded.wait_idle()
    assert loaded.last_error is None


# ------------------------------------------------- keep previous / formats
def test_keep_previous_plots(loaded):
    loaded.keep_previous.setChecked(False)
    loaded.plot_buttons["crossplot"].click()
    loaded.wait_idle()
    n = loaded.plots.count()
    first = loaded.plot_tabs["crossplot"]
    loaded.keep_previous.setChecked(True)
    loaded.plot_buttons["crossplot"].click()
    loaded.wait_idle()
    assert loaded.plots.count() == n + 1
    second = loaded.plot_tabs["crossplot"]
    assert second is not first and second.serial == 2
    assert loaded.plots.tabText(loaded.plots.indexOf(second)).endswith("#2")
    assert loaded.plots.indexOf(second) == loaded.plots.indexOf(first) + 1
    loaded._close_plot(loaded.plots.indexOf(second))      # back to the first one
    assert loaded.plot_tabs["crossplot"] is first
    loaded.keep_previous.setChecked(False)


@pytest.mark.parametrize("ext", ["png", "tiff", "pdf"])
def test_save_figure_formats(loaded, tmp_path, ext):
    loaded.plot_buttons["rose"].click()
    loaded.wait_idle()
    loaded.widgets["dpi"].setValue(72)
    path = loaded.save_figure(loaded.plot_tabs["rose"], str(tmp_path / f"rose.{ext}"))
    head = open(path, "rb").read(4)
    assert head in {"png": [b"\x89PNG"], "tiff": [b"II*\x00", b"MM\x00*"],
                    "pdf": [b"%PDF"]}[ext]


def test_open_plots_use_chosen_format(loaded, tmp_path):
    loaded.format_combo.setCurrentIndex(loaded.format_combo.findData("pdf"))
    saved = loaded.save_open_plots(str(tmp_path))
    loaded.format_combo.setCurrentIndex(0)
    assert saved and all(p.endswith(".pdf") for p in saved)


def test_buttons_in_pages_do_their_job(loaded, tmp_path, monkeypatch):
    """The group pages' extra buttons call their savers (not with clicked's bool)."""
    from PySide6.QtWidgets import QFileDialog, QPushButton
    target = str(tmp_path / "report.txt")
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (target, ""))
    button = next(b for b in loaded.findChildren(QPushButton)
                  if b.text() == "Save fit report...")
    button.click()
    loaded.wait_idle()
    assert os.path.isfile(target)


# ----------------------------------------------------------- geomechanics
def test_stress_must_be_positive(loaded):
    assert loaded.widgets["sigma2"].minimum() > 0
    p = loaded.params()
    p["sigma2"] = 0.0
    with pytest.raises(controller.ParamError, match="Sigma 2"):
        loaded.session.run("slip", p)
    p["sigma2"], p["sigma1"] = 50.0, -5.0
    with pytest.raises(controller.ParamError, match="Sigma 1"):
        loaded.session.run("dilation", p)


def test_lambda_between_0_and_1(loaded):
    assert loaded.widgets["connectivity"].maximum() == 1.0
    p = loaded.params()
    p["connectivity"] = 1.5
    with pytest.raises(controller.ParamError, match="between 0 and 1"):
        loaded.session.run("perm_polar", p)


@pytest.mark.parametrize("kind", ["slip", "dilation"])
def test_tendency_rose_colours_match_map(loaded, kind):
    """Each petal is coloured by the mean tendency of its segments, on the
    map's colour scale (viridis, 0-1)."""
    import matplotlib as mpl
    import numpy as np
    loaded.plot_buttons[f"{kind}_rose"].click()
    loaded.wait_idle()
    fig = loaded.plot_tabs[f"{kind}_rose"].figure
    ax = fig.axes[0]
    g = loaded.session.geomech(loaded.params())
    values = g.slip_tendency_norm if kind == "slip" else g.dilation_tendency
    n_bins = loaded.widgets["rose_bins"].value()
    ang = np.concatenate([g.segment_angles, g.segment_angles + 180]) % 360
    val = np.concatenate([values, values])
    counts, _ = np.histogram(ang, bins=n_bins, range=(0, 360))
    sums, _ = np.histogram(ang, bins=n_bins, range=(0, 360), weights=val)
    bars = ax.patches[:n_bins]
    for c, sm, bar in zip(counts, sums, bars):
        assert bar.get_height() == c
        if c:
            expected = mpl.colormaps["viridis"](sm / c)
            assert np.allclose(bar.get_facecolor(), expected)
    assert len(fig.axes) == 2                                # colour bar


def test_node_map_legend_outside_axes(loaded):
    loaded.plot_buttons["node_map"].click()
    loaded.wait_idle()
    fig = loaded.plot_tabs["node_map"].figure
    ax = fig.axes[0]
    fig.canvas.draw()
    leg = ax.get_legend().get_window_extent()
    axbox = ax.get_window_extent()
    assert leg.x0 >= axbox.x1                                # right of the map
    assert leg.x1 <= fig.bbox.x1 + 1                         # inside the figure


# ------------------------------------------------------------------ units
def test_unit_labels_axes_colour_bars_and_stats(window):
    import os
    from tests.gui_qt.conftest import DATA
    unit = window.widgets["unit"]
    assert unit.currentData() == "" and window.params()["unit"] == ""
    unit.setCurrentIndex(unit.findData("km"))
    assert "km per pixel" in window.scale_label.text()
    window.load(os.path.abspath(DATA))
    window.wait_idle()
    assert window.last_error is None
    ax = window.plot_tabs["trace_map"].figure.axes[0]
    assert ax.get_xlabel() == "x [km]" and ax.get_ylabel() == "y [km]"
    names = [window.stats_table.item(r, 0).text() for r in range(window.stats_table.rowCount())]
    assert "Total trace length [km]" in names and "Domain area [km²]" in names

    for aid, expected in (("trace_length_map", {"X [km]", "Trace length [km]"}),
                          ("p21", {"X [km]", "Intensity P21 [km⁻¹]"}),
                          ("p20", {"Density P20 [km⁻²]"}),
                          ("segment_length_hist", {"Segment length [km]"})):
        window.plot_buttons[aid].click()
        window.wait_idle()
        labels = {ax.get_xlabel() for ax in window.plot_tabs[aid].figure.axes}
        assert expected <= labels, (aid, labels)

    # Changing the unit reloads, so the statistics follow it.
    unit.setCurrentIndex(unit.findData("mm"))
    window.wait_idle()
    names = [window.stats_table.item(r, 0).text() for r in range(window.stats_table.rowCount())]
    assert "Total trace length [mm]" in names


def test_no_unit_leaves_labels_alone():
    from fracpaqpy.gui.controller import DEFAULTS, Session
    from tests.gui_qt.conftest import DATA
    s = Session()
    s.load(DATA, dict(DEFAULTS))
    ax = s.run("trace_length_map", dict(DEFAULTS)).figure.axes[0]
    assert ax.get_xlabel() == "X"
    assert "Total trace length" in s.summary_values()


# ---------------------------------------------- Brown & Bruhn (1998) options
def test_flow_defaults_unchanged(loaded):
    p = loaded.params()
    assert p["connectivity_mode"] == "fixed" and p["aperture_mode"] == "constant"
    assert not p["matrix_on"] and not p["closure_on"] and not p["slip_on"]
    r = loaded.session.permeability(p)
    assert r.K_max == pytest.approx(1.07e-12, rel=5e-3)
    assert r.warnings == []


def test_flow_widgets_enable(loaded):
    w = loaded.widgets
    assert not w["tanh_c1"].isEnabled() and not w["slip_C"].isEnabled()
    w["aperture_mode"]["tanh"].setChecked(True)
    w["slip_on"].setChecked(True)
    try:
        assert w["tanh_c1"].isEnabled() and w["slip_C"].isEnabled()
        assert w["metres_per_unit"].isEnabled()
    finally:
        w["aperture_mode"]["constant"].setChecked(True)
        w["slip_on"].setChecked(False)
    assert loaded.unit_warning.isHidden()            # unit m is set


def test_k_plots_need_a_length_unit(loaded):
    """Without a length unit the K plots cannot be drawn or ticked; the fabric
    tensor (no unit) still can (2026-11-21)."""
    from fracpaqpy.gui.controller import UNITS
    w = loaded.widgets
    w["unit"].blockSignals(True)                    # no reload of the file
    w["unit"].setCurrentIndex(UNITS.index(""))
    loaded._sync_k_unit()
    try:
        assert not loaded.unit_warning.isHidden()
        for aid in loaded.K_ACTIONS:
            assert not loaded.plot_buttons[aid].isEnabled()
            assert not loaded.plot_checks[aid].isEnabled()
        assert loaded.plot_buttons["fabric_polar"].isEnabled()
        w["metres_per_unit"].setText("0.001")       # typed: enough
        assert all(loaded.plot_buttons[a].isEnabled() for a in loaded.K_ACTIONS)
    finally:
        w["metres_per_unit"].setText("")
        w["unit"].setCurrentIndex(UNITS.index("m"))
        w["unit"].blockSignals(False)
        loaded._sync_k_unit()
    assert loaded.plot_buttons["perm_polar"].isEnabled()


def test_permeability_refused_without_unit(loaded):
    p = loaded.params()
    unit = loaded.session.unit
    loaded.session.unit = ""
    try:
        with pytest.raises(controller.ParamError, match="needs a length unit"):
            loaded.session.run("perm_polar", p)
        out = loaded.session.run("fabric_polar", p)            # no unit needed
        assert "tr(F2)" in out.values and "K_max" not in out.values
    finally:
        loaded.session.unit = unit


@pytest.mark.parametrize("k_unit, factor", [("m2", 1.0), ("D", 9.869233e-13),
                                            ("mD", 9.869233e-16)])
def test_k_shown_in_darcy(loaded, k_unit, factor):
    p = dict(loaded.params(), k_unit=k_unit)
    out = loaded.session.run("perm_polar", p)
    assert out.values["K_max"] == pytest.approx(1.072e-12 / factor, rel=1e-3)
    assert out.values["K unit"] == {"m2": "m\u00b2", "D": "D", "mD": "mD"}[k_unit]


def test_matrix_typed_in_display_unit(loaded):
    """1e-13 m2 typed as 0.1013 D gives the same K (B&B reference row)."""
    base = dict(loaded.params(), matrix_on=True, matrix_azimuth=60.0)
    a = loaded.session.run("perm_polar", dict(base, k_unit="m2", matrix_kmax="1e-13",
                                              matrix_kmin="1e-14"))
    b = loaded.session.run("perm_polar", dict(base, k_unit="mD",
                                              matrix_kmax=str(1e-13 / 9.869233e-16),
                                              matrix_kmin=str(1e-14 / 9.869233e-16)))
    assert a.values["K_max"] == pytest.approx(1.141e-12, rel=1e-3)
    assert b.values["K_max"] * 9.869233e-16 == pytest.approx(a.values["K_max"], rel=1e-9)


def test_mm_map_computed_in_metres(loaded):
    """The same map read as mm: lengths 1000x shorter in metres, so the tanh
    aperture changes whether or not closure is ticked (2026-11-21)."""
    p = dict(loaded.params(), aperture_mode="tanh", metres_per_unit="0.001")
    out = loaded.session.run("perm_polar", p)
    assert out.values["K_max"] == pytest.approx(1.95e-20, rel=0.01)


def test_flow_fit_threshold(loaded):
    p = loaded.params()
    p["connectivity_mode"] = "fit"
    out = loaded.session.run("perm_polar", p)
    assert out.values["lambda"] == 0.0
    assert out.values["Intersections per line"] < 3.6
    assert out.values["Connections per line C_L"] > 0
    assert "percolation threshold" in out.text
    p["threshold_on"] = False
    out = loaded.session.run("perm_polar", p)
    assert out.values["lambda"] == pytest.approx(0.2006, abs=1e-4)


def test_flow_stress_needs_metres(loaded):
    p = loaded.params()
    p.update(closure_on=True, sigma1=10.0, sigma2=2.0, theta=0.0, metres_per_unit="")
    unit = loaded.session.unit
    loaded.session.unit = ""
    try:
        with pytest.raises(controller.ParamError, match="needs a length unit"):
            loaded.session.run("perm_polar", p)
        p["metres_per_unit"] = "1"
        out = loaded.session.run("perm_polar", p)
    finally:
        loaded.session.unit = unit
    assert "Units: 1 map unit = 1 m" in out.text
    assert out.values["Mean aperture"] < 1e-3


def test_flow_slip_and_matrix(loaded):
    p = loaded.params()
    p.update(slip_on=True, closure_on=True, sigma1=10.0, sigma2=2.0, theta=0.0,
             metres_per_unit="1", matrix_on=True, matrix_kmax="1e-13",
             matrix_kmin="1e-14", matrix_azimuth=60.0)
    out = loaded.session.run("perm_polar", p)
    assert out.values["Segments slipping"] > 0
    r = loaded.session.permeability(p)
    np.testing.assert_allclose(np.linalg.eigvalsh(r.K_matrix), [1e-14, 1e-13])
    p["slip_D"] = "3.5"
    with pytest.raises(controller.ParamError, match="between 2 and 3"):
        loaded.session.run("perm_polar", p)


def test_about_box_reports_gpl3(loaded, monkeypatch):
    """The About box must state the licence of LICENSE.txt (GPL-3.0)."""
    from fracpaqpy.gui import qt_app
    shown = []
    monkeypatch.setattr(qt_app.QMessageBox, "about",
                        staticmethod(lambda parent, title, text: shown.append(text)))
    loaded.about()
    assert shown and "GPL-3.0" in shown[0] and "MIT" not in shown[0]


def test_no_y_count_option(loaded):
    """Y-nodes are always counted once per trace end in the GUI; the merged
    (MATLAB) count is in the Python API only (2026-11-24, Roberto)."""
    assert "y_count" not in loaded.widgets
    assert "y_count" not in controller.DEFAULTS
    net = loaded.session.classified(loaded.params())
    assert len(net.nodes_I) + len(net.nodes_Y) == 2 * net.n_traces
