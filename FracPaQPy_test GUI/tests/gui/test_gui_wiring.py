"""
Exercise every button of the FracPaQPy GUI through the strict tkinter stand-in
(fake_tk.py): build the window, load sample files, press every plot and export
button, and check each one drew a figure or wrote a result without errors.

Run:  python -m pytest tests/gui        (no display or tkinter needed)
"""
import os
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
matplotlib.use = lambda *a, **k: None          # the app asks for TkAgg; keep Agg

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)

import fake_tk  # noqa: E402
fake_tk.install()

import pytest  # noqa: E402
from fracpaqpy.gui.app import FracPaQApp  # noqa: E402
from fracpaqpy.gui.controller import ACTIONS  # noqa: E402

try:
    import powerlaw  # noqa: F401
    HAVE_POWERLAW = True
except ImportError:
    HAVE_POWERLAW = False

SAVE_NAMES = {"Save fit report...": "fit_report.txt", "Save metrics file...": "graph_metrics.txt",
              "Save log...": "log.txt"}
SAMPLES = [("input/Tullo1.txt", "1.0", "1.0"), ("input/All_fractures_v2.svg", "0.1", "0.5")]


def make_app():
    fake_tk.MESSAGES.clear()
    root = fake_tk.Tk()
    return FracPaQApp(root, synchronous=True)


def buttons(app):
    return [w for w in fake_tk.ALL_WIDGETS
            if w.kind == "Button" and "command" in w.kw and not w.destroyed
            and _inside(w, app.root)]


def _inside(w, root):
    while w is not None:
        if w is root:
            return True
        w = w.master
    return False


def test_window_builds_and_actions_wait_for_data():
    app = make_app()
    assert len(app.action_buttons) >= len(ACTIONS)
    assert all(b.kw.get("state") == "disabled" for b in app.action_buttons)
    # every tab is present, every action has a button
    labels = {b.kw.get("text") for b in buttons(app)}
    for a in ACTIONS:
        assert a.label in labels, a.label


@pytest.mark.parametrize("path,scale,snap", SAMPLES)
def test_every_button_runs(path, scale, snap):
    app = make_app()
    app.vars["path"].set(os.path.join(ROOT, path))
    app.vars["scale"].set(scale)
    app.vars["snap_radius"].set(snap)
    app.vars["small_world"].set(True)
    app.load()
    assert app.session.loaded and app.figure is not None
    assert all(b.kw.get("state") == "normal" for b in app.action_buttons)

    out = tempfile.mkdtemp()
    fake_tk.ANSWERS.update(askdirectory=out,
                           asksaveasfilename=os.path.join(out, "saved.txt"),
                           askopenfilename=os.path.join(ROOT, "input", "Tile1_No_BG.svg"))
    pressed = 0
    by_label = {a.label: a for a in ACTIONS}
    clear = None
    for b in buttons(app):
        text = b.kw["text"]
        if text in ("Browse...", "Load"):
            continue
        if text == "Clear":
            clear = b
            continue
        if text == "Save figure...":
            fake_tk.ANSWERS["asksaveasfilename"] = os.path.join(out, "figure.png")
        elif text in SAVE_NAMES:
            fake_tk.ANSWERS["asksaveasfilename"] = os.path.join(out, SAVE_NAMES[text])
        before_msgs, before_fig, before_log = len(fake_tk.MESSAGES), app.figure, app.log.content
        b.kw["command"]()
        pressed += 1
        errors = [m for k, m in fake_tk.MESSAGES[before_msgs:] if k == "error"]
        if errors:
            assert not HAVE_POWERLAW and "powerlaw" in errors[0], (text, errors)
            continue
        if text in by_label:     # a plot/report button: it must draw or report something
            assert app.figure is not before_fig or app.log.content != before_log, text
    assert pressed >= len(ACTIONS) + 8
    produced = set(os.listdir(out))
    assert {"figure.png", "trace_lengths.txt", "segment_lengths.txt",
            "intensity_P21.txt", "density_P20.txt", "graph_metrics.txt", "log.txt"} <= produced
    assert sum(f.endswith(".png") for f in produced) >= 20      # "Save every plot"
    clear.kw["command"]()
    assert app.log.content == ""


def test_layout_log_lower_left_plot_alone_on_right_and_larger_fonts():
    from fracpaqpy.gui.app import FONT_SIZE, TAB_INDENT
    app = make_app()
    # the log's panel and the tabs share the left (vertical) PanedWindow
    left = app.log.master.master
    assert left.kind == "PanedWindow" and left.kw["orient"] == "vertical"
    assert app.pages.master.master is left
    # the plot area sits alone on the right
    plot_area = app.plot_holder.master
    assert plot_area.master.kw["orient"] == "horizontal" and plot_area.master is not left
    for name in ("TkDefaultFont", "TkFixedFont"):
        assert fake_tk.nametofont(name).cget("size") >= FONT_SIZE
    # tab names: one left-justified, equal-width column, indented, not bold
    column = app.tab_labels[0].master
    assert column.manager == "grid"
    widths = {lab.kw["width"] for lab in app.tab_labels}
    assert len(widths) == 1
    assert app._tab_font.cget("weight") == "normal"


def test_all_buttons_in_the_tabs_are_the_same_width():
    from fracpaqpy.gui.app import BUTTON_WIDTH
    app = make_app()
    in_tabs = [w for w in fake_tk.ALL_WIDGETS if w.kind == "Button" and _inside(w, app.pages)]
    assert len(in_tabs) >= len(ACTIONS) + 6
    assert {b.kw.get("width") for b in in_tabs} == {BUTTON_WIDTH}
    assert all(len(b.kw["text"]) <= BUTTON_WIDTH for b in in_tabs)
    assert all(b.manager == "grid" for b in in_tabs)


def test_clicking_a_tab_name_shows_its_page():
    from fracpaqpy.gui.controller import TABS
    app = make_app()
    for i, (tab_id, title) in enumerate(TABS):
        app.tab_labels[i].kw["_bindings"]["<Button-1>"](None)
        assert app.current_tab == tab_id
        assert app.pages.children[-1] is app.tab_pages[i]           # raised to the top
        styles = [lab.kw["style"] for lab in app.tab_labels]
        assert styles.count("SelectedTab.TLabel") == 1 and styles[i] == "SelectedTab.TLabel"


def test_bad_parameter_shows_a_message_and_keeps_going():
    app = make_app()
    app.vars["path"].set(os.path.join(ROOT, "input", "Tullo1.txt"))
    app.load()
    app.vars["sigma1"].set("abc")
    app.run_action("slip")
    assert fake_tk.MESSAGES[-1] == ("error", "Sigma 1: 'abc' is not a number.")
    app.vars["sigma1"].set("20")          # less than sigma 2 = 50
    app.run_action("slip")
    assert "greater than or equal" in fake_tk.MESSAGES[-1][1]
    app.vars["sigma1"].set("100")
    n = len(fake_tk.MESSAGES)
    app.run_action("slip")
    assert len(fake_tk.MESSAGES) == n and not app.busy


def test_missing_file_message():
    app = make_app()
    app.vars["path"].set("/no/such/file.txt")
    app.load()
    assert fake_tk.MESSAGES[-1][0] == "error" and "not found" in fake_tk.MESSAGES[-1][1]
    assert not app.session.loaded
