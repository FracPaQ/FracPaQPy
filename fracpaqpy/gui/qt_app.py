"""
qt_app.py -- the PySide6 (Qt) front end for FracPaQPy.

The layout follows the original MATLAB FracPaQ window, so existing users find
things where they expect them:

  * left:    the Input panel (file + Browse, file type, scaling, y-axis
             convention, Preview), "Statistics for selected file" (scrolls),
             then the filename tag for this run, the figure DPI and format,
             Run and Exit, the progress of the running step, and the wordmark;
  * centre:  the title with the logo, then the plots, one tab per plot, each
             with the matplotlib navigation toolbar; under the plots a
             Results table (headline numbers) and a Log (full text output);
  * right:   one button per analysis group (Maps, Lengths, Angles, Network,
             Geomechanics, Fluid flow) and the settings and plots of the
             chosen group, using the full height of the window.

Each plot can be drawn at once with its "Plot" button, or ticked and drawn
together with the others by Run, as in the MATLAB GUI.

All the analysis lives in controller.py (shared with Dave Healy's tkinter
front end, app.py); this file only builds widgets and passes values to it.
Slow steps run on a one-thread QThreadPool, so they run one at a time (the
Session cache is not thread-safe) while the window stays responsive. The
progress panel under Run shows what is running, a progress bar (a fraction
where the step reports one, e.g. building the primal graph, otherwise a busy
bar) and the time elapsed.

Run:  python -m fracpaqpy.gui     or     python run_gui.py
"""
from __future__ import annotations

import csv
import numbers
import os
import sys
import time
import traceback
from pathlib import Path

from PySide6.QtCore import (QObject, QRectF, QRegularExpression, QRunnable, QSize, Qt,
                            QThreadPool, QTimer, Signal)
from PySide6.QtGui import (QAction, QDoubleValidator, QFont, QFontMetrics, QGuiApplication,
                           QIcon, QKeySequence, QPainter, QPixmap, QRegularExpressionValidator)
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QButtonGroup, QCheckBox,
                               QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGridLayout,
                               QGroupBox, QHBoxLayout, QHeaderView, QLabel, QLineEdit,
                               QMainWindow, QMessageBox, QPlainTextEdit, QProgressBar,
                               QPushButton, QRadioButton, QScrollArea, QSizePolicy, QSpinBox,
                               QSplitter, QStackedWidget, QTableWidget, QTableWidgetItem,
                               QTabWidget, QToolButton, QVBoxLayout, QWidget)

# Only the canvas classes are used; matplotlib's pyplot backend is left alone
# (the controller builds plain Figure objects, never pyplot figures).
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT

from .controller import (ACTIONS_BY_ID, DEFAULTS, METRES_PER_UNIT, TABS, UNIT_NAMES, UNITS,
                         ParamError, Session)
# Import the analysis and plotting modules here, in the main thread, rather
# than for the first time inside a worker thread.
from .. import plotting  # noqa: F401
from ..analysis import (geomechanics, intensity_density, network,  # noqa: F401
                        permeability)
from ..core import io  # noqa: F401
from ..plotting import (connectivity, distributions, maps, node_map,  # noqa: F401
                        permeability_plot, rose)

APP_NAME = "FracPaQPy"
VERSION = "0.1.0"
RESOURCES = Path(__file__).resolve().parent / "resources"
TAB_TITLES = dict(TABS)          # controller tab id -> readable name (results table)

# Analysis groups (the buttons across the top right, as in MATLAB FracPaQ) and
# the controller actions in each. "summary" is not here: it fills the
# Statistics panel on loading.
GROUPS = [
    ("maps", "Maps", "Trace maps coloured by length or strike"),
    ("lengths", "Lengths", "Length distributions and maximum-likelihood fits"),
    ("angles", "Angles", "Strike histogram, rose diagram, strike vs length"),
    ("network", "Network", "I/Y/X nodes and connectivity, intensity P21 and density "
                           "P20, primal and dual graphs"),
    ("geomech", "Geomechanics", "Slip and dilation tendency maps and roses "
                                "(Morris et al. 1996)"),
    ("flow", "Fluid flow", "Fabric tensor and permeability (Oda 1986)"),
]
FIGURE_FORMATS = [("png", "PNG"), ("tiff", "TIFF"), ("pdf", "PDF")]


# --------------------------------------------------------------------- helpers
def resource(name):
    return str(RESOURCES / name)


# FracPaQPy logo (2026-11-24, chosen by Roberto): the FracPaQ panel with the
# original cracked letters, traced to vector, and a vermilion "Py" block
# (Montserrat Black, SIL OFL 1.1).  The old FracPaQ bitmaps are kept as
# fallbacks only.
WORDMARK = "fracpaqpy_wordmark.svg"
ICON = "fracpaqpy_icon.svg"
_FALLBACK = {WORDMARK: "fracpaq_wordmark.jpg", ICON: "fracpaq_icon.jpg"}


def app_icon():
    """Window/Dock icon in several sizes, from the padded 1024 px PNG
    (made by tools/make_gui_icon.py from fracpaqpy_icon.svg)."""
    icon = QIcon()
    src = QPixmap(resource("fracpaqpy_icon_1024.png"))
    if src.isNull():
        src = QPixmap(resource("fracpaq_icon.jpg"))
    for size in (16, 32, 64, 128, 256, 512, 1024):
        icon.addPixmap(src.scaled(size, size, Qt.KeepAspectRatio, Qt.SmoothTransformation))
    return icon


def _svg_pixmap(path, height):
    """An SVG drawn at `height` device pixels (not scaled from a bitmap)."""
    renderer = QSvgRenderer(path)
    if not renderer.isValid():
        return QPixmap()
    box = renderer.viewBoxF()
    width = max(1, round(height * box.width() / box.height()))
    pix = QPixmap(width, height)
    pix.fill(Qt.transparent)
    painter = QPainter(pix)
    painter.setRenderHint(QPainter.Antialiasing)
    renderer.render(painter, QRectF(0, 0, width, height))
    painter.end()
    return pix


def _scaled_pixmap(name, height, widget):
    """A logo scaled smoothly to `height` logical pixels, sharp on Retina screens.
    SVGs are rendered at that size; if one cannot be read, its bitmap fallback
    is used."""
    ratio = widget.devicePixelRatioF() if widget is not None else 1.0
    if name.endswith(".svg"):
        pix = _svg_pixmap(resource(name), int(round(height * ratio)))
        if not pix.isNull():
            pix.setDevicePixelRatio(ratio)
            return pix
        name = _FALLBACK.get(name, name)
    pix = QPixmap(resource(name))
    if pix.isNull():
        return pix
    pix = pix.scaledToHeight(int(round(height * ratio)), Qt.SmoothTransformation)
    pix.setDevicePixelRatio(ratio)
    return pix


def _fmt(value):
    """Numbers for the tables: integers as they are, others to 4 significant figures."""
    if value is None or isinstance(value, (bool, str)):
        return str(value)
    if isinstance(value, numbers.Integral):
        return str(int(value))
    try:
        return f"{float(value):.4g}"
    except (TypeError, ValueError):
        return str(value)


class _FitLabel(QLabel):
    """A bold title whose font shrinks (down to min_points) to fit its width, so
    a narrow window keeps the whole title instead of growing or clipping it."""

    def __init__(self, text, max_points=26, min_points=13):
        super().__init__(text)
        self.max_points, self.min_points = max_points, min_points
        f = QFont(self.font())
        f.setBold(True)
        f.setPointSize(max_points)
        self.setFont(f)
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.setMinimumWidth(1)
        self.setMinimumHeight(self.fontMetrics().height())

    def resizeEvent(self, event):
        f = QFont(self.font())
        for size in range(self.max_points, self.min_points - 1, -1):
            f.setPointSize(size)
            if QFontMetrics(f).horizontalAdvance(self.text()) <= self.width() - 4:
                break
        if f.pointSize() != self.font().pointSize():
            self.setFont(f)
        super().resizeEvent(event)


# ------------------------------------------------------------------ threading
class _Signals(QObject):
    done = Signal(object)
    failed = Signal(object, str)
    progress = Signal(int, int, str)       # i, n, label: which of several actions
    step = Signal(str, int, int)           # text, done, total: inside one action


class _Job(QRunnable):
    """Runs fn(progress, step) on the thread pool and reports back through signals."""

    def __init__(self, fn):
        super().__init__()
        self.fn = fn
        self.signals = _Signals()

    def run(self):
        try:
            result = self.fn(self.signals.progress.emit, self.signals.step.emit)
        except BaseException as err:          # noqa: BLE001 -- reported in the GUI
            self.signals.failed.emit(err, traceback.format_exc())
        else:
            self.signals.done.emit(result)


# ------------------------------------------------------------- plot tab widget
class PlotTab(QWidget):
    """One figure: canvas, matplotlib toolbar and a Save figure button."""

    def __init__(self, action_id, figure, save_callback, parent=None, serial=1):
        super().__init__(parent)
        self.action_id = action_id
        self.serial = serial                 # 2, 3, ... for kept earlier versions
        self.figure = figure
        self.canvas = FigureCanvasQTAgg(figure)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self.toolbar.setIconSize(QSize(18, 18))
        save = QPushButton("Save figure...")
        save.setToolTip("Save this figure as PNG, TIFF or PDF at the DPI set on the right")
        save.clicked.connect(lambda: save_callback(self))
        bar = QHBoxLayout()
        bar.setContentsMargins(0, 0, 4, 0)
        bar.addWidget(self.toolbar, 1)
        bar.addWidget(save)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        lay.setSpacing(0)
        lay.addLayout(bar)
        lay.addWidget(self.canvas, 1)


# ----------------------------------------------------------------- main window
class FracPaQWindow(QMainWindow):
    def __init__(self, session=None):
        super().__init__()
        self.session = session or Session()
        self.pool = QThreadPool(self)
        self.pool.setMaxThreadCount(1)      # one step at a time: the cache is shared
        self.busy = False
        self._jobs = []                     # keep running jobs' signal objects alive
        self.widgets = {}                   # parameter key -> widget
        self.plot_buttons = {}              # action id -> "Plot" button
        self.plot_checks = {}               # action id -> checkbox (for Run)
        self.needs_data = []                # widgets enabled only with data loaded
        self.plot_tabs = {}                 # action id -> latest PlotTab
        self.plot_serial = {}               # action id -> plots drawn so far
        self.result_rows = {}               # (analysis, quantity) -> table row
        self.last_error = None              # (exception, traceback) for tests

        self.setWindowTitle(f"{APP_NAME} - Fracture Pattern Quantification")
        self.setWindowIcon(app_icon())
        self.resize(1500, 940)
        self.setMinimumSize(1240, 720)      # fits a 1366 x 768 laptop screen

        self._build_menu()
        central = QWidget()
        grid = QHBoxLayout(central)
        grid.setContentsMargins(8, 6, 8, 4)
        grid.setSpacing(10)
        grid.addWidget(self._build_left(), 0)
        grid.addWidget(self._build_centre(), 1)
        grid.addWidget(self._build_right(), 0)
        self.setCentralWidget(central)
        self._build_status()
        self._update_enabled()
        self.set_status("Ready.")

    # ================================================================= layout
    def _build_menu(self):
        mb = self.menuBar()
        m = mb.addMenu("&File")
        self.act_open = QAction("&Open node or SVG file...", self, shortcut=QKeySequence.Open,
                                triggered=self.browse)
        m.addAction(self.act_open)
        m.addAction(QAction("Convert SVG to node file...", self, triggered=self.convert_svg))
        m.addSeparator()
        self.act_save_fig = QAction("&Save current figure...", self, shortcut=QKeySequence.Save,
                                    triggered=lambda: self.save_figure())
        self.act_save_open = QAction("Save open plots to folder...", self,
                                     triggered=lambda: self.save_open_plots())
        self.act_run_all = QAction("Run every plot and save to folder...", self,
                                   triggered=lambda: self.run_all())
        self.act_lengths = QAction("Save trace and segment lengths...", self,
                                   triggered=lambda: self.save_lengths())
        for a in (self.act_save_fig, self.act_save_open, self.act_run_all, self.act_lengths):
            m.addAction(a)
            self.needs_data.append(a)
        m.addAction(QAction("Save results table (CSV)...", self, triggered=self.save_results))
        m.addAction(QAction("Save log...", self, triggered=self.save_log))
        m.addSeparator()
        m.addAction(QAction("E&xit", self, shortcut=QKeySequence.Quit, triggered=self.close))
        h = mb.addMenu("&Help")
        h.addAction(QAction(f"About {APP_NAME}", self, triggered=self.about))

    # ---------------------------------------------------------------- left
    def _build_left(self):
        w = QWidget()
        w.setFixedWidth(300)
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)

        box = QGroupBox("Input")
        form = QGridLayout(box)
        form.addWidget(QLabel("Filename"), 0, 0)
        self.path_edit = QLineEdit()
        self.path_edit.setReadOnly(True)
        self.path_edit.setPlaceholderText("[no file selected]")
        form.addWidget(self.path_edit, 0, 1, 1, 2)

        types = QGroupBox("Input file type")
        tl = QVBoxLayout(types)
        self.type_node = QRadioButton("Node file (.txt)")
        self.type_svg = QRadioButton("SVG file (.svg)")
        self.type_node.setChecked(True)
        tl.addWidget(self.type_node)
        tl.addWidget(self.type_svg)
        form.addWidget(types, 1, 0, 1, 2)
        self.browse_btn = QPushButton("Browse...")
        self.browse_btn.setMinimumHeight(56)
        self.browse_btn.clicked.connect(self.browse)
        form.addWidget(self.browse_btn, 1, 2)

        self.scale_label = QLabel("Scaling\n(units per pixel)")
        form.addWidget(self.scale_label, 2, 0, 1, 2)
        scale = QLineEdit(DEFAULTS["scale"])
        v = QDoubleValidator(0.0, 1e12, 12, scale)
        v.setNotation(QDoubleValidator.ScientificNotation)
        scale.setValidator(v)
        scale.setToolTip("Multiplies every coordinate on loading (e.g. metres per pixel).\n"
                         "Changing it reloads the file.")
        scale.editingFinished.connect(self._reload_if_changed)
        self.widgets["scale"] = scale
        form.addWidget(scale, 2, 2)

        form.addWidget(QLabel("Unit"), 3, 0, 1, 2)
        unit = QComboBox()
        for u in UNITS:
            unit.addItem(u or "none", u)
            unit.setItemData(unit.count() - 1, UNIT_NAMES[u], Qt.ToolTipRole)
        unit.setCurrentIndex(UNITS.index(DEFAULTS["unit"]))
        unit.setToolTip("The length unit of the coordinates after scaling. It labels the "
                        "plot axes,\ncolour bars and statistics (e.g. x [km], P21 [km\u207b\u00b9]); "
                        "nothing is converted.")
        unit.currentIndexChanged.connect(self._unit_changed)
        self.widgets["unit"] = unit
        form.addWidget(unit, 3, 2)

        north = QCheckBox("Y axis points north\n(geographic coordinates)")
        north.setToolTip("Unticked: image/SVG coordinates, y increasing downwards "
                         "(the y axis of maps is flipped).\nTicked: map coordinates, "
                         "y increasing northwards. Changing it reloads the file.")
        north.setChecked(DEFAULTS["y_is_north"])
        north.toggled.connect(lambda _: self._reload_if_changed())
        self.widgets["y_is_north"] = north
        form.addWidget(north, 4, 0, 1, 2)
        self.preview_btn = QPushButton("Preview")
        self.preview_btn.setMinimumHeight(44)
        self.preview_btn.setToolTip("Show the trace map")
        self.preview_btn.clicked.connect(lambda: self.run_actions(["trace_map"]))
        self.needs_data.append(self.preview_btn)
        form.addWidget(self.preview_btn, 4, 2)
        form.setColumnStretch(1, 1)
        lay.addWidget(box)

        stats = QGroupBox("Statistics for selected file")
        sl = QVBoxLayout(stats)
        self.stats_table = QTableWidget(0, 2)
        self.stats_table.horizontalHeader().setVisible(False)
        self.stats_table.verticalHeader().setVisible(False)
        self.stats_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.stats_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.stats_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.stats_table.setSelectionMode(QAbstractItemView.NoSelection)
        self.stats_table.setShowGrid(False)
        self.stats_table.setAlternatingRowColors(True)
        self.stats_table.setFrameShape(QFrame.NoFrame)
        self.stats_empty = QLabel("No file loaded.")
        self.stats_empty.setStyleSheet("color: gray;")
        sl.addWidget(self.stats_empty)
        sl.addWidget(self.stats_table, 1)
        self.stats_table.hide()
        self.stats_table.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        stats.setMinimumHeight(110)
        lay.addWidget(stats, 1)
        lay.addWidget(self._build_run_panel())
        return w

    def _build_run_panel(self):
        """Run tag, figure settings, Run/Exit, progress and wordmark (lower left)."""
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 4, 0, 0)
        lay.setSpacing(4)
        bottom = QFormLayout()
        bottom.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self.tag_edit = QLineEdit("Run1")
        self.tag_edit.setValidator(QRegularExpressionValidator(
            QRegularExpression(r"[A-Za-z0-9_.\-]+"), self.tag_edit))
        self.tag_edit.setToolTip("Saved figures and exports for this run go in a "
                                 "folder of this name (and use it in file names).")
        bottom.addRow("Filename tag", self.tag_edit)
        dpi = QSpinBox()
        dpi.setRange(50, 1200)
        dpi.setSingleStep(50)
        dpi.setValue(int(DEFAULTS["dpi"]))
        dpi.setSuffix(" dpi")
        dpi.setToolTip("Resolution of saved figures")
        self.widgets["dpi"] = dpi
        bottom.addRow("Figure resolution", dpi)
        self.format_combo = QComboBox()
        for ext, name in FIGURE_FORMATS:
            self.format_combo.addItem(name, ext)
        self.format_combo.setToolTip("Format for Save open plots and Run every plot; "
                                     "Save figure... offers all three")
        bottom.addRow("Save figures as", self.format_combo)
        lay.addLayout(bottom)

        run_row = QHBoxLayout()
        self.run_btn = QPushButton("Run")
        self.run_btn.setMinimumHeight(40)
        self.run_btn.setToolTip("Draw every ticked plot, in every group")
        self.run_btn.clicked.connect(self.run_ticked)
        self.needs_data.append(self.run_btn)
        exit_btn = QPushButton("Exit")
        exit_btn.setMinimumHeight(40)
        exit_btn.clicked.connect(self.close)
        run_row.addWidget(self.run_btn, 1)
        run_row.addWidget(exit_btn, 1)
        lay.addLayout(run_row)

        # Progress of the running step: what it is doing, a bar, time elapsed.
        self.task_label = QLabel("Ready.")
        self.task_label.setWordWrap(True)
        self.task_label.setStyleSheet("color: gray;")
        self.progress = QProgressBar()
        self.progress.setRange(0, 1)
        self.progress.setValue(0)
        self.progress.setTextVisible(False)
        self.elapsed_label = QLabel("")
        self.elapsed_label.setStyleSheet("color: gray;")
        self.elapsed_label.setMinimumWidth(48)
        self.elapsed_label.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        bar = QHBoxLayout()
        bar.addWidget(self.progress, 1)
        bar.addWidget(self.elapsed_label)
        lay.addWidget(self.task_label)
        lay.addLayout(bar)
        self._timer = QTimer(self)
        self._timer.setInterval(500)
        self._timer.timeout.connect(self._show_progress)
        self._task = None

        ver = QLabel(f"{APP_NAME} {VERSION}, after FracPaQ 2.8 (Healy & Rizzo 2021)")
        ver.setTextFormat(Qt.PlainText)
        ver.setWordWrap(True)
        ver.setStyleSheet("color: gray;")
        lay.addWidget(ver)
        mark = QLabel()
        mark.setPixmap(_scaled_pixmap(WORDMARK, 46, self))
        mark.setAlignment(Qt.AlignCenter)
        lay.addWidget(mark)
        return w

    # -------------------------------------------------------------- centre
    def _build_centre(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        header = QHBoxLayout()
        title = _FitLabel("Fracture Pattern Quantification", max_points=26, min_points=13)
        title.setAlignment(Qt.AlignCenter)
        self.title_label = title
        header.addWidget(title, 1)
        header.addSpacing(14)
        self.header_icon = QLabel()
        self.header_icon.setPixmap(_scaled_pixmap(ICON, 48, self))
        header.addWidget(self.header_icon)
        header.addSpacing(8)
        lay.addLayout(header)

        split = QSplitter(Qt.Vertical)
        self.plot_stack = QStackedWidget()
        self.plot_stack.addWidget(self._placeholder())
        self.plots = QTabWidget()
        self.plots.setTabsClosable(True)
        self.plots.setMovable(True)
        self.plots.setDocumentMode(True)
        self.plots.tabCloseRequested.connect(self._close_plot)
        self.keep_previous = QCheckBox("Keep previous plots")
        self.keep_previous.setToolTip("Ticked: drawing a plot again opens a new tab next to "
                                      "the old one, e.g. to compare settings.\nUnticked: it "
                                      "replaces the old tab.")
        self.plots.setCornerWidget(self.keep_previous, Qt.TopRightCorner)
        self.plot_stack.addWidget(self.plots)
        split.addWidget(self.plot_stack)

        self.bottom = QTabWidget()
        self.bottom.setDocumentMode(True)
        res = QWidget()
        rl = QVBoxLayout(res)
        rl.setContentsMargins(0, 2, 0, 0)
        self.results = QTableWidget(0, 3)
        self.results.setHorizontalHeaderLabels(["Analysis", "Quantity", "Value"])
        hh = self.results.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(1, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(2, QHeaderView.Stretch)
        self.results.verticalHeader().setVisible(False)
        self.results.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.results.setAlternatingRowColors(True)
        self.results.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.results.verticalHeader().setDefaultSectionSize(
            self.results.fontMetrics().height() + 6)
        rl.addWidget(self.results)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        mono = QFont("Menlo" if sys.platform == "darwin" else "Monospace")
        mono.setStyleHint(QFont.Monospace)
        mono.setPointSize(11)
        self.log.setFont(mono)
        self.bottom.addTab(res, "Results")
        self.bottom.addTab(self.log, "Log")
        corner = QWidget()
        cl = QHBoxLayout(corner)
        cl.setContentsMargins(0, 0, 0, 0)
        clear = QToolButton(text="Clear")
        clear.setToolTip("Clear the results table and the log")
        clear.clicked.connect(self.clear_results)
        cl.addWidget(clear)
        self.bottom.setCornerWidget(corner)
        split.addWidget(self.bottom)
        split.setStretchFactor(0, 4)
        split.setStretchFactor(1, 1)
        split.setSizes([640, 190])
        lay.addWidget(split, 1)
        return w

    def _placeholder(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.addStretch(2)
        logo = QLabel()
        logo.setPixmap(_scaled_pixmap(WORDMARK, 84, self))
        logo.setAlignment(Qt.AlignCenter)
        lay.addWidget(logo)
        hint = QLabel("Choose a node file (.txt) or an SVG file with Browse... to begin.\n"
                      "Plots open here as tabs.")
        hint.setAlignment(Qt.AlignCenter)
        hint.setStyleSheet("color: gray; font-size: 14px;")
        lay.addSpacing(16)
        lay.addWidget(hint)
        lay.addStretch(3)
        w.setStyleSheet("background: white;")
        return w

    # --------------------------------------------------------------- right
    def _build_right(self):
        w = QWidget()
        w.setFixedWidth(470)
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)

        buttons = QGridLayout()
        buttons.setSpacing(4)
        self.group_buttons = QButtonGroup(self)
        self.group_buttons.setExclusive(True)
        self.pages = QStackedWidget()
        builders = {"maps": self._page_maps, "lengths": self._page_lengths,
                    "angles": self._page_angles, "network": self._page_network,
                    "geomech": self._page_geomech, "flow": self._page_flow}
        for i, (gid, label, tip) in enumerate(GROUPS):
            b = QPushButton(label)
            b.setCheckable(True)
            b.setMinimumHeight(40)
            b.setMinimumWidth(10)
            b.setToolTip(tip)
            self.group_buttons.addButton(b, i)
            buttons.addWidget(b, 0, i)
            page = QWidget()
            pl = QVBoxLayout(page)
            pl.setContentsMargins(2, 2, 6, 2)
            heading = QLabel(f"<b>{label}</b>: {tip}")
            heading.setWordWrap(True)
            pl.addWidget(heading)
            sel = QHBoxLayout()
            for text, state in (("Tick all", True), ("Untick all", False)):
                t = QToolButton(text=text)
                t.clicked.connect(lambda _=False, g=gid, s=state: self._tick_group(g, s))
                sel.addWidget(t)
            sel.addStretch(1)
            pl.addLayout(sel)
            builders[gid](pl, gid)
            pl.addStretch(1)
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setFrameShape(QFrame.NoFrame)
            scroll.setWidget(page)
            self.pages.addWidget(scroll)
        self.group_buttons.idClicked.connect(self.pages.setCurrentIndex)
        self.group_buttons.button(0).setChecked(True)
        lay.addLayout(buttons)
        lay.addWidget(self.pages, 1)
        return w

    # ---------------------------------------------------- parameter widgets
    def _box(self, layout, title, note=None):
        box = QGroupBox(title)
        form = QFormLayout(box)
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        if note:
            n = QLabel(note)
            n.setWordWrap(True)
            n.setStyleSheet("color: gray;")
            form.addRow(n)
        layout.addWidget(box)
        return form

    def _spin(self, key, lo, hi, step=1, auto=False, suffix=""):
        s = QSpinBox()
        s.setRange(lo, hi)
        s.setSingleStep(step)
        if auto:
            s.setSpecialValueText("automatic")
        default = DEFAULTS[key]
        s.setValue(int(default) if str(default).strip() else lo)
        if suffix:
            s.setSuffix(suffix)
        self.widgets[key] = s
        return s

    def _dspin(self, key, lo, hi, decimals=3, step=1.0, auto=False, suffix=""):
        s = QDoubleSpinBox()
        s.setRange(lo, hi)
        s.setDecimals(decimals)
        s.setSingleStep(step)
        if auto:
            s.setSpecialValueText("automatic")
        default = DEFAULTS[key]
        s.setValue(float(default) if str(default).strip() else lo)
        if suffix:
            s.setSuffix(suffix)
        self.widgets[key] = s
        return s

    def _number(self, key, tip=None, positive=True):
        e = QLineEdit(str(DEFAULTS[key]))
        v = QDoubleValidator(0.0 if positive else -1e12, 1e12, 15, e)
        v.setNotation(QDoubleValidator.ScientificNotation)
        e.setValidator(v)
        if tip:
            e.setToolTip(tip)
        self.widgets[key] = e
        return e

    def _check(self, key, text):
        c = QCheckBox(text)
        c.setChecked(bool(DEFAULTS[key]))
        self.widgets[key] = c
        return c

    def _radios(self, key, options):
        """options: [(value, text)]; stores a dict value->button under key."""
        row = QWidget()
        rl = QHBoxLayout(row)
        rl.setContentsMargins(0, 0, 0, 0)
        group = QButtonGroup(row)
        buttons = {}
        for value, text in options:
            r = QRadioButton(text)
            r.setChecked(value == DEFAULTS[key])
            group.addButton(r)
            rl.addWidget(r)
            buttons[value] = r
        rl.addStretch(1)
        self.widgets[key] = buttons
        return row

    def _plots(self, form, gid, action_ids):
        for aid in action_ids:
            action = ACTIONS_BY_ID[aid]
            row = QWidget()
            rl = QHBoxLayout(row)
            rl.setContentsMargins(0, 0, 0, 0)
            check = QCheckBox(action.label + ("  (slow)" if action.slow else ""))
            check.setProperty("group", gid)
            btn = QToolButton(text="Plot" if aid != "graph_metrics" else "Compute")
            btn.setToolTip(f"{action.label}: draw now")
            btn.clicked.connect(lambda _=False, a=aid: self.run_actions([a]))
            rl.addWidget(check, 1)
            rl.addWidget(btn)
            self.plot_checks[aid] = check
            self.plot_buttons[aid] = btn
            self.needs_data.append(btn)
            form.addRow(row)

    def _extra(self, form, text, slot, tip=None):
        b = QPushButton(text)
        b.clicked.connect(slot)
        if tip:
            b.setToolTip(tip)
        self.needs_data.append(b)
        form.addRow(b)
        return b

    # ----------------------------------------------------------- the pages
    def _page_maps(self, pl, gid):
        f = self._box(pl, "Trace maps", "Segments coloured by the length of their trace, "
                                        "their own length, or their strike.")
        self._plots(f, gid, ["trace_map", "trace_length_map", "segment_length_map",
                             "segment_angle_map"])
        classes = self._dspin("strike_classes", 0.0, 180.0, 0, 5.0, suffix="\u00b0")
        classes.setToolTip("Strike colours (cyclic romaO, 0\u00b0 = 180\u00b0) in classes of "
                           "this width, edges at 0\u00b0, used by the strike map, the rose "
                           "diagram and the strike histogram. Must divide 180; 0 = "
                           "continuous colours.")
        f.addRow("Strike colour classes", classes)

    def _page_geomech(self, pl, gid):
        f = self._box(pl, "Stress state", "Compressive stresses positive; tensile stresses "
                                          "are not allowed. Sigma 1 >= sigma 2 > 0.")
        f.addRow("Sigma 1 (max.)", self._dspin("sigma1", 0.01, 1e9, 2, 10.0))
        f.addRow("Sigma 2 (min.)", self._dspin("sigma2", 0.01, 1e9, 2, 10.0))
        f.addRow("Sigma 1 azimuth", self._dspin("theta", 0.0, 360.0, 1, 5.0,
                                                suffix=" deg from N"))
        f = self._box(pl, "Maps", "Segments coloured by tendency (0-1, viridis).")
        self._plots(f, gid, ["slip", "dilation"])
        f = self._box(pl, "Rose diagrams", "Petal length: number of segments; petal colour: "
                                           "their mean tendency, on the same colour scale "
                                           "as the maps. Bins and equal-area as set under "
                                           "Angles.")
        self._plots(f, gid, ["slip_rose", "dilation_rose"])

    def _page_lengths(self, pl, gid):
        f = self._box(pl, "Histograms")
        f.addRow("Length bins", self._spin("hist_bins", 1, 1000))
        self._plots(f, gid, ["trace_length_hist", "segment_length_hist"])
        f.addRow("Log-log uses", self._radios("loglog_data", [("trace", "trace lengths"),
                                                              ("segment", "segment lengths")]))
        self._plots(f, gid, ["loglog"])
        self._extra(f, "Save trace and segment lengths...", lambda: self.save_lengths())
        f = self._box(pl, "Maximum-likelihood fits",
                      "Power law fitted with the 'powerlaw' package (Alstott et al. 2014), "
                      "compared with the distributions ticked below.")
        f.addRow("Fit", self._radios("mle_data", [("trace", "trace lengths"),
                                                  ("segment", "segment lengths")]))
        f.addRow(self._check("mle_lognormal", "lognormal"))
        f.addRow(self._check("mle_exponential", "exponential"))
        f.addRow(self._check("mle_truncated_power_law", "truncated power law"))
        self._plots(f, gid, ["mle_ccdf", "mle_pdf", "mle_xmin"])
        self._extra(f, "Save fit report...", lambda: self.save_fit_report())

    def _page_angles(self, pl, gid):
        f = self._box(pl, "Strike", "Geological strike from north, 0-180 degrees.")
        f.addRow("Histogram bins", self._spin("angle_bins", 1, 360))
        f.addRow("Rose bins", self._spin("rose_bins", 2, 360))
        f.addRow(self._check("rose_equal_area", "Equal-area rose diagram"))
        self._plots(f, gid, ["angle_hist", "rose", "crossplot"])

    def _page_flow(self, pl, gid):
        w = self.widgets
        f = self._box(pl, "Units", "Permeability is computed in SI units: lengths and "
                                   "apertures in metres, K in m\u00b2 (1 D = 9.869e-13 "
                                   "m\u00b2). It needs a length unit.")
        mpu = self._number("metres_per_unit", "Blank: taken from the length unit on the "
                                              "Data tab (mm, cm, m or km)")
        mpu.setPlaceholderText("from the length unit")
        f.addRow("Metres per map unit", mpu)
        f.addRow("K shown in", self._radios("k_unit", [("m2", "m\u00b2"), ("D", "darcy"),
                                                       ("mD", "millidarcy")]))
        self.unit_warning = QLabel()
        self.unit_warning.setWordWrap(True)
        self.unit_warning.setStyleSheet("color: #b35900;")
        f.addRow(self.unit_warning)
        mpu.textChanged.connect(lambda _: self._sync_k_unit())

        f = self._box(pl, "Aperture", "Oda (1986) crack tensor with parallel-plate flow. "
                                      "Apertures and lengths in metres.")
        modes = self._radios("aperture_mode", [("constant", "constant"),
                                               ("power_law", "power law"),
                                               ("tanh", "tanh")])
        f.addRow("Mode", modes)
        f.addRow("Aperture (m)", self._number("aperture", "Constant aperture, in metres"))
        f.addRow("Factor", self._number("aperture_factor",
                                        "aperture = factor x length ^ exponent "
                                        "(aperture and length in metres)"))
        f.addRow("Exponent", self._number("aperture_exponent",
                                          "aperture = factor x length ^ exponent",
                                          positive=False))
        tanh_tip = ("aperture = c0 + c1 tanh(length / c2) (Brown & Bruhn 1998): linear "
                    "for short fractures, tending to c0 + c1 for long ones; all in metres")
        f.addRow("tanh c0 (m)", self._number("tanh_c0", tanh_tip))
        f.addRow("tanh c1 (m)", self._number("tanh_c1", tanh_tip))
        f.addRow("tanh c2 (m)", self._number("tanh_c2", tanh_tip))
        f.addRow("Length used", self._radios("scale_with", [("segment", "segment"),
                                                            ("trace", "whole trace")]))
        w["scale_with"]["segment"].setToolTip(
            "Length that sets the aperture (power law, tanh) and the amount of slip")

        f = self._box(pl, "Connectivity (lambda)",
                      "K = (lambda/12)(tr(P) I - P). Fixed lambda in 0-1, or fitted from "
                      "F0 = tr(F2) (Brown & Bruhn 1998, eq. 8), set to 0 below the "
                      "percolation threshold of intersections per line (whole traces).")
        f.addRow("Lambda", self._radios("connectivity_mode", [("fixed", "fixed"),
                                                              ("fit", "fit from F0")]))
        conn = self._dspin("connectivity", 0.0, 1.0, 3, 0.05)
        conn.setToolTip("Lambda scales the crack-tensor permeability down for finite, "
                        "partly connected fractures:\nK = (lambda/12)(tr(P) I - P). "
                        "0 = disconnected network (no flow); 1 = infinitely long, fully "
                        "connected fractures.")
        f.addRow("Fixed lambda (0-1)", conn)
        f.addRow(self._check("threshold_on", "Percolation threshold (lambda = 0 below it)"))
        f.addRow("Intersections per line", self._number(
            "threshold", "Critical mean number of intersections per line for random "
                         "sticks, about 3.6 (Balberg et al. 1984)"))

        f = self._box(pl, "Matrix permeability",
                      "Unticked: impermeable host rock. In the unit K is shown in "
                      "(m\u00b2, D or mD); added to the fracture tensor.")
        f.addRow(self._check("matrix_on", "Add matrix permeability"))
        f.addRow("k max", self._number("matrix_kmax"))
        f.addRow("k min", self._number("matrix_kmin"))
        f.addRow("k max azimuth", self._dspin("matrix_azimuth", 0.0, 180.0, 1, 5.0,
                                              suffix=" deg from N"))

        f = self._box(pl, "Stress-dependent aperture",
                      "Brown & Bruhn (1998). Sigma 1, sigma 2 and the sigma 1 azimuth are "
                      "those of the Geomechanics group, in MPa.")
        f.addRow(self._check("closure_on", "Closure under normal stress (Walsh)"))
        f.addRow(self._check("slip_on", "Dilation of slipping fractures (tau > mu sigma n)"))
        f.addRow("C", self._number("slip_C", "Roughness scale factor (Brown 1995)"))
        f.addRow("D", self._number("slip_D", "Fractal dimension of the surface, 2-3"))
        f.addRow("mu", self._number("slip_mu", "Friction coefficient"))
        f.addRow("beta", self._number("slip_beta", "Slip as a fraction of fracture length"))
        f.addRow("Slipped aperture", self._radios("slip_rule", [
            ("variance", "variances add"), ("table1", "t0 + 3 sigma (B&B98)")]))
        def sync():
            mode = next(v for v, b in w["aperture_mode"].items() if b.isChecked())
            w["aperture"].setEnabled(mode == "constant")
            w["aperture_factor"].setEnabled(mode == "power_law")
            w["aperture_exponent"].setEnabled(mode == "power_law")
            for k in ("tanh_c0", "tanh_c1", "tanh_c2"):
                w[k].setEnabled(mode == "tanh")
            fit = w["connectivity_mode"]["fit"].isChecked()
            w["connectivity"].setEnabled(not fit)
            w["threshold_on"].setEnabled(fit)
            w["threshold"].setEnabled(fit and w["threshold_on"].isChecked())
            for k in ("matrix_kmax", "matrix_kmin", "matrix_azimuth"):
                w[k].setEnabled(w["matrix_on"].isChecked())
            slip = w["slip_on"].isChecked()
            for k in ("slip_C", "slip_D", "slip_mu", "slip_beta"):
                w[k].setEnabled(slip)
            for b in w["slip_rule"].values():
                b.setEnabled(slip)
        for key in ("aperture_mode", "connectivity_mode"):
            for b in w[key].values():
                b.toggled.connect(sync)
        for key in ("threshold_on", "matrix_on", "closure_on", "slip_on"):
            w[key].toggled.connect(sync)
        sync()
        f = self._box(pl, "Plots")
        self._plots(f, gid, ["perm_polar", "fabric_polar", "perm_summary"])

    def _page_network(self, pl, gid):
        f = self._box(pl, "Nodes and connectivity",
                      "Each trace end within the snap radius of another trace is one "
                      "Y-node. The snap radius is in pixels (the units of the input "
                      "file, before scaling), so node counts do not change with the "
                      "scaling.")
        f.addRow("Snap radius", self._dspin("snap_radius", 0.0, 1e9, 3, 0.5,
                                            suffix=" px"))
        f.addRow(self._check("censored", "Censor I-nodes on the map boundary"))
        band = self._dspin("boundary_tolerance", 0.0, 1e9, 3, 1.0, suffix=" px")
        band.setToolTip("I-nodes closer than this to the edge of the map (the box around "
                        "all traces) are censored: removed from the counts and drawn as "
                        "grey crosses. In pixels of the input file, like the snap radius. "
                        "0 = only I-nodes exactly on the edge (as MATLAB FracPaQ).")
        f.addRow("Boundary band", band)
        band.setEnabled(bool(DEFAULTS["censored"]))
        self.widgets["censored"].toggled.connect(band.setEnabled)
        self._plots(f, gid, ["node_map", "ternary"])
        f = self._box(pl, "Intensity P21 and density P20",
                      "Scan circles (Mauldon et al. 2001), to compare connectivity with "
                      "fracture intensity and density. Automatic radius = median trace "
                      "chord length.")
        f.addRow("Circle radius", self._dspin("radius", 0.0, 1e9, 4, 1.0, auto=True))
        f.addRow("Circles per axis", self._spin("n_circles", 0, 500, auto=True))
        self._plots(f, gid, ["p21", "p20", "scan_circles"])
        self._extra(f, "Save P21 and P20 grids...", lambda: self.save_intensity())
        f = self._box(pl, "Graphs", "Primal graph: nodes are intersections and ends. Dual "
                                    "graph: nodes are traces (Andresen et al. 2013).")
        self._plots(f, gid, ["primal_graph", "dual_map", "dual_abstract"])
        f.addRow(self._check("small_world", "Small-world comparison in metrics (slow)"))
        self._plots(f, gid, ["graph_metrics"])
        self._extra(f, "Save graph metrics file...", lambda: self.save_metrics(),
                    "Includes 100 random rewirings: can take minutes for large maps.")

    # -------------------------------------------------------------- status
    def _build_status(self):
        sb = self.statusBar()
        self.status_label = QLabel()
        sb.addWidget(self.status_label, 1)

    def set_status(self, text):
        self.status_label.setText(text)

    # ============================================================= behaviour
    def params(self):
        out = {}
        for key, w in self.widgets.items():
            if isinstance(w, dict):                  # radio buttons
                out[key] = next((v for v, b in w.items() if b.isChecked()), DEFAULTS[key])
            elif isinstance(w, QCheckBox):
                out[key] = w.isChecked()
            elif isinstance(w, QComboBox):
                out[key] = w.currentData()
            elif isinstance(w, (QSpinBox, QDoubleSpinBox)):
                v = w.value()
                out[key] = "" if (w.specialValueText() and v == w.minimum()) else v
            else:
                out[key] = w.text()
        return out

    # Plots that show K (in m\u00b2 or darcy) need a length unit (2026-11-21).
    K_ACTIONS = ("perm_polar", "perm_summary")

    def has_length_unit(self):
        """True when metres per map unit is known: typed, or from the unit."""
        typed = self.widgets["metres_per_unit"].text().strip()
        if typed:
            try:
                return float(typed) > 0
            except ValueError:
                return False
        return self.widgets["unit"].currentData() in METRES_PER_UNIT

    def _sync_k_unit(self):
        has = self.has_length_unit()
        ok = self.session.loaded and not self.busy
        for aid in self.K_ACTIONS:
            self.plot_buttons[aid].setEnabled(ok and has)
            check = self.plot_checks[aid]
            if not has:
                check.setChecked(False)
            check.setEnabled(has)
        for b in self.widgets["k_unit"].values():
            b.setEnabled(has)
        self.unit_warning.setVisible(not has)
        self.unit_warning.setText(
            "Set the length unit on the Data tab (mm, cm, m or km), or type the metres "
            "per map unit, to compute K. Without it only the fabric tensor is drawn.")

    def _update_enabled(self):
        ok = self.session.loaded and not self.busy
        for w in self.needs_data:
            w.setEnabled(ok)
        self._sync_k_unit()
        self.browse_btn.setEnabled(not self.busy)
        self.act_open.setEnabled(not self.busy)
        if ok:
            self.act_save_fig.setEnabled(self.plots.count() > 0)
            self.act_save_open.setEnabled(self.plots.count() > 0)

    def _tick_group(self, gid, state):
        for c in self.plot_checks.values():
            if c.property("group") == gid:
                c.setChecked(state)

    # ------------------------------------------------------- job plumbing
    def _start(self, label, fn, on_done, background=True):
        """Run fn(progress, step) and pass its result to on_done, in the background if
        asked; progress and step feed the progress panel (see _show_progress).
        ParamError -> message box; anything else -> traceback in the log."""
        if self.busy:
            return
        self.busy = True
        self._update_enabled()
        self.set_status(f"{label}...")
        self._task = {"label": label, "t0": time.monotonic(), "action": None, "step": None}
        self._show_progress()
        self._timer.start()
        QApplication.setOverrideCursor(Qt.BusyCursor)

        def finish():
            self.busy = False
            QApplication.restoreOverrideCursor()
            self._timer.stop()
            secs = time.monotonic() - self._task["t0"]
            self._task = None
            self.task_label.setText(f"{label}: finished in {self._fmt_secs(secs)}.")
            self.progress.setRange(0, 1)
            self.progress.setValue(0)
            self.progress.setTextVisible(False)
            self.elapsed_label.setText("")
            self._update_enabled()

        def ok(result):
            finish()
            try:
                on_done(result)
            except Exception as err:            # noqa: BLE001 -- shown, not fatal
                failed(err, traceback.format_exc())
                return
            if self.status_label.text().endswith("..."):
                self.set_status("Ready.")

        def failed(err, tb):
            finish()
            self.last_error = (err, tb)
            if isinstance(err, ParamError):
                self.set_status(f"{label}: {err}")
                QMessageBox.warning(self, APP_NAME, str(err))
            else:
                self.write_log(f"ERROR in {label}: {err}\n{tb}", header=None)
                self.bottom.setCurrentWidget(self.log)
                self.set_status(f"{label} failed: {err} (details in the Log)")

        def progress(i, n, text):
            if self._task is not None:
                self._task["action"] = (i, n, text)
                self._task["step"] = None
                self._show_progress()
            self.set_status(f"{label}: {text} ({i + 1}/{n})")

        def step(text, done, total):
            if self._task is not None:
                self._task["step"] = (text, done, total)
                self._show_progress()

        if not background:
            try:
                result = fn(lambda *a: None, lambda *a: None)
            except BaseException as err:        # noqa: BLE001
                failed(err, traceback.format_exc())
            else:
                ok(result)
            return
        job = _Job(fn)
        self._jobs.append(job.signals)
        job.signals.done.connect(ok)
        job.signals.failed.connect(failed)
        job.signals.progress.connect(progress)
        job.signals.step.connect(step)
        job.signals.done.connect(lambda *_: self._jobs.remove(job.signals))
        job.signals.failed.connect(lambda *_: self._jobs.remove(job.signals))
        self.pool.start(job)

    @staticmethod
    def _fmt_secs(secs):
        secs = int(round(secs))
        return f"{secs} s" if secs < 60 else f"{secs // 60} min {secs % 60:02d} s"

    def _show_progress(self):
        """Redraw the progress panel from self._task (also every 0.5 s while busy)."""
        task = self._task
        if task is None:
            return
        lines = [task["label"]]
        fraction = None
        if task["action"] is not None:
            i, n, text = task["action"]
            lines[0] = f"{task['label']}: {text} ({i + 1} of {n})"
            fraction = i / n if n else None
        if task["step"] is not None:
            text, done, total = task["step"]
            current = task["action"][2] if task["action"] is not None else task["label"]
            if text not in (current, task["label"]):    # not just the action's own name
                lines.append(text + (f": {done} of {total}" if total else "") + "...")
            if total:
                inner = done / total
                fraction = inner if task["action"] is None else \
                    (task["action"][0] + inner) / task["action"][1]
        self.task_label.setText("\n".join(lines))
        if fraction is None:
            self.progress.setRange(0, 0)               # busy bar: amount unknown
            self.progress.setTextVisible(False)
        else:
            self.progress.setRange(0, 1000)
            self.progress.setValue(int(round(1000 * min(max(fraction, 0.0), 1.0))))
            self.progress.setFormat(f"{100 * fraction:.0f}%")
            self.progress.setTextVisible(True)
        self.elapsed_label.setText(self._fmt_secs(time.monotonic() - task["t0"]))

    def wait_idle(self, timeout_ms=600_000):
        """Block until background work is finished and its results are shown (tests)."""
        self.pool.waitForDone(timeout_ms)
        for _ in range(5):
            QApplication.processEvents()

    # ---------------------------------------------------------- loading
    def browse(self):
        if self.busy:
            return
        start = os.path.dirname(self.session.path or "") or os.getcwd()
        if self.type_svg.isChecked():
            filters = "SVG files (*.svg);;Node files (*.txt);;All files (*)"
        else:
            filters = "Node files (*.txt);;SVG files (*.svg);;All files (*)"
        path, _ = QFileDialog.getOpenFileName(self, "Open fracture trace file", start, filters)
        if path:
            self.load(path)

    @staticmethod
    def _load_key(p):
        return (str(p["scale"]).strip(), bool(p["y_is_north"]), p["unit"])

    def _unit_changed(self):
        self._sync_k_unit()
        u = self.widgets["unit"].currentData()
        self.scale_label.setText(f"Scaling\n({u or 'units'} per pixel)")
        self._reload_if_changed()

    def _reload_if_changed(self):
        if not self.session.loaded or self.busy:
            return
        p = self.params()
        key = self._load_key(p)
        if key != getattr(self, "_loaded_with", key):
            self.write_log("Coordinates or unit changed: reloading the file. Plots already "
                           "open were drawn with the previous settings.", header=None)
            self.load(self.session.path)

    def load(self, path):
        (self.type_svg if path.lower().endswith(".svg") else self.type_node).setChecked(True)
        params = self.params()

        def work(progress, step):
            summary = self.session.load(path, params)
            return summary, self.session.summary_values()

        def done(result):
            summary, values = result
            self._loaded_with = self._load_key(params)
            self.path_edit.setText(os.path.basename(path))
            self.path_edit.setToolTip(path)
            self._show_stats(values)
            self.write_log(summary, header=f"Loaded {os.path.basename(path)}")
            self.set_status(f"Loaded {os.path.basename(path)}: "
                            f"{values['Traces']} traces, {values['Segments']} segments.")
            self._update_enabled()
            self.run_actions(["trace_map"])

        self._start("Loading", work, done)

    def _show_stats(self, values):
        t = self.stats_table
        t.setRowCount(0)
        for name, v in values.items():
            r = t.rowCount()
            t.insertRow(r)
            t.setItem(r, 0, QTableWidgetItem(name))
            item = QTableWidgetItem(_fmt(v))
            item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            item.setData(Qt.UserRole, v)
            t.setItem(r, 1, item)
        t.verticalHeader().setDefaultSectionSize(t.fontMetrics().height() + 4)
        self.stats_empty.hide()
        t.show()

    # ---------------------------------------------------------- plotting
    def run_ticked(self):
        ids = [aid for aid, c in self.plot_checks.items() if c.isChecked()]
        if not ids:
            QMessageBox.information(self, APP_NAME, "Tick the plots to draw first (in any "
                                    "group), or use a plot's own Plot button.")
            return
        self.run_actions(ids)

    def run_actions(self, action_ids):
        """Run controller actions in order; slow ones (or several) in the background."""
        if not self.session.loaded or self.busy:
            return
        params = self.params()
        background = len(action_ids) > 1 or any(ACTIONS_BY_ID[a].slow for a in action_ids)

        def work(progress, step):
            results = []
            for i, aid in enumerate(action_ids):
                if len(action_ids) > 1:
                    progress(i, len(action_ids), ACTIONS_BY_ID[aid].label)
                try:
                    results.append((aid, self.session.run(aid, params, step=step), None))
                except ParamError as err:
                    results.append((aid, None, err))
                    break                       # same bad value would stop the rest too
            return results

        label = ACTIONS_BY_ID[action_ids[0]].label if len(action_ids) == 1 else \
            f"Running {len(action_ids)} plots"
        self._start(label, work, self._show_outputs, background)

    def _show_outputs(self, results):
        last_tab = None
        for aid, out, err in results:
            action = ACTIONS_BY_ID[aid]
            if err is not None:
                self.set_status(f"{action.label}: {err}")
                QMessageBox.warning(self, APP_NAME, f"{action.label}\n\n{err}")
                continue
            if out.text:
                self.write_log(out.text, header=action.label)
            if out.values and action.tab != "data":     # data summary: Statistics panel
                self.add_results(TAB_TITLES.get(action.tab, action.tab), out.values)
            if out.figure is not None:
                last_tab = self.show_figure(aid, out.figure)
            elif out.values:
                self.bottom.setCurrentIndex(0)
        if last_tab is not None:
            self.plots.setCurrentWidget(last_tab)
        done = [ACTIONS_BY_ID[a].label for a, o, e in results if e is None]
        if done:
            self.set_status("Done: " + ", ".join(done) + ".")

    def show_figure(self, aid, figure):
        """Open the figure in a tab: a new one next to the old if "Keep previous
        plots" is ticked (labelled #2, #3, ...), else in place of the old one."""
        old = self.plot_tabs.get(aid)
        keep = old is not None and self.keep_previous.isChecked()
        if old is None:
            serial = 1
        elif keep:
            serial = self.plot_serial.get(aid, 1) + 1
        else:
            serial = old.serial
        self.plot_serial[aid] = max(self.plot_serial.get(aid, 0), serial)
        label = ACTIONS_BY_ID[aid].label
        title = label if serial == 1 else f"{label} #{serial}"
        tab = PlotTab(aid, figure, self.save_figure, serial=serial)
        if old is None:
            self.plots.addTab(tab, title)
        elif keep:
            self.plots.insertTab(self.plots.indexOf(old) + 1, tab, title)
        else:
            index = self.plots.indexOf(old)
            self.plots.removeTab(index)
            old.deleteLater()
            self.plots.insertTab(index, tab, title)
        self.plots.setTabToolTip(self.plots.indexOf(tab), title)
        self.plot_tabs[aid] = tab
        self.plot_stack.setCurrentIndex(1)
        self._update_enabled()
        return tab

    def _close_plot(self, index):
        tab = self.plots.widget(index)
        self.plots.removeTab(index)
        if isinstance(tab, PlotTab):
            if self.plot_tabs.get(tab.action_id) is tab:
                self.plot_tabs.pop(tab.action_id)
                others = [self.plots.widget(i) for i in range(self.plots.count())
                          if getattr(self.plots.widget(i), "action_id", None) == tab.action_id]
                if others:
                    self.plot_tabs[tab.action_id] = others[-1]
            if not any(getattr(self.plots.widget(i), "action_id", None) == tab.action_id
                       for i in range(self.plots.count())):
                self.plot_serial.pop(tab.action_id, None)
            tab.deleteLater()
        if self.plots.count() == 0:
            self.plot_stack.setCurrentIndex(0)
        self._update_enabled()

    # ------------------------------------------------------- results/log
    def write_log(self, text, header=""):
        if header:
            self.log.appendPlainText(f"--- {header} ---")
        self.log.appendPlainText(text.rstrip() + "\n")

    def add_results(self, analysis, values):
        t = self.results
        for name, v in values.items():
            key = (analysis, name)
            row = self.result_rows.get(key)
            if row is None:
                row = t.rowCount()
                t.insertRow(row)
                self.result_rows[key] = row
                t.setItem(row, 0, QTableWidgetItem(analysis))
                t.setItem(row, 1, QTableWidgetItem(name))
            item = QTableWidgetItem(_fmt(v))
            item.setData(Qt.UserRole, v)
            item.setToolTip(repr(v))
            t.setItem(row, 2, item)
        if values:
            t.scrollToItem(t.item(row, 0))

    def result(self, analysis, name):
        """The raw value shown in the results table (None if absent)."""
        row = self.result_rows.get((analysis, name))
        return None if row is None else self.results.item(row, 2).data(Qt.UserRole)

    def clear_results(self):
        self.results.setRowCount(0)
        self.result_rows.clear()
        self.log.clear()

    def save_results(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save results table",
                                              f"{self.tag()}_results.csv", "CSV (*.csv)")
        if not path:
            return
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["analysis", "quantity", "value"])
            for r in range(self.results.rowCount()):
                w.writerow([self.results.item(r, 0).text(), self.results.item(r, 1).text(),
                            self.results.item(r, 2).data(Qt.UserRole)])
        self.set_status(f"Results saved: {path}")

    def save_log(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save log", f"{self.tag()}_log.txt",
                                              "Text (*.txt)")
        if path:
            Path(path).write_text(self.log.toPlainText())
            self.set_status(f"Log saved: {path}")

    # ---------------------------------------------------------- saving
    def tag(self):
        return self.tag_edit.text().strip() or "Run1"

    def dpi(self):
        return self.widgets["dpi"].value()

    def fig_format(self):
        return self.format_combo.currentData()

    @staticmethod
    def _tab_stem(tab):
        return tab.action_id if tab.serial == 1 else f"{tab.action_id}_{tab.serial}"

    def _ask_folder(self, title):
        folder = QFileDialog.getExistingDirectory(self, title, os.getcwd())
        return folder or None

    def save_figure(self, tab=None, path=None):
        tab = tab or self.plots.currentWidget()
        if not isinstance(tab, PlotTab):
            return
        if path is None:
            fmt = self.fig_format()
            filters = {"png": "PNG (*.png)", "tiff": "TIFF (*.tiff *.tif)", "pdf": "PDF (*.pdf)"}
            order = [fmt] + [f for f, _ in FIGURE_FORMATS if f != fmt]
            path, chosen = QFileDialog.getSaveFileName(
                self, "Save figure", f"{self.tag()}_{self._tab_stem(tab)}.{fmt}",
                ";;".join(filters[f] for f in order))
            if not path:
                return
            if not path.lower().endswith((".png", ".tif", ".tiff", ".pdf")):
                ext = next(f for f, flt in filters.items() if flt == chosen) if chosen else fmt
                path += f".{ext}"
        if not path.lower().endswith((".png", ".tif", ".tiff", ".pdf")):
            QMessageBox.warning(self, APP_NAME, "Figures can be saved as .png, .tiff or .pdf.")
            return
        tab.figure.savefig(path, dpi=self.dpi())
        self.set_status(f"Figure saved: {path}")
        return path

    def save_open_plots(self, folder=None):
        folder = folder or self._ask_folder("Folder for the open plots")
        if not folder:
            return
        out = os.path.join(folder, self.tag())
        os.makedirs(out, exist_ok=True)
        saved = []
        for i in range(self.plots.count()):
            tab = self.plots.widget(i)
            path = os.path.join(out, f"{self.tag()}_{self._tab_stem(tab)}.{self.fig_format()}")
            tab.figure.savefig(path, dpi=self.dpi())
            saved.append(path)
        self.write_log("\n".join(saved), header=f"Saved {len(saved)} plots")
        self.set_status(f"Saved {len(saved)} plots in {out}")
        return saved

    def _save_job(self, label, fn):
        self._start(label, lambda progress, step: fn(), lambda text: (
            self.write_log(text, header=label), self.set_status(f"{label}: done.")))

    def run_all(self, folder=None):
        folder = folder or self._ask_folder("Folder for every plot and export")
        if not folder:
            return
        out = os.path.join(folder, self.tag())
        params = self.params()
        fmt = self.fig_format()

        def work(progress, step):
            return self.session.run_all(out, params, progress=progress, fmt=fmt, step=step)

        self._start("Running every plot", work,
                    lambda text: (self.write_log(text, header=f"Saved every plot in {out}"),
                                  self.set_status(f"Every plot saved in {out}.")))

    def save_lengths(self, folder=None):
        folder = folder or self._ask_folder("Folder for the length files")
        if folder:
            self._save_job("Saving lengths", lambda: self.session.save_lengths(folder))

    def save_fit_report(self, path=None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save MLE report",
                                                  f"{self.tag()}_mle_report.txt", "Text (*.txt)")
        if path:
            params = self.params()
            self._save_job("Saving MLE report",
                           lambda: self.session.save_fit_report(path, params))

    def save_metrics(self, path=None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save graph metrics",
                                                  f"{self.tag()}_graph_metrics.txt",
                                                  "Text (*.txt)")
        if path:
            params = self.params()
            self._save_job("Saving graph metrics",
                           lambda: self.session.save_graph_metrics(path, params))

    def save_intensity(self, folder=None):
        folder = folder or self._ask_folder("Folder for the P21 and P20 grids")
        if folder:
            params = self.params()
            self._save_job("Saving P21/P20", lambda: self.session.save_intensity(folder, params))

    def convert_svg(self):
        path, _ = QFileDialog.getOpenFileName(self, "SVG to convert", os.getcwd(),
                                              "SVG files (*.svg)")
        if not path:
            return
        split = QMessageBox.question(
            self, APP_NAME, "Write one node file per stroke colour?",
            QMessageBox.Yes | QMessageBox.No, QMessageBox.No) == QMessageBox.Yes
        self._save_job("Converting SVG", lambda: self.session.convert_svg(path, split))

    # ------------------------------------------------------------- misc
    def about(self):
        QMessageBox.about(
            self, f"About {APP_NAME}",
            f"<h3>{APP_NAME} {VERSION}</h3>"
            "<p>Fracture Pattern Quantification in Python: a reimplementation of the "
            "MATLAB toolbox FracPaQ 2.8 (Healy &amp; Rizzo 2021).</p>"
            "<p>Roberto Emanuele Rizzo, David Healy. GNU General Public License v3 "
            "(GPL-3.0).</p>")

    def closeEvent(self, event):
        if self.busy:
            answer = QMessageBox.question(
                self, APP_NAME, "A step is still running. Quit when it has finished?",
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No)
            if answer != QMessageBox.Yes:
                event.ignore()
                return
        self.pool.waitForDone()
        event.accept()


# ----------------------------------------------------------------------- main
def make_app(argv=None):
    """The QApplication, with the FracPaQPy name and icon (also the macOS Dock icon)."""
    app = QApplication.instance()
    if app is None:
        QGuiApplication.setHighDpiScaleFactorRoundingPolicy(
            Qt.HighDpiScaleFactorRoundingPolicy.PassThrough)
        app = QApplication(list(argv or sys.argv))
    app.setApplicationName(APP_NAME)
    app.setApplicationDisplayName(APP_NAME)
    app.setApplicationVersion(VERSION)
    app.setOrganizationName(APP_NAME)
    app.setWindowIcon(app_icon())
    return app


def main(argv=None):
    argv = list(sys.argv if argv is None else argv)
    app = make_app(argv)
    win = FracPaQWindow()
    win.show()
    if len(argv) > 1 and os.path.isfile(argv[1]):
        win.load(os.path.abspath(argv[1]))
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
