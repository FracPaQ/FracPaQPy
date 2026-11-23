"""
app.py -- a simple tkinter front end for FracPaQPy.

One window:
  * left, top:    the input file and its scale, then one tab per part of the
                  analysis (Data, Maps, Lengths & angles, MLE statistics, Network,
                  Intensity & density, Geomechanics, Permeability), stacked down
                  the side. Each tab has its settings and one button per plot.
  * left, bottom: a log of the numbers each step reports.
  * right:        the current plot, as large as the window allows, with the usual
                  matplotlib toolbar (zoom, pan, save).
The dividers between the panels can be dragged. FONT_SIZE and TAB_PADDING below
set the text size and the tab size.

Slow steps (network topology, scan circles, MLE fits) run in a background
thread so the window stays responsive. All the analysis lives in
controller.py; this file only builds widgets and passes values to it.

Run:  python -m fracpaqpy.gui     or     python run_gui.py
"""
from __future__ import annotations

import os
import queue
import sys
import threading
import traceback

import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from tkinter import font as tkfont

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk  # noqa: E402

from .controller import ACTIONS, DEFAULTS, TABS, ParamError, Session  # noqa: E402
# Import the plotting modules (and pyplot) here, in the main thread, rather than
# for the first time inside a worker thread.
from .. import plotting  # noqa: E402,F401
from ..plotting import (connectivity, distributions, maps, node_map,  # noqa: E402,F401
                        permeability_plot, rose)

PAD = 4
FONT_SIZE = 8           # minimum size (points) for the window's text; plots are unaffected
TAB_PADDING = (14, 9)   # (horizontal, vertical) padding round each tab name


class FracPaQApp:
    def __init__(self, root, synchronous=False):
        """synchronous=True runs every step in the calling thread (used by tests)."""
        self.root = root
        self.synchronous = synchronous
        self.session = Session()
        self.vars = {}
        self.action_buttons = []
        self.figure = None
        self.canvas = None
        self.toolbar = None
        self.busy = False
        self._queue = queue.Queue()

        root.title("FracPaQPy")
        root.geometry("1600x1000")
        root.minsize(1150, 720)
        root.protocol("WM_DELETE_WINDOW", self._close)

        self._set_fonts()
        self._make_vars()
        self._build()
        self._set_loaded_state()

    # ------------------------------------------------------------------ setup
    def _set_fonts(self):
        """Enlarge Tk's named fonts (to FONT_SIZE, and at least 2 points above the system's
        own size, so they grow on every platform) and style the tabs."""
        for name in ("TkDefaultFont", "TkTextFont", "TkMenuFont", "TkHeadingFont",
                     "TkCaptionFont", "TkTooltipFont", "TkFixedFont"):
            try:
                f = tkfont.nametofont(name)
            except tk.TclError:
                continue
            current = abs(int(f.cget("size"))) or FONT_SIZE
            f.configure(size=max(FONT_SIZE, current + 2))
        self.fixed_font = tkfont.nametofont("TkFixedFont")
        style = ttk.Style(self.root)
        tab_font = tkfont.nametofont("TkDefaultFont").copy()
        tab_font.configure(size=FONT_SIZE + 1, weight="bold")
        self._tab_font = tab_font            # keep a reference so Tk does not drop it
        # Tabs stacked down the left edge of the panel: eight tabs at this size
        # would not fit in one row across it.
        style.configure("Side.TNotebook", tabposition="wn")
        style.configure("Side.TNotebook.Tab", padding=TAB_PADDING, font=tab_font, anchor="w")

    def _make_vars(self):
        for key, value in DEFAULTS.items():
            if isinstance(value, bool):
                self.vars[key] = tk.BooleanVar(value=value)
            else:
                self.vars[key] = tk.StringVar(value=value)
        self.vars["path"] = tk.StringVar(value="")
        self.vars["split_colours"] = tk.BooleanVar(value=False)
        self.status = tk.StringVar(value="No data loaded.")

    def params(self):
        return {k: v.get() for k, v in self.vars.items()}

    def _build(self):
        outer = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)

        # ---- status bar (packed first so it keeps its place at the bottom)
        bar = ttk.Frame(self.root, padding=(PAD, 2))
        bar.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Label(bar, textvariable=self.status).pack(side=tk.LEFT)
        self.progress = ttk.Progressbar(bar, mode="indeterminate", length=180)
        self.progress.pack(side=tk.RIGHT)
        outer.pack(fill=tk.BOTH, expand=True)

        left = ttk.PanedWindow(outer, orient=tk.VERTICAL)
        plot_area = ttk.Frame(outer)
        outer.add(left, weight=0)
        outer.add(plot_area, weight=1)

        # ---- left, upper: input + tabs
        controls = ttk.Frame(left, padding=PAD)
        controls.columnconfigure(0, weight=1)
        controls.rowconfigure(1, weight=1)
        self._build_input(controls).grid(row=0, column=0, sticky="ew")
        self.notebook = ttk.Notebook(controls, style="Side.TNotebook")
        self.notebook.grid(row=1, column=0, sticky="nsew", pady=(PAD, 0))
        builders = {
            "data": self._tab_data, "maps": self._tab_maps, "dist": self._tab_dist,
            "stats": self._tab_stats, "net": self._tab_net,
            "intensity": self._tab_intensity, "geomech": self._tab_geomech,
            "perm": self._tab_perm,
        }
        for tab_id, title in TABS:
            frame = ttk.Frame(self.notebook, padding=(2 * PAD, PAD))
            frame.columnconfigure(0, weight=1)
            builders[tab_id](frame)
            self.notebook.add(frame, text=title)

        # ---- left, lower: results log
        log_area = ttk.Frame(left, padding=PAD)
        log_area.columnconfigure(0, weight=1)
        log_area.rowconfigure(1, weight=1)
        header = ttk.Frame(log_area)
        header.grid(row=0, column=0, columnspan=2, sticky="ew")
        ttk.Label(header, text="Results").pack(side=tk.LEFT, padx=PAD)
        ttk.Button(header, text="Clear", command=self.clear_log).pack(side=tk.RIGHT, padx=PAD)
        ttk.Button(header, text="Save log...", command=self.save_log).pack(side=tk.RIGHT)
        self.log = tk.Text(log_area, height=10, width=60, wrap="word", font=self.fixed_font,
                           state="disabled")
        scroll = ttk.Scrollbar(log_area, orient=tk.VERTICAL, command=self.log.yview)
        self.log.configure(yscrollcommand=scroll.set)
        self.log.grid(row=1, column=0, sticky="nsew")
        scroll.grid(row=1, column=1, sticky="ns")

        left.add(controls, weight=3)
        left.add(log_area, weight=1)

        # ---- right: the plot, as large as the window allows
        self.plot_holder = ttk.Frame(plot_area)
        self.toolbar_holder = ttk.Frame(plot_area)
        buttons = ttk.Frame(plot_area)
        buttons.pack(side=tk.TOP, fill=tk.X)
        self.toolbar_holder.pack(side=tk.BOTTOM, fill=tk.X)
        self.plot_holder.pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        ttk.Button(buttons, text="Save figure...", command=self.save_figure).pack(
            side=tk.LEFT, padx=PAD, pady=PAD)
        ttk.Label(buttons, text="DPI").pack(side=tk.LEFT)
        ttk.Entry(buttons, textvariable=self.vars["dpi"], width=6).pack(side=tk.LEFT, padx=PAD)
        self.placeholder = ttk.Label(
            self.plot_holder, anchor="center", justify="center",
            text="Choose a fracture trace file (.txt or .svg) and press Load.\n"
                 "Then pick a tab on the left and press a button to draw a plot.")
        self.placeholder.pack(fill=tk.BOTH, expand=True)

    # ---------------------------------------------------------- small widgets
    def _row(self, parent, row, label, key, width=10, note=None):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", pady=1)
        ttk.Entry(parent, textvariable=self.vars[key], width=width).grid(
            row=row, column=1, sticky="w", pady=1)
        if note:
            ttk.Label(parent, text=note, foreground="gray40").grid(
                row=row, column=2, sticky="w", padx=(PAD, 0))

    def _check(self, parent, row, label, key, column=0, columnspan=3):
        ttk.Checkbutton(parent, text=label, variable=self.vars[key]).grid(
            row=row, column=column, columnspan=columnspan, sticky="w", pady=1)

    def _settings(self, frame, row=0, title="Settings"):
        box = ttk.LabelFrame(frame, text=title, padding=PAD)
        box.grid(row=row, column=0, sticky="ew", pady=(0, PAD))
        return box

    def _plot_buttons(self, frame, tab_id, row):
        box = ttk.LabelFrame(frame, text="Plots", padding=PAD)
        box.grid(row=row, column=0, sticky="ew", pady=(0, PAD))
        box.columnconfigure(0, weight=1)
        box.columnconfigure(1, weight=1)
        actions = [a for a in ACTIONS if a.tab == tab_id]
        for i, action in enumerate(actions):
            b = ttk.Button(box, text=action.label,
                           command=lambda a=action.id: self.run_action(a))
            b.grid(row=i // 2, column=i % 2, sticky="ew", padx=2, pady=2)
            self.action_buttons.append(b)
        return box

    def _extra_button(self, parent, row, text, command, column=0, columnspan=2):
        b = ttk.Button(parent, text=text, command=command)
        b.grid(row=row, column=column, columnspan=columnspan, sticky="ew", padx=2, pady=2)
        self.action_buttons.append(b)
        return b

    def _note(self, frame, row, text):
        ttk.Label(frame, text=text, foreground="gray35", wraplength=380,
                  justify="left").grid(row=row, column=0, sticky="w", pady=(0, PAD))

    # ------------------------------------------------------------------ input
    def _build_input(self, parent):
        box = ttk.LabelFrame(parent, text="Input", padding=PAD)
        box.columnconfigure(1, weight=1)
        ttk.Label(box, text="File").grid(row=0, column=0, sticky="w")
        ttk.Entry(box, textvariable=self.vars["path"], width=30).grid(
            row=0, column=1, sticky="ew", padx=PAD)
        ttk.Button(box, text="Browse...", command=self.browse).grid(row=0, column=2)
        ttk.Label(box, text="Scale").grid(row=1, column=0, sticky="w")
        ttk.Entry(box, textvariable=self.vars["scale"], width=10).grid(
            row=1, column=1, sticky="w", padx=PAD)
        ttk.Label(box, text="units per pixel", foreground="gray40").grid(
            row=1, column=2, sticky="w")
        ttk.Checkbutton(box, text="y axis points north (geographic coordinates)",
                        variable=self.vars["y_is_north"]).grid(
            row=2, column=0, columnspan=3, sticky="w")
        ttk.Button(box, text="Load", command=self.load).grid(
            row=3, column=0, columnspan=3, sticky="ew", pady=(PAD, 0))
        return box

    # ------------------------------------------------------------------- tabs
    def _tab_data(self, f):
        self._plot_buttons(f, "data", 0)
        box = self._settings(f, 1, "Save and convert")
        box.columnconfigure(0, weight=1)
        box.columnconfigure(1, weight=1)
        self._extra_button(box, 0, "Save trace and segment lengths...", self.save_lengths)
        self._extra_button(box, 1, "Save every plot to a folder...", self.save_all)
        ttk.Separator(box, orient=tk.HORIZONTAL).grid(row=2, column=0, columnspan=2,
                                                      sticky="ew", pady=PAD)
        b = ttk.Button(box, text="Convert SVG to node file...", command=self.convert_svg)
        b.grid(row=3, column=0, columnspan=2, sticky="ew", padx=2, pady=2)
        ttk.Checkbutton(box, text="one file per stroke colour",
                        variable=self.vars["split_colours"]).grid(
            row=4, column=0, columnspan=2, sticky="w")
        self._note(f, 2, "Saving every plot runs each tab with its current settings, "
                         "using the DPI above the plot. The network small-world option "
                         "can make this slow for large maps.")

    def _tab_maps(self, f):
        self._note(f, 0, "Each segment coloured by the length of its trace, its own "
                         "length, or its strike.")
        self._plot_buttons(f, "maps", 1)

    def _tab_dist(self, f):
        box = self._settings(f)
        self._row(box, 0, "Length bins", "hist_bins", 6)
        self._row(box, 1, "Strike bins", "angle_bins", 6)
        self._row(box, 2, "Rose bins", "rose_bins", 6)
        self._row(box, 9, "Strike colour classes", "strike_classes", 6,
                  "degrees, divides 180; 0 = continuous")
        self._check(box, 3, "Equal-area rose", "rose_equal_area")
        ttk.Label(box, text="Log-log uses").grid(row=4, column=0, sticky="w")
        radios = ttk.Frame(box)
        radios.grid(row=4, column=1, columnspan=2, sticky="w")
        ttk.Radiobutton(radios, text="trace lengths", variable=self.vars["loglog_data"],
                        value="trace").pack(side=tk.LEFT)
        ttk.Radiobutton(radios, text="segment lengths", variable=self.vars["loglog_data"],
                        value="segment").pack(side=tk.LEFT)
        self._plot_buttons(f, "dist", 1)

    def _tab_stats(self, f):
        box = self._settings(f)
        ttk.Label(box, text="Fit").grid(row=0, column=0, sticky="w")
        radios = ttk.Frame(box)
        radios.grid(row=0, column=1, columnspan=2, sticky="w")
        ttk.Radiobutton(radios, text="trace lengths", variable=self.vars["mle_data"],
                        value="trace").pack(side=tk.LEFT)
        ttk.Radiobutton(radios, text="segment lengths", variable=self.vars["mle_data"],
                        value="segment").pack(side=tk.LEFT)
        ttk.Label(box, text="Compare power law with:").grid(row=1, column=0, columnspan=3,
                                                           sticky="w", pady=(PAD, 0))
        self._check(box, 2, "lognormal", "mle_lognormal")
        self._check(box, 3, "exponential", "mle_exponential")
        self._check(box, 4, "truncated power law", "mle_truncated_power_law")
        buttons = self._plot_buttons(f, "stats", 1)
        self._extra_button(buttons, 10, "Save fit report...", self.save_fit_report)
        self._note(f, 2, "Maximum-likelihood fits use the 'powerlaw' package "
                         "(Alstott et al. 2014).")

    def _tab_net(self, f):
        box = self._settings(f)
        self._row(box, 0, "Snap radius", "snap_radius", 8, "px (file units)")
        self._check(box, 1, "Censor I-nodes on the map boundary", "censored")
        self._row(box, 4, "Boundary band", "boundary_tolerance", 8, "px (file units)")
        self._check(box, 2, "Small-world comparison in metrics (slow)", "small_world")
        ttk.Label(box, text="Y-nodes").grid(row=3, column=0, sticky="w")
        radios = ttk.Frame(box)
        radios.grid(row=3, column=1, columnspan=2, sticky="w")
        ttk.Radiobutton(radios, text="one per trace end", variable=self.vars["y_count"],
                        value="per_end").pack(side=tk.LEFT)
        ttk.Radiobutton(radios, text="merged (MATLAB)", variable=self.vars["y_count"],
                        value="merged").pack(side=tk.LEFT)
        buttons = self._plot_buttons(f, "net", 1)
        self._extra_button(buttons, 10, "Save graph metrics file...", self.save_metrics)
        self._note(f, 2, "Snap radius: trace ends closer than this to another trace count "
                         "as Y-nodes; in pixels of the input file, before scaling. The "
                         "metrics file includes 100 random rewirings and "
                         "can take minutes for large maps.")

    def _tab_intensity(self, f):
        box = self._settings(f)
        self._row(box, 0, "Circle radius", "radius", 8, "blank = automatic")
        self._row(box, 1, "Circles per axis", "n_circles", 8, "blank = automatic")
        buttons = self._plot_buttons(f, "intensity", 1)
        self._extra_button(buttons, 10, "Save P21 and P20 grids...", self.save_intensity)
        self._note(f, 2, "Automatic radius = median trace chord length "
                         "(Mauldon et al. 2001 scan circles).")

    def _tab_geomech(self, f):
        box = self._settings(f)
        self._row(box, 0, "Sigma 1", "sigma1", 8, "maximum principal stress")
        self._row(box, 1, "Sigma 2", "sigma2", 8, "minimum principal stress")
        self._row(box, 2, "Sigma 1 azimuth", "theta", 8, "degrees from north")
        self._plot_buttons(f, "geomech", 1)
        self._note(f, 2, "Slip and dilation tendency after Morris et al. (1996).")

    def _tab_perm(self, f):
        box = self._settings(f)
        ttk.Radiobutton(box, text="Constant aperture", variable=self.vars["aperture_mode"],
                        value="constant").grid(row=0, column=0, columnspan=3, sticky="w")
        self._row(box, 1, "    aperture", "aperture", 10, "m")
        ttk.Radiobutton(box, text="Aperture = factor x length ^ exponent",
                        variable=self.vars["aperture_mode"],
                        value="power_law").grid(row=2, column=0, columnspan=3, sticky="w")
        self._row(box, 3, "    factor", "aperture_factor", 10)
        self._row(box, 4, "    exponent", "aperture_exponent", 10)
        self._row(box, 5, "Connectivity", "connectivity", 10, "lambda")
        self._row(box, 6, "Metres per map unit", "metres_per_unit", 10,
                  "required (lengths, apertures in m)")
        ttk.Label(box, text="K shown in").grid(row=7, column=0, sticky="w")
        radios = ttk.Frame(box)
        radios.grid(row=7, column=1, columnspan=2, sticky="w")
        for value, text in (("m2", "m\u00b2"), ("D", "darcy"), ("mD", "millidarcy")):
            ttk.Radiobutton(radios, text=text, variable=self.vars["k_unit"],
                            value=value).pack(side=tk.LEFT)
        self._plot_buttons(f, "perm", 1)
        self._note(f, 2, "Oda (1986) crack tensor with parallel-plate flow, in SI units "
                         "(K in m\u00b2; 1 D = 9.869e-13 m\u00b2).")

    # ---------------------------------------------------------------- running
    def _set_loaded_state(self):
        state = "normal" if (self.session.loaded and not self.busy) else "disabled"
        for b in self.action_buttons:
            b.configure(state=state)

    def _start(self, label, work, done):
        """Run work() (in a thread unless synchronous) and pass its result to done()."""
        if self.busy:
            return
        self.busy = True
        self._set_loaded_state()
        self.status.set(f"{label}...")
        self.progress.start(12)

        def call():
            try:
                return work(), None
            except ParamError as err:
                return None, str(err)
            except Exception as err:          # show anything unexpected, keep the window alive
                return None, f"{type(err).__name__}: {err}\n\n{traceback.format_exc()}"

        if self.synchronous:
            self._finish(label, *call(), done)
            return

        threading.Thread(target=lambda: self._queue.put(call()), daemon=True).start()
        self._poll(label, done)

    def _poll(self, label, done):
        try:
            result, error = self._queue.get_nowait()
        except queue.Empty:
            self.root.after(60, lambda: self._poll(label, done))
            return
        self._finish(label, result, error, done)

    def _finish(self, label, result, error, done):
        self.progress.stop()
        self.busy = False
        self._set_loaded_state()
        if error is not None:
            self.status.set(f"{label}: failed")
            self.write_log(f"[{label}] {error}")
            messagebox.showerror("FracPaQPy", error.split("\n\n")[0])
            return
        self.status.set(f"{label}: done")
        done(result)

    def run_action(self, action_id):
        action = next(a for a in ACTIONS if a.id == action_id)
        params = self.params()

        def done(out):
            if out.figure is not None:
                self.show_figure(out.figure)
            if out.text:
                self.write_log(f"[{action.label}]\n{out.text}")
        self._start(action.label, lambda: self.session.run(action_id, params), done)

    # ---------------------------------------------------------------- figure
    def show_figure(self, fig):
        if self.placeholder is not None:
            self.placeholder.destroy()
            self.placeholder = None
        if self.canvas is not None:
            self.canvas.get_tk_widget().destroy()
        if self.toolbar is not None:
            self.toolbar.destroy()
        self.figure = fig
        self.canvas = FigureCanvasTkAgg(fig, master=self.plot_holder)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.toolbar = NavigationToolbar2Tk(self.canvas, self.toolbar_holder, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side=tk.LEFT, fill=tk.X)

    def save_figure(self):
        if self.figure is None:
            messagebox.showinfo("FracPaQPy", "There is no plot to save yet.")
            return
        path = filedialog.asksaveasfilename(
            title="Save figure", defaultextension=".png",
            filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg"), ("All", "*.*")])
        if not path:
            return
        try:
            dpi = int(float(self.vars["dpi"].get()))
        except ValueError:
            dpi = 300
        self.figure.savefig(path, dpi=dpi)
        self.write_log(f"Figure saved: {path}")

    # ------------------------------------------------------------------- log
    def write_log(self, text):
        self.log.configure(state="normal")
        self.log.insert("end", text.rstrip() + "\n\n")
        self.log.see("end")
        self.log.configure(state="disabled")

    def clear_log(self):
        self.log.configure(state="normal")
        self.log.delete("1.0", "end")
        self.log.configure(state="disabled")

    def save_log(self):
        path = filedialog.asksaveasfilename(title="Save results log", defaultextension=".txt",
                                            filetypes=[("Text", "*.txt")])
        if path:
            with open(path, "w") as fh:
                fh.write(self.log.get("1.0", "end"))

    # ----------------------------------------------------------- file actions
    def browse(self):
        path = filedialog.askopenfilename(
            title="Open fracture trace file",
            filetypes=[("FracPaQ node or SVG", "*.txt *.svg"), ("Node file", "*.txt"),
                       ("SVG", "*.svg"), ("All", "*.*")])
        if path:
            self.vars["path"].set(path)

    def load(self):
        path = self.vars["path"].get().strip()
        params = self.params()

        def done(summary):
            self.write_log(f"[Loaded]\n{summary}")
            self.root.title(f"FracPaQPy: {os.path.basename(path)}")
            self.run_action("trace_map")
        self._start("Loading", lambda: self.session.load(path, params), done)

    def _folder(self, title):
        return filedialog.askdirectory(title=title, mustexist=False)

    def save_lengths(self):
        folder = self._folder("Folder for the length lists")
        if folder:
            self._start("Saving lengths", lambda: self.session.save_lengths(folder),
                        self.write_log)

    def save_all(self):
        folder = self._folder("Folder for all plots")
        if not folder:
            return
        params = self.params()
        self._start("Saving every plot", lambda: self.session.run_all(folder, params),
                    lambda log: self.write_log("[Saved every plot]\n" + log))

    def save_fit_report(self):
        path = filedialog.asksaveasfilename(title="Save MLE report", defaultextension=".txt",
                                            filetypes=[("Text", "*.txt")])
        if path:
            params = self.params()
            self._start("Saving MLE report",
                        lambda: self.session.save_fit_report(path, params), self.write_log)

    def save_metrics(self):
        path = filedialog.asksaveasfilename(title="Save graph metrics",
                                            defaultextension=".txt",
                                            filetypes=[("Text", "*.txt")])
        if path:
            params = self.params()
            self._start("Saving graph metrics",
                        lambda: self.session.save_graph_metrics(path, params), self.write_log)

    def save_intensity(self):
        folder = self._folder("Folder for the P21 and P20 grids")
        if folder:
            params = self.params()
            self._start("Saving P21/P20", lambda: self.session.save_intensity(folder, params),
                        self.write_log)

    def convert_svg(self):
        path = filedialog.askopenfilename(title="SVG to convert",
                                          filetypes=[("SVG", "*.svg"), ("All", "*.*")])
        if path:
            split = self.vars["split_colours"].get()
            self._start("Converting SVG", lambda: self.session.convert_svg(path, split),
                        self.write_log)

    def _close(self):
        self.root.quit()
        self.root.destroy()


def main():
    root = tk.Tk()
    if sys.platform.startswith("linux"):     # keep the native look on macOS and Windows
        try:
            ttk.Style(root).theme_use("clam")
        except tk.TclError:
            pass
    FracPaQApp(root)                          # sets fonts and tab styles after the theme
    root.mainloop()


if __name__ == "__main__":
    main()
