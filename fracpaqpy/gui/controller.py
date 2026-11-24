"""
controller.py -- everything the FracPaQPy GUI does, with no tkinter in it.

A Session holds the loaded FractureNetwork and caches each analysis, keyed by
the parameters that affect it, so changing a value re-runs only what depends
on it. Every plot or report is one *action*:

    session.run(action_id, params)  ->  Output(figure, text)

`params` is a dict of the GUI's values as strings or booleans; they are
parsed and checked here, and a ParamError carries a message fit to show the
user. Figures are plain matplotlib Figure objects (not pyplot), so they can be
embedded in a Tk or Qt window, saved, or used in tests with no display.
Output.values holds the headline numbers of a step (name -> value) for a GUI
results table; the text is unchanged and stays the human-readable record.

The analysis calls are the same as in run_fracpaqpy.py.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure


class ParamError(ValueError):
    """A parameter the user typed is missing or invalid."""


@dataclass
class Output:
    figure: Figure | None = None
    text: str = ""
    values: dict = field(default_factory=dict)   # headline numbers, for result tables


@dataclass
class Action:
    id: str
    tab: str
    label: str
    method: str
    slow: bool = False          # run in a background thread in the GUI
    needs: tuple = ()           # names of parameter groups it uses (for the GUI)


# Tabs in display order, and their actions --------------------------------------
TABS = [
    ("data", "Data"),
    ("maps", "Maps"),
    ("dist", "Lengths & angles"),
    ("stats", "MLE statistics"),
    ("net", "Network"),
    ("intensity", "Intensity & density"),
    ("geomech", "Geomechanics"),
    ("perm", "Permeability"),
]

ACTIONS = [
    Action("trace_map", "data", "Trace map", "_trace_map"),
    Action("summary", "data", "Summary", "_summary"),

    Action("trace_length_map", "maps", "Trace length map", "_trace_length_map"),
    Action("segment_length_map", "maps", "Segment length map", "_segment_length_map"),
    Action("segment_angle_map", "maps", "Segment angle map", "_segment_angle_map"),

    Action("trace_length_hist", "dist", "Trace length histogram", "_trace_length_hist"),
    Action("segment_length_hist", "dist", "Segment length histogram", "_segment_length_hist"),
    Action("angle_hist", "dist", "Strike histogram", "_angle_hist"),
    Action("loglog", "dist", "Length log-log plot", "_loglog"),
    Action("crossplot", "dist", "Strike vs length", "_crossplot"),
    Action("rose", "dist", "Rose diagram", "_rose"),

    Action("mle_ccdf", "stats", "Fit + CCDF", "_mle_ccdf", slow=True),
    Action("mle_pdf", "stats", "PDF with fit", "_mle_pdf", slow=True),
    Action("mle_xmin", "stats", "xmin diagnostics", "_mle_xmin", slow=True),

    Action("node_map", "net", "Node map (I/Y/X)", "_node_map", slow=True),
    Action("ternary", "net", "Ternary plot", "_ternary", slow=True),
    Action("primal_graph", "net", "Primal graph", "_primal_graph", slow=True),
    Action("dual_map", "net", "Dual graph (map)", "_dual_map", slow=True),
    Action("dual_abstract", "net", "Dual graph (abstract)", "_dual_abstract", slow=True),
    Action("graph_metrics", "net", "Topology metrics", "_graph_metrics", slow=True),

    Action("p21", "intensity", "Intensity P21 map", "_p21", slow=True),
    Action("p20", "intensity", "Density P20 map", "_p20", slow=True),
    Action("scan_circles", "intensity", "Scan circles", "_scan_circles", slow=True),

    Action("slip", "geomech", "Slip tendency map", "_slip"),
    Action("dilation", "geomech", "Dilation tendency map", "_dilation"),
    Action("slip_rose", "geomech", "Slip tendency rose", "_slip_rose"),
    Action("dilation_rose", "geomech", "Dilation tendency rose", "_dilation_rose"),

    Action("perm_polar", "perm", "Permeability (polar)", "_perm_polar"),
    Action("fabric_polar", "perm", "Fabric tensor (polar)", "_fabric_polar"),
    Action("perm_summary", "perm", "Fabric + permeability", "_perm_summary"),
]
ACTIONS_BY_ID = {a.id: a for a in ACTIONS}

# Default parameter values (strings as typed in the GUI) -------------------------
DEFAULTS = {
    "scale": "1.0",
    "unit": "",
    "y_is_north": False,
    "hist_bins": "20",
    "angle_bins": "18",
    "rose_bins": "36",
    "strike_classes": "10",
    "rose_equal_area": False,
    "loglog_data": "trace",
    "mle_data": "trace",
    "mle_power_law": True,
    "mle_lognormal": True,
    "mle_exponential": True,
    "mle_truncated_power_law": True,
    "snap_radius": "1.0",
    "censored": False,
    "boundary_tolerance": "5.0",
    "small_world": False,
    "radius": "",
    "n_circles": "",
    "sigma1": "100.0",
    "sigma2": "50.0",
    "theta": "0.0",
    "aperture_mode": "constant",
    "aperture": "1e-3",
    "aperture_factor": "0.001",
    "aperture_exponent": "0.5",
    "connectivity": "1.0",
    # Brown & Bruhn (1998) options of the Fluid flow group
    "tanh_c0": "0.0",
    "tanh_c1": "1e-3",
    "tanh_c2": "100.0",
    "scale_with": "segment",
    "connectivity_mode": "fixed",
    "threshold_on": True,
    "threshold": "3.6",
    "matrix_on": False,
    "matrix_kmax": "1e-15",
    "matrix_kmin": "1e-15",
    "matrix_azimuth": "0.0",
    "closure_on": False,
    "slip_on": False,
    "slip_C": "8.3e-6",
    "slip_D": "2.41",
    "slip_mu": "0.6",
    "slip_beta": "0.001",
    "slip_rule": "variance",
    "metres_per_unit": "",
    "k_unit": "m2",
    "dpi": "300",
}


# Length units ----------------------------------------------------------------------
# The unit the coordinates are in after scaling. It only labels plots and tables;
# nothing is converted. "" means unspecified (no unit shown).
UNITS = ["", "px", "mm", "cm", "m", "km"]
METRES_PER_UNIT = {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "km": 1e3}
# Permeability is computed in m² (SI); it can be shown in darcy (2026-11-21,
# Roberto).  1 D = 9.869233e-13 m².  Value shown = K / factor.
DARCY = 9.869233e-13
K_UNITS = {"m2": (1.0, "m²"), "D": (DARCY, "D"), "mD": (DARCY * 1e-3, "mD")}
UNIT_NAMES = {"": "(none)", "px": "pixels (px)", "mm": "millimetres (mm)",
              "cm": "centimetres (cm)", "m": "metres (m)", "km": "kilometres (km)"}

# Axis and colour-bar labels that carry a length dimension, and its power:
# 1 for lengths and coordinates, -1 for intensity P21, -2 for density P20.
_DIMENSIONED_LABELS = {
    "x": 1, "y": 1, "X": 1, "Y": 1,
    "Length": 1, "Trace length": 1, "Segment length": 1, "$x_{min}$": 1,
    "Intensity P21": -1, "Density P20": -2,
}


def unit_suffix(unit, power=1):
    """' [km]', ' [km\u207b\u00b9]' etc., or '' when no unit is set."""
    if not unit:
        return ""
    sup = {1: "", 2: "\u00b2", -1: "\u207b\u00b9", -2: "\u207b\u00b2"}[power]
    return f" [{unit}{sup}]"


def label_units(fig, unit):
    """Append the length unit to every dimensioned axis and colour-bar label."""
    if fig is None or not unit:
        return
    for ax in fig.axes:
        for get, set_ in ((ax.get_xlabel, ax.set_xlabel), (ax.get_ylabel, ax.set_ylabel)):
            power = _DIMENSIONED_LABELS.get(get())
            if power is not None:
                set_(get() + unit_suffix(unit, power))


# Parameter parsing ----------------------------------------------------------------
def _float(params, key, label, positive=False, allow_blank=False, minimum=None):
    raw = params.get(key, DEFAULTS.get(key, ""))
    if isinstance(raw, (int, float)) and not isinstance(raw, bool):
        value = float(raw)
    else:
        text = str(raw).strip()
        if text == "":
            if allow_blank:
                return None
            raise ParamError(f"{label}: please enter a number.")
        try:
            value = float(text)
        except ValueError:
            raise ParamError(f"{label}: '{text}' is not a number.") from None
    if not np.isfinite(value):
        raise ParamError(f"{label}: must be a finite number.")
    if positive and value <= 0:
        raise ParamError(f"{label}: must be greater than zero.")
    if minimum is not None and value < minimum:
        raise ParamError(f"{label}: must be at least {minimum:g}.")
    return value


def _int(params, key, label, minimum=1, allow_blank=False):
    value = _float(params, key, label, allow_blank=allow_blank)
    if value is None:
        return None
    if value != int(value):
        raise ParamError(f"{label}: must be a whole number.")
    value = int(value)
    if value < minimum:
        raise ParamError(f"{label}: must be at least {minimum}.")
    return value


def _bool(params, key):
    return bool(params.get(key, DEFAULTS.get(key, False)))


def _choice(params, key, options):
    value = params.get(key, DEFAULTS[key])
    if value not in options:
        raise ParamError(f"{key}: expected one of {options}, got {value!r}.")
    return value


# The session --------------------------------------------------------------------
# What each cached analysis is called while it runs (progress messages).
STAGES = {
    "classified": "Classifying I/Y/X nodes",
    "dual": "Building the dual graph",
    "primal": "Building the primal graph",
    "mle": "Fitting distributions (MLE)",
    "scan": "Scan circles: P21 and P20",
    "geomech": "Slip and dilation tendency",
    "perm": "Crack and permeability tensors",
}


@dataclass
class Session:
    network: object = None
    path: str | None = None
    unit: str = ""
    # map units per pixel the network was loaded with (the "scale" parameter)
    scale: float = 1.0
    _cache: dict = field(default_factory=dict)
    # step(text, done, total) reports what a running action is doing (total
    # 0 = unknown amount); set by run() for the duration of one action.
    _step: object = field(default=None, repr=False)
    _depth: int = field(default=0, repr=False)

    # ---------------------------------------------------------------- loading
    def load(self, path, params) -> str:
        """Load a FracPaQ node file (.txt) or an SVG file; returns a summary."""
        if not path:
            raise ParamError("Choose an input file first.")
        if not os.path.isfile(path):
            raise ParamError(f"File not found: {path}")
        scale = _float(params, "scale", "Scale", positive=True)
        y_is_north = _bool(params, "y_is_north")
        if path.lower().endswith(".svg"):
            from ..core.io import load_svg_file
            network = load_svg_file(path, y_is_north=y_is_north, scale=scale)
        else:
            from ..core.io import load_node_file
            network = load_node_file(path, y_is_north=y_is_north, scale=scale)
        if network.n_traces == 0:
            raise ParamError("No fracture traces were found in that file.")
        self.network = network
        self.path = path
        self.unit = _choice(params, "unit", UNITS)
        self.scale = scale
        self._cache = {}
        return self.summary_text()

    @property
    def loaded(self):
        return self.network is not None

    def _require(self):
        if self.network is None:
            raise ParamError("Load a fracture trace file first (Data tab).")
        return self.network

    # ----------------------------------------------------------- basic arrays
    def trace_lengths(self):
        return np.array([t.polyline_length for t in self._require().traces])

    def segment_lengths(self):
        return np.array([s.length for t in self._require().traces for s in t.segments])

    def segment_angles(self):
        return np.array([s.angle for t in self._require().traces for s in t.segments])

    def summary_values(self):
        """The summary as numbers (name -> value), for a statistics table."""
        net = self._require()
        tl, sl, sa = self.trace_lengths(), self.segment_lengths(), self.segment_angles()
        from ..core.geometry import circular_mean
        u, u2 = unit_suffix(self.unit), unit_suffix(self.unit, 2)
        values = {"Traces": net.n_traces, "Segments": net.n_segments}
        if net.domain_area is not None:
            values["Domain area" + u2] = net.domain_area
        values.update({
            "Trace length min" + u: tl.min(),
            "Trace length median" + u: float(np.median(tl)),
            "Trace length max" + u: tl.max(), "Total trace length" + u: tl.sum(),
            "Segment length min" + u: sl.min(),
            "Segment length median" + u: float(np.median(sl)),
            "Segment length max" + u: sl.max(),
            "Mean strike (deg)": circular_mean(sa, weights=sl),
        })
        return values

    def summary_text(self):
        net = self._require()
        tl, sl, sa = self.trace_lengths(), self.segment_lengths(), self.segment_angles()
        from ..core.geometry import circular_mean
        b = net.domain_bounds
        u = f" {self.unit}" if self.unit else ""
        u2 = f"{u}\u00b2" if u else ""
        lines = [
            f"File: {os.path.basename(self.path) if self.path else '(none)'}",
            f"Traces: {net.n_traces}    Segments: {net.n_segments}",
            f"Domain: x {b[0]:.4g} to {b[1]:.4g}, y {b[2]:.4g} to {b[3]:.4g}{u};"
            f"  area {net.domain_area:.4g}{u2}"
            if b else "Domain: (unknown)",
            f"Trace length{unit_suffix(self.unit)}: min {tl.min():.4g}, "
            f"median {np.median(tl):.4g}, max {tl.max():.4g}, total {tl.sum():.4g}",
            f"Segment length{unit_suffix(self.unit)}: min {sl.min():.4g}, "
            f"median {np.median(sl):.4g}, max {sl.max():.4g}",
            f"Mean strike (length-weighted): {circular_mean(sa, weights=sl):.1f} deg",
        ]
        return "\n".join(lines)

    # ------------------------------------------------------------- dispatch
    def run(self, action_id, params, step=None) -> Output:
        """Run one action. step(text, done, total), if given, is told what the
        action is doing (total 0 = unknown amount), e.g. for a progress bar."""
        action = ACTIONS_BY_ID.get(action_id)
        if action is None:
            raise ParamError(f"Unknown action {action_id!r}.")
        self._require()
        self._step = step
        try:
            self._report(action.label)
            out = getattr(self, action.method)(params)
            label_units(out.figure, self.unit)
        finally:
            self._step = None
        return out

    def _report(self, text, done=0, total=0):
        if self._step is not None:
            self._step(text, done, total)

    # --------------------------------------------------------- cached analyses
    def _cached(self, name, key, compute):
        hit = self._cache.get(name)
        if hit is not None and hit[0] == key:
            return hit[1]
        self._report(STAGES.get(name, f"Computing {name}"))
        self._depth += 1
        try:
            value = compute()
        finally:
            self._depth -= 1
        self._cache[name] = (key, value)
        if self._depth == 0:
            self._report("Drawing the plot")
        return value

    def snap_radius(self, params):
        """Snap radius in map units.

        The GUI takes the snap radius in pixels (original file units), so that
        node counts do not change with the scaling: map units = pixels x scale.
        """
        return _float(params, "snap_radius", "Snap radius", minimum=0.0) * self.scale

    def _node_key(self, params):
        """Everything the I-Y-X classification depends on (cache key)."""
        censored = _bool(params, "censored")
        band = (_float(params, "boundary_tolerance", "Boundary band", minimum=0.0)
                * self.scale if censored else 0.0)
        return (self.snap_radius(params), censored, band)

    def classified(self, params):
        """Network with I/Y/X nodes classified for the current snap radius/censoring."""
        key = self._node_key(params)
        snap, censored, band = key

        def compute():
            # Y-nodes counted once per trace end (the classify_nodes default);
            # the MATLAB-style merged count is in the Python API only
            # (2026-11-24, Roberto)
            from ..analysis.network import classify_nodes
            return classify_nodes(self._require(), snap_radius=snap, censored=censored,
                                  boundary_tolerance=band)
        return self._cached("classified", key, compute)

    def dual_graph(self, params):
        snap = self.snap_radius(params)
        net = self.classified(params)

        def compute():
            from ..analysis.network import build_dual_graph
            return build_dual_graph(net, snap_radius=snap)
        return self._cached("dual", (snap, _bool(params, "censored")), compute)

    def primal_graph(self, params):
        net = self.classified(params)

        def compute():
            from ..analysis.network import build_graph
            G = build_graph(net, progress=lambda done, total: self._report(
                "Building the primal graph (traces)", done, total))
            net.graph = G
            return G
        G = self._cached("primal", self._node_key(params), compute)
        net.graph = G
        return G

    def mle_fit(self, params):
        data_kind = _choice(params, "mle_data", ("trace", "segment"))
        names = [n for n in ("power_law", "lognormal", "exponential", "truncated_power_law")
                 if _bool(params, f"mle_{n}")]
        if "power_law" not in names:
            names.insert(0, "power_law")     # the package always fits the power law
        data = self.trace_lengths() if data_kind == "trace" else self.segment_lengths()

        def compute():
            try:
                from ..analysis.statistics import fit_distribution
            except ImportError as err:
                raise ParamError(
                    "MLE statistics need the 'powerlaw' package "
                    "(pip install powerlaw).") from err
            return fit_distribution(data, distributions=names)
        return self._cached("mle", (data_kind, tuple(names)), compute), data_kind

    def scan(self, params):
        radius = _float(params, "radius", "Scan circle radius", positive=True, allow_blank=True)
        n_circles = _int(params, "n_circles", "Circles per axis", minimum=1, allow_blank=True)

        def compute():
            from ..analysis.intensity_density import compute_intensity
            return compute_intensity(self._require(), n_circles=n_circles, radius=radius)
        return self._cached("scan", (radius, n_circles), compute)

    def geomech(self, params):
        # Geological convention: compressive stresses are positive and tensile
        # stresses are not allowed, so both principal stresses must be > 0.
        s1 = _float(params, "sigma1", "Sigma 1", positive=True)
        s2 = _float(params, "sigma2", "Sigma 2", positive=True)
        theta = _float(params, "theta", "Sigma 1 azimuth")
        if s1 < s2:
            raise ParamError("Sigma 1 must be greater than or equal to sigma 2.")

        def compute():
            from ..analysis.geomechanics import compute_geomechanics
            return compute_geomechanics(self._require(), sigma1=s1, sigma2=s2, theta=theta)
        return self._cached("geomech", (s1, s2, theta), compute)

    def metres_per_unit(self, params, required=True):
        """Metres per map unit: the typed value, or from the length unit.

        Permeability is always computed in metres (K in m²), so it needs one
        (2026-11-21, Roberto); with *required* False, None when there is none.
        """
        value = _float(params, "metres_per_unit", "Metres per map unit", positive=True,
                       allow_blank=True)
        if value is None:
            value = METRES_PER_UNIT.get(self.unit)
        if value is None and required:
            raise ParamError(
                "Permeability needs a length unit: set it on the Data tab (mm, cm, m "
                "or km), or type the metres per map unit in the Fluid flow group.")
        return value

    @staticmethod
    def k_unit(params):
        """(factor, label) of the unit K is shown in: m², D or mD."""
        return K_UNITS[_choice(params, "k_unit", tuple(K_UNITS))]

    def permeability(self, params, need_unit=True):
        """Permeability in SI units (lengths, apertures in m; K in m²).

        *need_unit* False (fabric tensor only, which has no unit): without a
        length unit the result is in map units and its K must not be shown.
        """
        mode = _choice(params, "aperture_mode", ("constant", "power_law", "tanh"))
        scale_with = _choice(params, "scale_with", ("segment", "trace"))
        cmode = _choice(params, "connectivity_mode", ("fixed", "fit"))
        kwargs = dict(scale_with=scale_with)
        mpu = self.metres_per_unit(params, required=need_unit)
        if mpu is not None:
            kwargs["metres_per_unit"] = mpu
        if cmode == "fixed":
            # lambda in [0, 1]: K = (lambda/12)(tr(P) I - P) keeps the 1/12 of the
            # cubic law separate; 0 = disconnected network, 1 = infinitely long,
            # fully connected fractures (Oda 1986).
            conn = _float(params, "connectivity", "Connectivity (lambda)", minimum=0.0)
            if conn > 1.0:
                raise ParamError("Connectivity (lambda): must be between 0 and 1.")
            kwargs["connectivity"] = conn
        else:
            kwargs["connectivity"] = "fit"
            kwargs["connectivity_threshold"] = (
                _float(params, "threshold", "Percolation threshold", positive=True)
                if _bool(params, "threshold_on") else None)
        if mode == "constant":
            kwargs["aperture"] = _float(params, "aperture", "Aperture", positive=True)
        elif mode == "power_law":
            kwargs["aperture_factor"] = _float(params, "aperture_factor", "Aperture factor",
                                               positive=True)
            kwargs["aperture_exponent"] = _float(params, "aperture_exponent",
                                                 "Aperture exponent")
        else:
            kwargs["aperture_model"] = "tanh"
            kwargs["aperture_tanh"] = (
                _float(params, "tanh_c0", "tanh c0", minimum=0.0),
                _float(params, "tanh_c1", "tanh c1", minimum=0.0),
                _float(params, "tanh_c2", "tanh c2", positive=True))
        if _bool(params, "matrix_on"):
            # typed in the unit K is shown in (m², D or mD), used in m²
            factor = self.k_unit(params)[0]
            kmax = _float(params, "matrix_kmax", "Matrix k max", minimum=0.0)
            kmin = _float(params, "matrix_kmin", "Matrix k min", minimum=0.0)
            if kmax < kmin:
                raise ParamError("Matrix permeability: k max must be >= k min.")
            kwargs["matrix_permeability"] = (
                kmax * factor, kmin * factor,
                _float(params, "matrix_azimuth", "Matrix k max azimuth"))
        closure, slip = _bool(params, "closure_on"), _bool(params, "slip_on")
        if closure or slip:
            # Same stresses as the Geomechanics group, in MPa.
            s1 = _float(params, "sigma1", "Sigma 1", positive=True)
            s2 = _float(params, "sigma2", "Sigma 2", positive=True)
            if s1 < s2:
                raise ParamError("Sigma 1 must be greater than or equal to sigma 2.")
            kwargs["stress"] = (s1, s2, _float(params, "theta", "Sigma 1 azimuth"))
            kwargs["closure"] = closure
            if slip:
                D = _float(params, "slip_D", "Fractal dimension D")
                if not 2.0 < D < 3.0:
                    raise ParamError("Fractal dimension D: must be between 2 and 3.")
                beta = _float(params, "slip_beta", "Slip fraction beta", positive=True)
                if beta > 1.0:
                    raise ParamError("Slip fraction beta: must be at most 1.")
                kwargs["slip"] = (
                    ("C", _float(params, "slip_C", "Slip constant C", positive=True)),
                    ("D", D),
                    ("mu", _float(params, "slip_mu", "Friction mu", minimum=0.0)),
                    ("beta", beta))
                kwargs["slip_rule"] = _choice(params, "slip_rule", ("variance", "table1"))
        if mpu is None:
            # fabric tensor only (no length unit): stress options need metres
            for k in ("stress", "closure", "slip", "slip_rule"):
                kwargs.pop(k, None)
        key = tuple(sorted(kwargs.items()))
        if cmode == "fit":
            # connections per line need the classified I-Y-X nodes
            net = self.classified(params)
            key += (("nodes",) + self._node_key(params),)
        else:
            net = self._require()

        def compute():
            import warnings as _w
            from ..analysis.permeability import compute_permeability
            call = dict(kwargs)
            if "slip" in call:
                call["slip"] = dict(call["slip"])
            with _w.catch_warnings():       # reported in the log instead
                _w.simplefilter("ignore")
                return compute_permeability(net, **call)
        return self._cached("perm", key, compute)

    # ----------------------------------------------------------- figure helpers
    @staticmethod
    def _fig(w=7.0, h=6.0, polar=False):
        fig = Figure(figsize=(w, h), layout="constrained")
        ax = fig.add_subplot(projection="polar" if polar else None)
        return fig, ax

    # ------------------------------------------------------------------ data
    def _trace_map(self, params):
        net = self._require()
        fig, ax = self._fig(7, 7)
        lc = LineCollection([t.nodes for t in net.traces], colors="k", linewidths=0.8)
        ax.add_collection(lc)
        ax.autoscale()
        ax.set_aspect("equal")
        if not _bool(params, "y_is_north"):
            ax.invert_yaxis()       # screen/SVG coordinates: y increases downwards
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title(f"Traces, n = {net.n_traces}")
        return Output(fig, self.summary_text(), self.summary_values())

    def _summary(self, params):
        return Output(None, self.summary_text(), self.summary_values())

    # ------------------------------------------------------------------ maps
    def _map(self, func_name, params):
        from ..plotting import maps
        fig, ax = self._fig(7, 7.5)
        getattr(maps, func_name)(self._require(), ax=ax)
        return fig

    def _trace_length_map(self, params):
        return Output(self._map("plot_trace_length_map", params))

    def _segment_length_map(self, params):
        return Output(self._map("plot_segment_length_map", params))

    @staticmethod
    def strike_classes(params):
        """Width (degrees) of the strike colour classes: a divisor of 180, or 0
        for continuous colours (map, rose and histogram; 2026-11-23)."""
        w = _float(params, "strike_classes", "Strike colour classes", minimum=0.0)
        if w > 180 or (w > 0 and abs(180.0 / w - round(180.0 / w)) > 1e-9):
            raise ParamError("Strike colour classes: must divide 180 (e.g. 5, 10, 15, "
                             "30), or 0 for continuous colours.")
        return w

    def _segment_angle_map(self, params):
        from ..plotting.maps import plot_segment_angle_map
        fig, ax = self._fig(7, 7.5)
        plot_segment_angle_map(self._require(), ax=ax, bin_width=self.strike_classes(params))
        return Output(fig)

    # ---------------------------------------------------------- distributions
    def _trace_length_hist(self, params):
        from ..plotting.distributions import plot_length_histogram
        tl = self.trace_lengths()
        fig, ax = self._fig(7, 5)
        plot_length_histogram(tl, ax=ax, n_bins=_int(params, "hist_bins", "Length bins"),
                              xlabel="Trace length", title=f"Trace lengths, n={len(tl)}")
        return Output(fig, f"Trace lengths: n = {len(tl)}, mean {tl.mean():.4g}, "
                           f"median {np.median(tl):.4g}")

    def _segment_length_hist(self, params):
        from ..plotting.distributions import plot_length_histogram
        sl = self.segment_lengths()
        fig, ax = self._fig(7, 5)
        plot_length_histogram(sl, ax=ax, n_bins=_int(params, "hist_bins", "Length bins"),
                              xlabel="Segment length", title=f"Segment lengths, n={len(sl)}")
        return Output(fig, f"Segment lengths: n = {len(sl)}, mean {sl.mean():.4g}, "
                           f"median {np.median(sl):.4g}")

    def _angle_hist(self, params):
        from ..plotting.distributions import plot_angle_histogram
        sa = self.segment_angles()
        fig, ax = self._fig(7, 5)
        plot_angle_histogram(sa, ax=ax, n_bins=_int(params, "angle_bins", "Strike bins"),
                             title=f"Segment strikes, n={len(sa)}",
                             strike_bin_width=self.strike_classes(params))
        return Output(fig)

    def _loglog(self, params):
        from ..plotting.distributions import plot_length_loglog
        kind = _choice(params, "loglog_data", ("trace", "segment"))
        data = self.trace_lengths() if kind == "trace" else self.segment_lengths()
        fig, ax = self._fig(7, 5)
        plot_length_loglog(data, ax=ax, n_bins=_int(params, "hist_bins", "Length bins"),
                           xlabel=f"{kind.capitalize()} length",
                           title=f"{kind.capitalize()} length log-log")
        return Output(fig)

    def _crossplot(self, params):
        from ..plotting.distributions import plot_angle_length_crossplot
        fig, ax = self._fig(6.5, 6)
        plot_angle_length_crossplot(self.segment_angles(), self.segment_lengths(), ax=ax)
        return Output(fig)

    def _rose(self, params):
        from ..plotting.rose import plot_rose
        equal_area = _bool(params, "rose_equal_area")
        fig, ax = self._fig(6.5, 6.5, polar=True)
        plot_rose(self.segment_angles(), ax=ax, n_bins=_int(params, "rose_bins", "Rose bins",
                                                            minimum=2),
                  equal_area=equal_area,
                  title="Rose diagram" + (" (equal-area)" if equal_area else ""),
                  strike_bin_width=self.strike_classes(params))
        return Output(fig)

    # ------------------------------------------------------------ statistics
    @staticmethod
    def _fit_text(fit):
        pl = fit["power_law"]
        return (f"MLE fit: xmin = {fit['xmin']:.4g}, alpha = {pl['alpha']:.3f} "
                f"+/- {pl['sigma']:.3f}\nBest fit: {fit['best']}\n{fit['summary']}")

    @staticmethod
    def _fit_values(fit):
        pl = fit["power_law"]
        return {"xmin": fit["xmin"], "alpha": pl["alpha"], "alpha sigma": pl["sigma"],
                "n tail": fit.get("n_tail"), "Best fit": fit["best"]}

    def _mle_ccdf(self, params):
        from ..plotting.distributions import plot_ccdf_with_fits
        fit, kind = self.mle_fit(params)
        fig, ax = self._fig(7.5, 6)
        plot_ccdf_with_fits(fit, ax=ax, xlabel=f"{kind.capitalize()} length",
                            title=f"CCDF: {kind} lengths")
        return Output(fig, self._fit_text(fit), self._fit_values(fit))

    def _mle_pdf(self, params):
        from ..plotting.distributions import plot_pdf_with_fit
        fit, kind = self.mle_fit(params)
        fig, ax = self._fig(7.5, 6)
        plot_pdf_with_fit(fit, ax=ax, xlabel=f"{kind.capitalize()} length",
                          title=f"PDF: {kind} lengths")
        return Output(fig, self._fit_text(fit), self._fit_values(fit))

    def _mle_xmin(self, params):
        from ..plotting.distributions import plot_xmin_diagnostics
        fit, _ = self.mle_fit(params)
        # No layout engine: plot_xmin_diagnostics calls tight_layout itself.
        fig = Figure(figsize=(13, 4))
        axes = fig.subplots(1, 3)
        plot_xmin_diagnostics(fit, axes=axes)
        return Output(fig)

    def save_fit_report(self, path, params):
        fit, _ = self.mle_fit(params)          # raises a clear error if powerlaw is missing
        from ..analysis.statistics import export_fit_report
        export_fit_report(fit, path)
        return f"MLE report saved: {path}"

    # --------------------------------------------------------------- network
    def _node_text(self, net):
        from ..analysis.network import connectivity_fractions
        f = connectivity_fractions(net)
        return (f"Nodes: I = {f['nI']}, Y = {f['nY']}, X = {f['nX']}\n"
                f"Connectivity: CI = {f['CI']:.3f}, CY = {f['CY']:.3f}, CX = {f['CX']:.3f}")

    @staticmethod
    def _node_values(net):
        from ..analysis.network import connectivity_fractions
        f = connectivity_fractions(net)
        return {"I-nodes": f["nI"], "Y-nodes": f["nY"], "X-nodes": f["nX"],
                "CI": f["CI"], "CY": f["CY"], "CX": f["CX"]}

    def _node_map(self, params):
        from ..plotting.node_map import plot_node_map
        net = self.classified(params)
        fig, ax = self._fig(7, 7.5)
        plot_node_map(net, ax=ax)
        return Output(fig, self._node_text(net), self._node_values(net))

    def _ternary(self, params):
        from ..plotting.connectivity import plot_ternary
        net = self.classified(params)
        fig, ax = self._fig(7, 6.2)
        plot_ternary(net, ax=ax)
        return Output(fig, self._node_text(net), self._node_values(net))

    def _primal_graph(self, params):
        from ..plotting.node_map import plot_primal_graph
        G = self.primal_graph(params)
        net = self.classified(params)
        fig, ax = self._fig(7, 7.5)
        plot_primal_graph(net, ax=ax)
        return Output(fig, f"Primal graph: {G.number_of_nodes()} nodes, "
                           f"{G.number_of_edges()} edges",
                      {"Primal nodes": G.number_of_nodes(), "Primal edges": G.number_of_edges()})

    def _dual_map(self, params):
        from ..plotting.node_map import plot_dual_graph_map
        G = self.dual_graph(params)
        fig, ax = self._fig(7, 7.5)
        plot_dual_graph_map(self.classified(params), G, ax=ax)
        return Output(fig, f"Dual graph: {G.number_of_nodes()} nodes (traces), "
                           f"{G.number_of_edges()} edges (intersections)",
                      {"Dual nodes": G.number_of_nodes(), "Dual edges": G.number_of_edges()})

    def _dual_abstract(self, params):
        from ..plotting.node_map import plot_dual_graph_abstract
        G = self.dual_graph(params)
        fig, ax = self._fig(7, 7)
        plot_dual_graph_abstract(G, ax=ax)
        return Output(fig, f"Dual graph: {G.number_of_nodes()} nodes, "
                           f"{G.number_of_edges()} edges",
                      {"Dual nodes": G.number_of_nodes(), "Dual edges": G.number_of_edges()})

    def _graph_metrics(self, params):
        from ..analysis.network import topology_metrics, compare_with_random
        G = self.dual_graph(params)
        m = topology_metrics(G)
        net = self.classified(params)
        lines = [self._node_text(net), "", "Dual graph metrics:"]
        values = self._node_values(net)
        for k, v in m.items():
            if isinstance(v, (int, float, np.integer, np.floating)):
                values[f"Dual {k}"] = v
                lines.append(f"  {k}: {v:.4g}" if isinstance(v, (float, np.floating))
                             else f"  {k}: {v}")
        if _bool(params, "small_world"):
            sw = compare_with_random(G)
            C, Crw = sw["original"]["clustering_coefficient"], sw["rewired"]["clustering_coefficient"]
            E, Erw = sw["original"]["efficiency"], sw["rewired"]["efficiency"]
            lines.append("")
            lines.append(f"Small-world: C/C_rewired = {C / Crw:.2f}, E/E_rewired = {E / Erw:.2f}"
                         if Crw > 0 else "Small-world: C_rewired = 0 (no clustering when rewired)")
            if Crw > 0:
                values["C/C_rewired"] = C / Crw
            if Erw > 0:
                values["E/E_rewired"] = E / Erw
        return Output(None, "\n".join(lines), values)

    def save_graph_metrics(self, path, params):
        from ..analysis.network import export_graph_metrics
        snap = self.snap_radius(params)
        export_graph_metrics(self.classified(params), path, snap_radius=snap)
        return f"Graph metrics saved: {path}"

    # ------------------------------------------------------ intensity/density
    def _scan_text(self, s):
        return (f"Scan circles: radius = {s.radius:.4g}, grid = "
                f"{len(s.x_centres)} x {len(s.y_centres)}\n"
                f"P21 range: {np.nanmin(s.P21):.4g} to {np.nanmax(s.P21):.4g}\n"
                f"P20 range: {np.nanmin(s.P20):.4g} to {np.nanmax(s.P20):.4g}")

    def _scan_values(self, s):
        u = self.unit
        r, p21, p20 = unit_suffix(u), unit_suffix(u, -1), unit_suffix(u, -2)
        return {"Scan radius" + r: s.radius, "Grid nx": len(s.x_centres),
                "Grid ny": len(s.y_centres),
                "P21 min" + p21: np.nanmin(s.P21), "P21 max" + p21: np.nanmax(s.P21),
                "P21 mean" + p21: np.nanmean(s.P21),
                "P20 min" + p20: np.nanmin(s.P20), "P20 max" + p20: np.nanmax(s.P20),
                "P20 mean" + p20: np.nanmean(s.P20)}

    def _p21(self, params):
        from ..plotting.maps import plot_intensity_map
        s = self.scan(params)
        fig, ax = self._fig(7, 7.5)
        plot_intensity_map(s, network=self._require(), ax=ax)
        return Output(fig, self._scan_text(s), self._scan_values(s))

    def _p20(self, params):
        from ..plotting.maps import plot_density_map
        s = self.scan(params)
        fig, ax = self._fig(7, 7.5)
        plot_density_map(s, network=self._require(), ax=ax)
        return Output(fig, self._scan_text(s), self._scan_values(s))

    def _scan_circles(self, params):
        from ..plotting.maps import plot_scan_circles
        s = self.scan(params)
        fig, ax = self._fig(7, 7.5)
        plot_scan_circles(s, network=self._require(), ax=ax)
        return Output(fig, self._scan_text(s), self._scan_values(s))

    def save_intensity(self, folder, params):
        from ..analysis.intensity_density import export_intensity_density
        s = self.scan(params)
        p21 = os.path.join(folder, "intensity_P21.txt")
        p20 = os.path.join(folder, "density_P20.txt")
        export_intensity_density(s, intensity_path=p21, density_path=p20)
        return f"Saved {p21}\nSaved {p20}"

    # -------------------------------------------------------- geomechanics
    def _geo_text(self, g):
        return (f"Slip tendency: Ts_max = {g.ts_max:.4f}, normalised range "
                f"{g.slip_tendency_norm.min():.3f} to {g.slip_tendency_norm.max():.3f}\n"
                f"Dilation tendency range {g.dilation_tendency.min():.3f} to "
                f"{g.dilation_tendency.max():.3f}")

    @staticmethod
    def _geo_values(g):
        return {"Ts_max": g.ts_max,
                "Ts (normalised) min": g.slip_tendency_norm.min(),
                "Ts (normalised) max": g.slip_tendency_norm.max(),
                "Td min": g.dilation_tendency.min(), "Td max": g.dilation_tendency.max()}

    def _slip(self, params):
        from ..plotting.maps import plot_slip_tendency_map
        g = self.geomech(params)
        fig, ax = self._fig(7, 7.5)
        plot_slip_tendency_map(self._require(), g, ax=ax)
        return Output(fig, self._geo_text(g), self._geo_values(g))

    def _dilation(self, params):
        from ..plotting.maps import plot_dilation_tendency_map
        g = self.geomech(params)
        fig, ax = self._fig(7, 7.5)
        plot_dilation_tendency_map(self._require(), g, ax=ax)
        return Output(fig, self._geo_text(g), self._geo_values(g))

    def _tendency_rose(self, params, kind):
        from ..plotting.rose import plot_rose_coloured
        g = self.geomech(params)
        if kind == "slip":
            values, label, name = g.slip_tendency_norm, "Normalised slip tendency", "Slip"
            sym = "T_s"
        else:
            values, label, name = g.dilation_tendency, "Dilation tendency", "Dilation"
            sym = "T_d"
        fig, ax = self._fig(6.5, 7.2, polar=True)
        plot_rose_coloured(
            g.segment_angles, values, ax=ax,
            n_bins=_int(params, "rose_bins", "Rose bins", minimum=2),
            equal_area=_bool(params, "rose_equal_area"), cmap="viridis",
            vmin=0.0, vmax=1.0, label=f"{label} (mean per petal)",
            title=(f"{name} tendency (${sym}$) rose\n"
                   f"$\\sigma_1$={g.sigma1:g}, $\\sigma_2$={g.sigma2:g}, "
                   f"$\\theta$={g.theta:g}\u00b0"))
        return Output(fig, self._geo_text(g), self._geo_values(g))

    def _slip_rose(self, params):
        return self._tendency_rose(params, "slip")

    def _dilation_rose(self, params):
        return self._tendency_rose(params, "dilation")

    # -------------------------------------------------------- permeability
    def _perm_text(self, p, params, show_k=True):
        ratio = f"{p.K_max / p.K_min:.2f}" if p.K_min > 0 else "inf"
        factor, label = self.k_unit(params)
        if show_k:
            head = (f"Permeability: K_max = {p.K_max / factor:.3e} {label}, "
                    f"K_min = {p.K_min / factor:.3e} {label}, "
                    f"anisotropy {ratio}, K_max azimuth {p.K_max_azimuth:.1f} deg")
        else:
            head = ("Permeability not shown: set a length unit to get K in m² or "
                    "darcy")
        lines = [head,
                 f"tr(F2) = {np.trace(p.F2):.4f}, lambda = {p.connectivity:.3f}"
                 + (" (fitted)" if p.connectivity_mode == "fit" else "")]
        if p.intersections_per_line is not None:
            cl = ("n/a" if p.connections_per_line is None
                  else f"{p.connections_per_line:.3g}")
            lines.append(f"Intersections per line {p.intersections_per_line:.3g} "
                         f"(random sticks), connections per line C_L {cl} (observed)")
        if show_k and p.normal_stress is None:
            lines.append(f"Mean aperture {p.apertures.mean():.3e} m")
        if p.normal_stress is not None:
            lines.append(f"Mean aperture {p.apertures.mean():.3e} m "
                         f"(initial {p.apertures_initial.mean():.3e} m), "
                         f"{int(p.slipped.sum())} of {len(p.slipped)} segments slipping")
        lines += [f"Warning: {w}" for w in p.warnings]
        return "\n".join(lines)

    def _perm_values(self, p, params, show_k=True):
        factor, label = self.k_unit(params)
        out = {"tr(F2)": float(np.trace(p.F2)), "lambda": p.connectivity}
        if show_k:
            out = {"K unit": label, "K_max": p.K_max / factor, "K_min": p.K_min / factor,
                   "Anisotropy K_max/K_min":
                       p.K_max / p.K_min if p.K_min > 0 else float("inf"),
                   "K_max azimuth": p.K_max_azimuth, **out}
        if p.intersections_per_line is not None:
            out["Intersections per line"] = p.intersections_per_line
            out["Connections per line C_L"] = p.connections_per_line
        if p.normal_stress is not None:
            out["Mean aperture"] = float(p.apertures.mean())
            out["Segments slipping"] = int(p.slipped.sum())
        return out

    def _perm_polar(self, params):
        from ..plotting.permeability_plot import plot_permeability_polar
        p = self.permeability(params)
        fig, ax = self._fig(6.5, 6.5, polar=True)
        plot_permeability_polar(p, ax=ax, k_unit=_choice(params, "k_unit", tuple(K_UNITS)))
        return Output(fig, self._perm_text(p, params), self._perm_values(p, params))

    def _fabric_polar(self, params):
        from ..plotting.permeability_plot import plot_fabric_tensor_polar
        # the fabric tensor F2 = sum L^2 / A has no unit: no length unit needed
        show_k = self.metres_per_unit(params, required=False) is not None
        p = self.permeability(params, need_unit=False)
        fig, ax = self._fig(6.5, 6.5, polar=True)
        plot_fabric_tensor_polar(p, ax=ax)
        return Output(fig, self._perm_text(p, params, show_k),
                      self._perm_values(p, params, show_k))

    def _perm_summary(self, params):
        # Same two panels as plotting.permeability_plot.plot_permeability_summary,
        # built on a plain Figure so it can be embedded in the window.
        from ..plotting.permeability_plot import plot_fabric_tensor_polar, plot_permeability_polar
        p = self.permeability(params)
        fig = Figure(figsize=(12, 5), layout="constrained")
        ax1 = fig.add_subplot(1, 2, 1, projection="polar")
        ax2 = fig.add_subplot(1, 2, 2, projection="polar")
        plot_fabric_tensor_polar(p, ax=ax1)
        plot_permeability_polar(p, ax=ax2, k_unit=_choice(params, "k_unit", tuple(K_UNITS)))
        return Output(fig, self._perm_text(p, params), self._perm_values(p, params))

    # ------------------------------------------------------------ exports
    def save_lengths(self, folder):
        tl = os.path.join(folder, "trace_lengths.txt")
        sl = os.path.join(folder, "segment_lengths.txt")
        np.savetxt(tl, self.trace_lengths(), fmt="%.6f")
        np.savetxt(sl, self.segment_lengths(), fmt="%.6f")
        return f"Saved {tl}\nSaved {sl}"

    def run_all(self, folder, params, tabs=None, progress=None, fmt="png", step=None):
        """Every plot in the chosen tabs (default: all) saved in folder as
        fmt (png, tiff or pdf), plus the text exports, as run_fracpaqpy.py
        does. Returns a log string."""
        fmt = fmt.lower().lstrip(".")
        if fmt not in ("png", "tiff", "tif", "pdf"):
            raise ParamError(f"Figure format: expected png, tiff or pdf, got {fmt!r}.")
        self._require()
        os.makedirs(folder, exist_ok=True)
        dpi = _int(params, "dpi", "DPI", minimum=50)
        log = [self.save_lengths(folder)]
        chosen = [a for a in ACTIONS if tabs is None or a.tab in tabs]
        for i, action in enumerate(chosen):
            if progress:
                progress(i, len(chosen), action.label)
            try:
                out = self.run(action.id, params, step=step)
            except ParamError as err:
                log.append(f"{action.label}: skipped ({err})")
                continue
            if out.figure is not None:
                path = os.path.join(folder, f"{action.id}.{fmt}")
                out.figure.savefig(path, dpi=dpi)
                log.append(f"{action.label}: {path}")
            if out.text and action.id in ("summary", "graph_metrics"):
                with open(os.path.join(folder, f"{action.id}.txt"), "w") as fh:
                    fh.write(out.text + "\n")
        for name, saver in (("intensity", lambda: self.save_intensity(folder, params)),
                            ("mle report", lambda: self.save_fit_report(
                                os.path.join(folder, "mle_report.txt"), params))):
            try:
                log.append(saver())
            except ParamError as err:
                log.append(f"{name}: skipped ({err})")
        return "\n".join(log)

    def convert_svg(self, svg_path, split_colours=False):
        from ..utils.convert_svg import convert_svg_to_txt
        paths = convert_svg_to_txt(svg_path, split_colours=split_colours)
        return "Converted:\n" + "\n".join(f"  {p}" for p in paths)
