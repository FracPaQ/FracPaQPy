"""
Map plots: intensity (P21), density (P20), and scan circle visualisation.

Follows MATLAB guiFracPaQ2Dpattern.m plotting conventions:
- ``imagesc`` equivalent via ``ax.imshow()``
- Reversed 'hot' colourmap (black = high, white = low)
- Colorbar below the map
- Y-axis inverted at plot time for screen coordinates (y_is_north=False);
  kept upright for geographic coordinates (data model never flips Y)
"""

from __future__ import annotations

import warnings

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from matplotlib.colors import Colormap, ListedColormap, LogNorm, Normalize
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

from ._orient import orient_y_axis

from ..analysis.intensity_density import ScanCircleResult
from ..analysis.geomechanics import GeomechanicsResult
from ..core.data_model import FractureNetwork


# ---------------------------------------------------------------------------
# Colour maps for the length maps
# ---------------------------------------------------------------------------

# Scientific colour maps of Crameri (2018; Crameri et al. 2020), from the
# cmcrameri package, each stopped before its palest colour so that the
# longest fractures stay visible on a white background (approved by Roberto,
# 2026-11-20): lipari to 85% for segment lengths, batlow to 85% for trace
# lengths.  Lengths are coloured on a logarithmic scale.
SEGMENT_LENGTH_CMAP = ("lipari", 0.85)
TRACE_LENGTH_CMAP = ("batlow", 0.85)
_FALLBACK_CMAP = ("inferno", 0.90)        # if cmcrameri is not installed


def length_colormap(name, stop=1.0):
    """A colour map from 0 to *stop* of a Crameri (or matplotlib) map.

    *name* is a cmcrameri map (e.g. ``"batlow"``) or, failing that, any
    matplotlib colour map.  Values below the colour bar (extend="min") and
    masked values take its first colour.
    """
    try:
        import cmcrameri.cm as cmc
        base = getattr(cmc, name)
    except (ImportError, AttributeError):
        if name in matplotlib.colormaps:
            base = matplotlib.colormaps[name]
        else:
            warnings.warn(f"Colour map {name!r} needs the 'cmcrameri' package "
                          "(pip install cmcrameri); using inferno instead.")
            name, stop = _FALLBACK_CMAP
            base = matplotlib.colormaps[name]
    colours = base(np.linspace(0.0, stop, 256))
    cmap = ListedColormap(colours, name=f"{name}_{round(100 * stop)}")
    cmap.set_under(colours[0])
    cmap.set_bad(colours[0])
    return cmap


def _resolve_cmap(cmap, default):
    if cmap is None:
        return length_colormap(*default)
    if isinstance(cmap, Colormap):
        return cmap
    return length_colormap(cmap)


# ---------------------------------------------------------------------------
# Intensity map (P21)
# ---------------------------------------------------------------------------

def plot_intensity_map(
    result: ScanCircleResult,
    network: FractureNetwork | None = None,
    ax: plt.Axes | None = None,
    cmap: str = "hot_r",
    show_traces: bool = True,
    trace_color: str = "0.5",
    trace_lw: float = 0.5,
) -> plt.Axes:
    """Plot the estimated intensity (P21) map.

    Parameters
    ----------
    result : ScanCircleResult
        Output of ``compute_intensity()``.
    network : FractureNetwork, optional
        If provided and *show_traces* is True, traces are overlaid.
    ax : matplotlib Axes, optional
    cmap : str
        Colourmap name.  Default ``"hot_r"`` matches MATLAB's flipped 'hot'.
    show_traces : bool
    trace_color, trace_lw : str, float
        Trace appearance when overlaid.
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(8, 8))

    xmin, xmax, ymin, ymax = result.domain_bounds

    im = ax.imshow(
        result.P21,
        extent=[result.x_centres[0], result.x_centres[-1],
                result.y_centres[0], result.y_centres[-1]],
        origin="lower",
        aspect="equal",
        cmap=cmap,
        vmin=0,
        vmax=result.P21.max() if result.P21.max() > 0 else 1,
        interpolation="nearest",
    )

    if show_traces and network is not None:
        for tr in network.traces:
            ax.plot(tr.nodes[:, 0], tr.nodes[:, 1],
                    color=trace_color, lw=trace_lw)

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    orient_y_axis(ax, network)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title("Estimated Intensity (P21)")

    cb = ax.figure.colorbar(im, ax=ax, orientation="horizontal",
                            pad=0.08, shrink=0.8)
    cb.set_label("Intensity P21")

    return ax


# ---------------------------------------------------------------------------
# Density map (P20)
# ---------------------------------------------------------------------------

def plot_density_map(
    result: ScanCircleResult,
    network: FractureNetwork | None = None,
    ax: plt.Axes | None = None,
    cmap: str = "hot_r",
    show_traces: bool = True,
    trace_color: str = "0.5",
    trace_lw: float = 0.5,
) -> plt.Axes:
    """Plot the estimated density (P20) map.

    Parameters
    ----------
    result : ScanCircleResult
        Output of ``compute_intensity()``.
    network : FractureNetwork, optional
    ax, cmap, show_traces, trace_color, trace_lw :
        Same as :func:`plot_intensity_map`.
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(8, 8))

    xmin, xmax, ymin, ymax = result.domain_bounds

    im = ax.imshow(
        result.P20,
        extent=[result.x_centres[0], result.x_centres[-1],
                result.y_centres[0], result.y_centres[-1]],
        origin="lower",
        aspect="equal",
        cmap=cmap,
        vmin=0,
        vmax=result.P20.max() if result.P20.max() > 0 else 1,
        interpolation="nearest",
    )

    if show_traces and network is not None:
        for tr in network.traces:
            ax.plot(tr.nodes[:, 0], tr.nodes[:, 1],
                    color=trace_color, lw=trace_lw)

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    orient_y_axis(ax, network)
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title("Estimated Density (P20)")

    cb = ax.figure.colorbar(im, ax=ax, orientation="horizontal",
                            pad=0.08, shrink=0.8)
    cb.set_label("Density P20")

    return ax


# ---------------------------------------------------------------------------
# Scan circle visualisation
# ---------------------------------------------------------------------------

def plot_scan_circles(
    result: ScanCircleResult,
    network: FractureNetwork | None = None,
    ax: plt.Axes | None = None,
    trace_color: str = "k",
    circle_color: str = "r",
    circle_lw: float = 0.25,
) -> plt.Axes:
    """Plot trace map with scan circle outlines overlaid.

    Parameters
    ----------
    result : ScanCircleResult
    network : FractureNetwork, optional
    ax : matplotlib Axes, optional
    trace_color, circle_color, circle_lw :
        Appearance parameters.
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(8, 8))

    xmin, xmax, ymin, ymax = result.domain_bounds

    if network is not None:
        for tr in network.traces:
            ax.plot(tr.nodes[:, 0], tr.nodes[:, 1],
                    color=trace_color, lw=0.75)

    r = result.radius
    for xc in result.x_centres:
        for yc in result.y_centres:
            circ = mpatches.Circle((xc, yc), r, fill=False,
                                   edgecolor=circle_color, lw=circle_lw)
            ax.add_patch(circ)

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    orient_y_axis(ax, network)
    ax.set_aspect("equal")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title(f"Scan circles (r={r:.2f}, n={len(result.x_centres)}x{len(result.y_centres)})")

    return ax


# ---------------------------------------------------------------------------
# Geomechanics maps — slip & dilation tendency
# ---------------------------------------------------------------------------

def _tendency_map(
    network: FractureNetwork,
    values: np.ndarray,
    ax: plt.Axes | None,
    cmap: str,
    label: str,
    title: str,
    lw: float,
) -> plt.Axes:
    """Shared helper for slip/dilation tendency maps."""
    import matplotlib.collections as mc

    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(8, 8))

    segments = []
    for trace in network.traces:
        for seg in trace.segments:
            segments.append([tuple(seg.nodes[0]), tuple(seg.nodes[1])])

    lc = mc.LineCollection(
        segments,
        array=values,
        cmap=cmap,
        linewidths=lw,
        clim=(0, 1),
    )
    ax.add_collection(lc)

    if network.domain_bounds is not None:
        xmin, xmax, ymin, ymax = network.domain_bounds
    else:
        all_x = np.concatenate([t.nodes[:, 0] for t in network.traces])
        all_y = np.concatenate([t.nodes[:, 1] for t in network.traces])
        xmin, xmax = all_x.min(), all_x.max()
        ymin, ymax = all_y.min(), all_y.max()

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    orient_y_axis(ax, network)
    ax.set_aspect("equal")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title(title)

    cb = ax.figure.colorbar(lc, ax=ax, orientation="horizontal",
                            pad=0.08, shrink=0.8)
    cb.set_label(label)

    return ax


def plot_slip_tendency_map(
    network: FractureNetwork,
    result: GeomechanicsResult,
    ax: plt.Axes | None = None,
    cmap: str = "viridis",
    lw: float = 1.2,
) -> plt.Axes:
    """Plot segments colour-coded by normalised slip tendency.

    Parameters
    ----------
    network : FractureNetwork
    result : GeomechanicsResult
        Output of ``compute_geomechanics()``.
    ax : matplotlib Axes, optional
    cmap : str
        Colourmap (default ``"viridis"``, matching legacy scripts).
    lw : float
        Line width.
    """
    title = (
        f"Slip Tendency ($T_s$)\n"
        f"$\\sigma_1$={result.sigma1}, $\\sigma_2$={result.sigma2}, "
        f"$\\theta$={result.theta}\u00b0, n={len(result.slip_tendency_norm)}"
    )
    return _tendency_map(
        network, result.slip_tendency_norm, ax, cmap,
        label="Normalised slip tendency", title=title, lw=lw,
    )


def _segment_attribute_map(
    network: FractureNetwork,
    values: np.ndarray,
    ax: plt.Axes | None,
    cmap: str,
    label: str,
    title: str,
    lw: float,
    vmin: float | None = None,
    vmax: float | None = None,
    log: bool = False,
    norm=None,
    ticks=None,
) -> plt.Axes:
    """Shared helper for segment-level attribute maps (length, angle, etc.).

    *norm* (with *ticks* for the colour bar) overrides vmin/vmax/log, e.g.
    the BoundaryNorm of the binned strike classes.

    With ``log=True`` the colours follow a logarithmic scale from *vmin*
    (default: the 1st percentile of the positive values, so a few tiny
    values do not stretch the scale) to *vmax*; smaller values take the
    first colour, shown by an arrow on the colour bar.
    """
    import matplotlib.collections as mc

    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(8, 8))

    segments = []
    for trace in network.traces:
        for seg in trace.segments:
            segments.append([tuple(seg.nodes[0]), tuple(seg.nodes[1])])

    positive = values[values > 0]
    if log and len(positive):
        if vmin is None or vmin <= 0:
            vmin = float(np.percentile(positive, 1))
        if vmax is None:
            vmax = float(positive.max())
        log = vmax > vmin                 # all lengths equal: linear scale
    else:
        log = False
    if not log:
        if vmin is None:
            vmin = float(values.min())
        if vmax is None:
            vmax = float(values.max())
    if norm is None:
        norm = LogNorm(vmin, vmax) if log else Normalize(vmin, vmax)
    else:
        log = False

    lc = mc.LineCollection(
        segments,
        array=values,
        cmap=cmap,
        linewidths=lw,
        norm=norm,
    )
    ax.add_collection(lc)

    if network.domain_bounds is not None:
        xmin, xmax, ymin, ymax = network.domain_bounds
    else:
        all_x = np.concatenate([t.nodes[:, 0] for t in network.traces])
        all_y = np.concatenate([t.nodes[:, 1] for t in network.traces])
        xmin, xmax = all_x.min(), all_x.max()
        ymin, ymax = all_y.min(), all_y.max()

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    orient_y_axis(ax, network)
    ax.set_aspect("equal")
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_title(title)

    extend = "min" if log and values.min() < vmin else "neither"
    if ticks is not None:
        extend = "neither"
    cb = ax.figure.colorbar(lc, ax=ax, orientation="horizontal",
                            pad=0.08, shrink=0.8, extend=extend)
    cb.set_label(label)
    if ticks is not None:
        cb.set_ticks(ticks)
    if log:
        # Plain numbers (0.1, 0.2, 0.5, 1, 2, 5, ...) rather than 10^-1
        cb.ax.xaxis.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0)))
        cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        cb.ax.xaxis.set_minor_formatter(NullFormatter())

    return ax


# ---------------------------------------------------------------------------
# Trace length map
# ---------------------------------------------------------------------------

def plot_trace_length_map(
    network: FractureNetwork,
    ax: plt.Axes | None = None,
    cmap: str | Colormap | None = None,
    lw: float = 1.2,
    log: bool = True,
) -> plt.Axes:
    """Plot traces colour-coded by trace (polyline) length.

    Each segment of a trace is drawn in the colour corresponding to the
    *trace's* total polyline length — matching the legacy fpqTraceLengthMap.py
    convention.

    Parameters
    ----------
    network : FractureNetwork
    ax : matplotlib Axes, optional
    cmap : str or Colormap, optional
        Default: Crameri's batlow, stopped at 85% (``TRACE_LENGTH_CMAP``).
    lw : float
        Line width.
    log : bool
        Logarithmic colour scale (default).  Fracture lengths are strongly
        skewed, so on a linear scale most traces share the colour of the
        short end.
    """
    # Build per-segment array of parent trace lengths
    trace_lengths = []
    for trace in network.traces:
        for _ in trace.segments:
            trace_lengths.append(trace.polyline_length)
    trace_lengths = np.array(trace_lengths)

    n_traces = len(network.traces)
    title = f"Trace length map, n={n_traces}"

    return _segment_attribute_map(
        network, trace_lengths, ax, _resolve_cmap(cmap, TRACE_LENGTH_CMAP),
        label="Trace length", title=title, lw=lw,
        vmin=None if log else 0, log=log,
    )


# ---------------------------------------------------------------------------
# Segment length map
# ---------------------------------------------------------------------------

def plot_segment_length_map(
    network: FractureNetwork,
    ax: plt.Axes | None = None,
    cmap: str | Colormap | None = None,
    lw: float = 1.2,
    log: bool = True,
) -> plt.Axes:
    """Plot segments colour-coded by individual segment length.

    Parameters
    ----------
    network : FractureNetwork
    ax : matplotlib Axes, optional
    cmap : str or Colormap, optional
        Default: Crameri's lipari, stopped at 85% (``SEGMENT_LENGTH_CMAP``).
    lw : float
    log : bool
        Logarithmic colour scale (default); see ``plot_trace_length_map``.
    """
    seg_lengths = np.array([
        seg.length for trace in network.traces for seg in trace.segments
    ])

    n_segs = len(seg_lengths)
    title = f"Segment length map, n={n_segs}"

    return _segment_attribute_map(
        network, seg_lengths, ax, _resolve_cmap(cmap, SEGMENT_LENGTH_CMAP),
        label="Segment length", title=title, lw=lw,
        vmin=None if log else 0, log=log,
    )


# ---------------------------------------------------------------------------
# Segment angle (strike) map
# ---------------------------------------------------------------------------

def plot_segment_angle_map(
    network: FractureNetwork,
    ax: plt.Axes | None = None,
    cmap: str | Colormap | None = None,
    lw: float = 1.2,
    bin_width: float = 10.0,
) -> plt.Axes:
    """Plot segments colour-coded by strike angle.

    Strike is axial (0 = 180 degrees), so the colour scale is cyclic: Crameri's
    romaO, in classes of *bin_width* degrees with edges at 0, 10, 20, ...
    (2026-11-23, Roberto, after Dave's feedback; it was cividis_r, which gave
    0 and 179 degrees opposite colours).  The rose diagram and the strike
    histogram use the same classes (``plotting.strike_colours``).

    Parameters
    ----------
    network : FractureNetwork
    ax : matplotlib Axes, optional
    cmap : str or Colormap, optional
        Cyclic base colour map (default romaO).
    lw : float
    bin_width : float
        Class width in degrees, a divisor of 180 (default 10); 0 gives a
        continuous scale.
    """
    from .strike_colours import strike_cmap_norm
    seg_angles = np.array([
        seg.angle for trace in network.traces for seg in trace.segments
    ])

    n_segs = len(seg_angles)
    title = f"Segment angle map, n={n_segs}"

    cmap, norm, ticks = strike_cmap_norm(bin_width, cmap)
    label = "Segment strike [\u00b0]" + (f", {bin_width:g}\u00b0 classes" if bin_width else "")
    return _segment_attribute_map(
        network, seg_angles, ax, cmap,
        label=label, title=title, lw=lw, norm=norm, ticks=ticks,
    )


# ---------------------------------------------------------------------------
# Geomechanics maps — slip & dilation tendency
# ---------------------------------------------------------------------------

def plot_dilation_tendency_map(
    network: FractureNetwork,
    result: GeomechanicsResult,
    ax: plt.Axes | None = None,
    cmap: str = "viridis",
    lw: float = 1.2,
) -> plt.Axes:
    """Plot segments colour-coded by dilation tendency.

    Parameters
    ----------
    network : FractureNetwork
    result : GeomechanicsResult
        Output of ``compute_geomechanics()``.
    ax : matplotlib Axes, optional
    cmap : str
    lw : float
    """
    title = (
        f"Dilation Tendency ($T_d$)\n"
        f"$\\sigma_1$={result.sigma1}, $\\sigma_2$={result.sigma2}, "
        f"$\\theta$={result.theta}\u00b0, n={len(result.dilation_tendency)}"
    )
    return _tendency_map(
        network, result.dilation_tendency, ax, cmap,
        label="Dilation tendency", title=title, lw=lw,
    )
