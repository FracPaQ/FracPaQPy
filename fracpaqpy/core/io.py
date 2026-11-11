"""
I/O functions: load fracture trace data from node files and SVG files.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .data_model import FractureNetwork, build_trace


def _build_network(
    raw_traces: list[np.ndarray],
    y_is_north: bool,
    scale: float,
) -> FractureNetwork:
    """Shared helper: normalise, scale, and build a FractureNetwork.

    Parameters
    ----------
    raw_traces : list of (N, 2) arrays
        Raw coordinate arrays (one per trace).
    y_is_north : bool
        Coordinate convention flag passed to ``build_trace()``.
    scale : float
        Multiplicative scale factor applied to coordinates after
        normalisation (e.g. metres per pixel).
    """
    if not raw_traces:
        return FractureNetwork()

    # Find global min for normalisation
    all_coords = np.vstack(raw_traces)
    x_min, y_min = all_coords[:, 0].min(), all_coords[:, 1].min()

    # Normalise to (0, 0) origin, then apply scale
    traces = []
    for i, coords in enumerate(raw_traces):
        normalised = (coords - np.array([x_min, y_min])) * scale
        traces.append(build_trace(normalised, trace_id=i,
                                  y_is_north=y_is_north))

    # Compute domain bounds from scaled coordinates
    all_norm = np.vstack([t.nodes for t in traces])
    xmin, ymin = all_norm[:, 0].min(), all_norm[:, 1].min()
    xmax, ymax = all_norm[:, 0].max(), all_norm[:, 1].max()
    area = (xmax - xmin) * (ymax - ymin)

    return FractureNetwork(
        traces=traces,
        domain_area=area,
        domain_bounds=(xmin, xmax, ymin, ymax),
    )


def load_node_file(
    filename: str,
    y_is_north: bool = False,
    scale: float = 1.0,
) -> FractureNetwork:
    """Load an ASCII tab-delimited node file.

    File format: one trace per line, with x y coordinate pairs
    separated by whitespace. Lines with fewer than 2 nodes are skipped.

    Coordinates are normalised to origin (0, 0) by subtracting
    (min_x, min_y) from all coordinates, then multiplied by *scale*.

    Parameters
    ----------
    filename : str
        Path to the node file.
    y_is_north : bool
        If True, the Y-axis in the input data points North (geographic /
        projected coordinates).  If False (default), Y increases downward
        (screen / image coordinates, as in MATLAB FracPaQ ``axis ij``),
        and segment angles are corrected to true geographic strike.
    scale : float
        Scale factor applied to all coordinates after normalisation.
        Use this to convert pixel coordinates to real-world units
        (e.g. ``scale=0.5`` means 1 pixel = 0.5 metres).  Default 1.0
        (no scaling).

    Returns
    -------
    FractureNetwork
    """
    raw_traces = []

    with open(filename, 'r') as f:
        for line in f:
            values = [float(x) for x in line.split()]
            n_nodes = len(values) // 2
            if n_nodes < 2:
                continue
            # Reshape into (N, 2) array of [x, y] pairs
            coords = np.array(values[:n_nodes * 2]).reshape(n_nodes, 2)
            raw_traces.append(coords)

    return _build_network(raw_traces, y_is_north, scale)


def load_svg_file(
    filename: str | Path,
    y_is_north: bool = False,
    scale: float = 1.0,
) -> FractureNetwork:
    """Load fracture traces from an SVG file.

    Reads ``<path>``, ``<polyline>``, and ``<line>`` elements from the SVG,
    merges all stroke colours into a single network, normalises coordinates
    to (0, 0) origin, scales by *scale*, and returns a fully populated
    :class:`FractureNetwork`.

    Parameters
    ----------
    filename : str or Path
        Path to the SVG file.
    y_is_north : bool
        If True, Y-axis points North (geographic coords).  If False
        (default), Y increases downward (screen/SVG coords) and segment
        angles are corrected to true geographic strike.
    scale : float
        Scale factor applied to all coordinates after normalisation.
        Use this to convert pixel coordinates to real-world units
        (e.g. ``scale=0.5`` means 1 pixel = 0.5 metres).  Default 1.0
        (no scaling).

    Returns
    -------
    FractureNetwork
    """
    from ..utils.convert_svg import convert_svg

    raw_traces = convert_svg(filename, by_colour=False)

    # Filter out degenerate traces (fewer than 2 nodes)
    raw_traces = [t for t in raw_traces if len(t) >= 2]

    return _build_network(raw_traces, y_is_north, scale)
