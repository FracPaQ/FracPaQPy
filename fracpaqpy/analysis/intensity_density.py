"""
Fracture intensity (P21) and density (P20) via Mauldon et al. (2001)
circular scan window method.

P21 (intensity) = n / (4 * r)
    n = number of trace–circle perimeter intersections
    Units: L^{-1}

P20 (density) = m / (2 * pi * r^2)
    m = number of trace segment endpoints inside the circle
    Units: L^{-2}

Reference
---------
Mauldon, M., Dunne, W.M. & Rohrbaugh, M.B. (2001).
Circular scanlines and circular windows: new tools for characterizing
the geometry of fracture traces. J. Struct. Geol. 23(2), 247-258.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..core.data_model import FractureNetwork


# ---------------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------------

@dataclass
class ScanCircleResult:
    """Result of a scan-circle intensity / density calculation."""

    P21: np.ndarray             # shape (ny, nx) — intensity grid
    P20: np.ndarray             # shape (ny, nx) — density grid
    x_centres: np.ndarray       # shape (nx,) — circle centre x coords
    y_centres: np.ndarray       # shape (ny,) — circle centre y coords
    radius: float               # scan circle radius
    domain_bounds: tuple        # (xmin, xmax, ymin, ymax)


# ---------------------------------------------------------------------------
# Auto-radius heuristic
# ---------------------------------------------------------------------------

def suggest_radius(network: FractureNetwork) -> float:
    """Suggest a scan circle radius based on the fracture population.

    Heuristic
    ---------
    ``radius = median(trace_chord_lengths)``

    The median chord length is a robust measure of the characteristic
    fracture size.  A scan circle of this radius is large enough to
    intersect typical fractures, yet small enough to resolve spatial
    variation.  It is insensitive to a few very long or very short traces.

    Parameters
    ----------
    network : FractureNetwork
        Must contain at least one trace.

    Returns
    -------
    float
        Suggested radius in map units.
    """
    if not network.traces:
        raise ValueError("Cannot suggest radius for an empty network.")
    lengths = np.array([t.chord_length for t in network.traces])
    return float(np.median(lengths))


# ---------------------------------------------------------------------------
# Grid setup (mirrors MATLAB guiFracPaQ2Dpattern.m lines 68-100)
# ---------------------------------------------------------------------------

def _setup_scan_grid(
    xmin: float, xmax: float, ymin: float, ymax: float,
    n_circles: int | None = None,
    radius: float | None = None,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute scan circle centres and radius.

    Exactly one of *n_circles* or *radius* drives the grid layout:

    - **n_circles** (MATLAB-compatible): the shorter domain dimension is
      divided into *n_circles* intervals; the longer dimension is tiled
      with the same spacing.  Radius is derived as ``0.99 * delta / 2``.
    - **radius** (auto or user-specified): the grid spacing is derived
      from the radius as ``delta = 2 * radius / 0.99``, and circles are
      tiled uniformly across both dimensions.

    Parameters
    ----------
    xmin, xmax, ymin, ymax : float
        Domain bounding box.
    n_circles : int, optional
        Number of circles along the shorter axis.
    radius : float, optional
        Explicit circle radius.  Overrides *n_circles* if both given.

    Returns
    -------
    x_centres, y_centres : 1-D arrays
        Circle centre coordinates.
    radius : float
        Circle radius used.
    """
    dx = xmax - xmin
    dy = ymax - ymin

    if radius is not None:
        # --- Radius-driven grid ---
        delta = (radius * 2) / 0.99
        x_num = max(1, int(np.floor(dx / delta - 1)))
        y_num = max(1, int(np.floor(dy / delta - 1)))
        x_delta = dx / (x_num + 1)
        y_delta = dy / (y_num + 1)
    else:
        # --- n_circles-driven grid (MATLAB compatible) ---
        if n_circles is None:
            n_circles = 10

        if dx > dy:
            y_num = n_circles
            y_delta = dy / (y_num + 1)
            radius = 0.99 * y_delta / 2.0
            x_delta = (radius * 2) / 0.99
            x_num = int(np.floor(dx / x_delta - 1))
        elif dx < dy:
            x_num = n_circles
            x_delta = dx / (x_num + 1)
            radius = 0.99 * x_delta / 2.0
            y_delta = (radius * 2) / 0.99
            y_num = int(np.floor(dy / y_delta - 1))
        else:
            x_num = n_circles
            y_num = n_circles
            x_delta = dx / (x_num + 1)
            y_delta = dy / (y_num + 1)
            radius = 0.99 * min(x_delta, y_delta) / 2.0

    # Centre coordinates: xmin + delta*1, xmin + delta*2, ...
    x_centres = xmin + x_delta * np.arange(1, x_num + 1)
    y_centres = ymin + y_delta * np.arange(1, y_num + 1)

    return x_centres, y_centres, radius


# ---------------------------------------------------------------------------
# Segment extraction helpers
# ---------------------------------------------------------------------------

def _extract_segments(network: FractureNetwork) -> tuple[np.ndarray, np.ndarray]:
    """Return all segment endpoints as (N, 2) arrays for Point1 and Point2."""
    p1_list = []
    p2_list = []
    for trace in network.traces:
        for seg in trace.segments:
            p1_list.append(seg.nodes[0])
            p2_list.append(seg.nodes[1])
    return np.array(p1_list), np.array(p2_list)


# ---------------------------------------------------------------------------
# Core counting — vectorised per circle
# ---------------------------------------------------------------------------

def _scan_circle_counts(
    cx: float, cy: float, r: float,
    p1: np.ndarray, p2: np.ndarray,
) -> tuple[int, int]:
    """Count intersections (n) and enclosed endpoints (m) for one circle.

    Follows the MATLAB algorithm in guiFracPaQ2Dpattern.m lines 175-250.

    Parameters
    ----------
    cx, cy : float
        Circle centre.
    r : float
        Circle radius.
    p1, p2 : ndarray, shape (N, 2)
        Segment start / end points.

    Returns
    -------
    n : int
        Number of segment–circle perimeter intersections (for P21).
    m : int
        Number of segment endpoints inside the circle (for P20).
    """
    # Distance of each endpoint from circle centre
    d1 = np.sqrt((p1[:, 0] - cx) ** 2 + (p1[:, 1] - cy) ** 2)
    d2 = np.sqrt((p2[:, 0] - cx) ** 2 + (p2[:, 1] - cy) ** 2)

    inside1 = d1 < r
    inside2 = d2 < r

    # m = total endpoints inside circle
    m = int(np.sum(inside1) + np.sum(inside2))

    # Classify segments for n counting
    both_inside = inside1 & inside2          # no intersection with perimeter
    one_inside = inside1 ^ inside2           # exactly one endpoint inside → 1 intersection each

    n = int(np.sum(one_inside))

    # Both outside — check if segment crosses through the circle
    # using parametric line–circle intersection.
    #
    # The MATLAB code (guiFracPaQ2Dpattern.m lines 235-238) uses a
    # straddle check that fails for axis-aligned segments passing through
    # the circle centre.  We replace it with a proper parametric test:
    # solve for t in [0, 1] where P(t) = P1 + t*(P2 - P1) lies on the
    # circle.  This is a quadratic in t:
    #   a*t^2 + b*t + c = 0
    # where a = |P2-P1|^2, b = 2*(P1-C)·(P2-P1), c = |P1-C|^2 - r^2.
    # If both roots are in [0, 1], the segment crosses through (n += 2).
    both_outside = ~inside1 & ~inside2
    idx = np.where(both_outside)[0]

    if len(idx) > 0:
        # Translate so circle centre is at origin
        x1 = p1[idx, 0] - cx
        x2 = p2[idx, 0] - cx
        y1 = p1[idx, 1] - cy
        y2 = p2[idx, 1] - cy

        dx = x2 - x1
        dy = y2 - y1

        a = dx ** 2 + dy ** 2
        b = 2.0 * (x1 * dx + y1 * dy)
        c = x1 ** 2 + y1 ** 2 - r ** 2

        disc = b ** 2 - 4.0 * a * c

        has_roots = disc > 0
        # Only process segments where the infinite line intersects
        jj = np.where(has_roots)[0]
        if len(jj) > 0:
            sq = np.sqrt(disc[jj])
            a_j = a[jj]
            b_j = b[jj]
            t1 = (-b_j - sq) / (2.0 * a_j)
            t2 = (-b_j + sq) / (2.0 * a_j)
            # Both roots in [0, 1] → segment crosses through the circle
            crosses = (t1 >= 0) & (t1 <= 1) & (t2 >= 0) & (t2 <= 1)
            n += int(np.sum(crosses)) * 2

    return n, m


# ---------------------------------------------------------------------------
# Main public function
# ---------------------------------------------------------------------------

def compute_intensity(
    network: FractureNetwork,
    n_circles: int | None = None,
    radius: float | None = None,
) -> ScanCircleResult:
    """Compute P21 (intensity) and P20 (density) maps using scan circles.

    The grid can be controlled in three ways (in order of precedence):

    1. **radius** — explicit circle radius in map units.  The grid
       spacing is derived automatically so circles tile the domain.
    2. **n_circles** — number of circles along the shorter axis
       (MATLAB-compatible).  Radius is derived from the spacing.
    3. **Neither** (default) — auto-radius via :func:`suggest_radius`,
       which uses the median trace chord length.  This adapts the
       scan window to the characteristic fracture size in the dataset.

    Parameters
    ----------
    network : FractureNetwork
        Must have ``domain_bounds`` set (from ``load_node_file()``).
    n_circles : int, optional
        Number of scan circles along the shorter domain axis.
    radius : float, optional
        Explicit circle radius.  Takes precedence over *n_circles*.

    Returns
    -------
    ScanCircleResult
        Contains P21 and P20 grids, circle centres, radius, and bounds.
    """
    if network.domain_bounds is None:
        raise ValueError(
            "FractureNetwork.domain_bounds must be set. "
            "Use load_node_file() or set (xmin, xmax, ymin, ymax) manually."
        )

    # Resolve radius / n_circles precedence
    if radius is None and n_circles is None:
        radius = suggest_radius(network)

    xmin, xmax, ymin, ymax = network.domain_bounds
    x_centres, y_centres, radius = _setup_scan_grid(
        xmin, xmax, ymin, ymax, n_circles=n_circles, radius=radius,
    )

    p1, p2 = _extract_segments(network)

    nx_ = len(x_centres)
    ny_ = len(y_centres)
    P21 = np.zeros((ny_, nx_))
    P20 = np.zeros((ny_, nx_))

    for i, xc in enumerate(x_centres):
        for j, yc in enumerate(y_centres):
            n, m = _scan_circle_counts(xc, yc, radius, p1, p2)
            P21[j, i] = n / (4.0 * radius)
            P20[j, i] = m / (2.0 * np.pi * radius ** 2)

    return ScanCircleResult(
        P21=P21,
        P20=P20,
        x_centres=x_centres,
        y_centres=y_centres,
        radius=radius,
        domain_bounds=(xmin, xmax, ymin, ymax),
    )


def export_intensity_density(
    result: ScanCircleResult,
    intensity_path: str | None = None,
    density_path: str | None = None,
) -> None:
    """Write P21 and/or P20 grids to text files.

    Output format matches MATLAB: ``x  y  value`` per scan circle centre,
    column-major order (x varies slowest).

    Parameters
    ----------
    result : ScanCircleResult
    intensity_path : str, optional
        File path for P21 data.
    density_path : str, optional
        File path for P20 data.
    """
    for path, grid in [(intensity_path, result.P21),
                       (density_path, result.P20)]:
        if path is None:
            continue
        with open(path, "w") as f:
            for i, xc in enumerate(result.x_centres):
                for j, yc in enumerate(result.y_centres):
                    f.write(f"{xc:8.1f} {yc:8.1f} {grid[j, i]:14.8f}\n")
