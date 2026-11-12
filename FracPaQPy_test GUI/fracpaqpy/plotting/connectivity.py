"""
Manzocchi (2002) I-Y-X ternary diagram for fracture connectivity.

Ternary vertices (following FracPaQ convention):
  Y (lower-left)  — splay / T-junction nodes
  X (lower-right) — crossing nodes
  I (top)          — isolated tip nodes

CL contour lines from Sanderson & Nixon (2015) equations 5c.

Coordinate transform follows triplot.m / tripts.m (Middleton 1995,
modified by Healy 2017).
"""

import numpy as np
import matplotlib.pyplot as plt

from ..analysis.network import connectivity_fractions


# ---------------------------------------------------------------------------
# Ternary coordinate transform
# ---------------------------------------------------------------------------

_XSCALE = 2.0 / np.sqrt(3.0)


def _ternary_to_xy(pct_y, pct_x, pct_i):
    """Convert ternary percentages [Y%, X%, I%] to plot (xx, yy).

    Matches the MATLAB tripts.m transform exactly.
    """
    pct_y = np.asarray(pct_y, dtype=float)
    pct_x = np.asarray(pct_x, dtype=float)
    pct_i = np.asarray(pct_i, dtype=float)

    yy = -(100.0 - pct_i) / 100.0
    x3 = pct_y * _XSCALE / 100.0
    x2 = pct_i / 173.2  # tan(60°) = 1.732
    xx = _XSCALE - x2 - x3

    return xx, yy


# ---------------------------------------------------------------------------
# Ternary frame
# ---------------------------------------------------------------------------

def _draw_ternary_frame(ax):
    """Draw the triangle outline, grid lines, and vertex labels."""
    # Triangle vertices: Y (lower-left), I (top), X (lower-right)
    verts_x = [0, _XSCALE / 2, _XSCALE, 0]
    verts_y = [-1, 0, -1, -1]
    ax.plot(verts_x, verts_y, '-k', linewidth=1.0)

    # Grid lines at 10% intervals (same as triplot.m)
    for i in range(1, 10):
        x1 = i * _XSCALE / 20
        x2 = (20 - i) * _XSCALE / 20
        x3 = i * _XSCALE / 10
        y1 = -1 + i / 10
        y2 = -i / 10

        # Three sets of parallel lines
        ax.plot([x1, x2], [y1, y1], ':', color='grey', linewidth=0.25)
        ax.plot([x1, x3], [y1, -1], ':', color='grey', linewidth=0.25)
        ax.plot([x3, _XSCALE / 2 + x1], [-1, y2], ':', color='grey',
                linewidth=0.25)

    # Vertex labels
    ax.text(-0.05, -1.0, 'Y', fontsize=12, fontweight='bold',
            ha='right', va='center')
    ax.text(_XSCALE + 0.05, -1.0, 'X', fontsize=12, fontweight='bold',
            ha='left', va='center')
    ax.text(_XSCALE / 2, 0.03, 'I', fontsize=12, fontweight='bold',
            ha='center', va='bottom')

    ax.set_aspect('equal')
    ax.axis('off')


# ---------------------------------------------------------------------------
# CL contour lines — Sanderson & Nixon (2015) eqs 5c
# ---------------------------------------------------------------------------

# Each CL line is defined by two endpoints in [Y%, X%, I%] space.
_CL2_LINE = np.array([
    [50.0, 0.0, 50.0],
    [0.0, 33.0, 67.0],
])

_CL357_LINE = np.array([
    [(8.3 / 9.3) * 100, 0.0, (1.0 / 9.3) * 100],
    [0.0, (0.8925 / 1.8925) * 100, (1.0 / 1.8925) * 100],
])


def _draw_cl_lines(ax, colour='k'):
    """Draw CL=2 and CL=3.57 contour lines with labels."""
    for cl_data, label in [(_CL2_LINE, r'$C_L$ = 2'),
                           (_CL357_LINE, r'$C_L$ = 3.57')]:
        xx, yy = _ternary_to_xy(cl_data[:, 0], cl_data[:, 1], cl_data[:, 2])
        ax.plot(xx, yy, '-', color=colour, linewidth=1.0)

        # Label at the second point (X-axis side)
        ax.text(xx[1], yy[1], f'  {label}', fontsize=9, va='center',
                color=colour)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def plot_ternary(network, ax=None, marker_colour='b', marker_size=12,
                 show_cl_lines=True):
    """Plot Manzocchi (2002) I-Y-X ternary diagram.

    Parameters
    ----------
    network : FractureNetwork
        Must have nodes_I, nodes_Y, nodes_X populated.
    ax : matplotlib Axes, optional
        If None, a new figure is created.
    marker_colour : str
        Colour of the data point marker.
    marker_size : float
        Size of the data point marker.
    show_cl_lines : bool
        If True, draw Sanderson & Nixon (2015) CL contour lines.

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(8, 7))
    else:
        fig = ax.get_figure()

    # Draw frame and grid
    _draw_ternary_frame(ax)

    # CL contour lines
    if show_cl_lines:
        _draw_cl_lines(ax)

    # Compute fractions
    f = connectivity_fractions(network)
    pct_y = f['CY'] * 100
    pct_x = f['CX'] * 100
    pct_i = f['CI'] * 100

    # Plot data point
    xx, yy = _ternary_to_xy(pct_y, pct_x, pct_i)
    ax.plot(xx, yy, 'o', markerfacecolor=marker_colour,
            markeredgecolor='k', markersize=marker_size, zorder=5)

    # Title with fractions
    title = (f'Connectivity of traces\n'
             f'Y:X:I = {f["CY"]:.2f}:{f["CX"]:.2f}:{f["CI"]:.2f}')
    ax.set_title(title, fontsize=12)

    return fig, ax
