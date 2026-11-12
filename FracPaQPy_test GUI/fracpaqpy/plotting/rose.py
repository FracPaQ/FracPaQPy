"""
Rose diagram (circular histogram) for fracture strike angles.

Adapted from fracpaq.rose() by Joe Kington (2013) and Dave Healy (2020).
See fpqSegmentAngleRose.py for the original usage pattern.

Conventions:
- Geological strike: 0 = North (top), clockwise positive.
- Bidirectional: strikes are axial data in [0, 180), so each value
  is plotted at both theta and theta+180.
- Equal-area option: bar height = sqrt(count), so area is proportional
  to frequency (following roseEqualArea.m from FracPaQ).

Note: Uses ax.bar() rather than PatchCollection to ensure the polar
transform (theta_direction, theta_offset) is applied correctly.
PatchCollection bypasses the axes transform pipeline, causing a
left-right mirror of the compass directions.
"""

import numpy as np
import matplotlib.pyplot as plt


def plot_rose(angles, ax=None, n_bins=36, bidirectional=True,
              equal_area=False, color='C0', title=None):
    """Plot a rose diagram of fracture strike angles.

    Parameters
    ----------
    angles : array-like
        Segment angles in degrees, range [0, 180) (geological strike).
    ax : matplotlib polar Axes, optional
        If None, a new polar figure is created.
    n_bins : int
        Number of bins over the full 360 range.
    bidirectional : bool
        If True (default), treat angles as axial data: each angle
        theta is also plotted at theta + 180.  Standard for strikes.
    equal_area : bool
        If True, bar height = sqrt(count) so petal *area* is
        proportional to frequency (FracPaQ roseEqualArea.m convention).
    color : str
        Colour for rose petals.
    title : str, optional

    Returns
    -------
    fig, ax
    """
    angles = np.asarray(angles, dtype=float)
    n_data = len(angles)

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 6),
                               subplot_kw=dict(projection='polar'))
    else:
        fig = ax.get_figure()

    # Geological convention: North at top, clockwise positive
    ax.set_theta_direction(-1)
    ax.set_theta_offset(np.radians(90))

    # Bidirectional: duplicate at +180
    if bidirectional:
        plot_angles = np.concatenate([angles, angles + 180.0])
    else:
        plot_angles = angles.copy()

    # Wrap to [0, 360)
    plot_angles = plot_angles % 360.0

    # Bin
    counts, edges = np.histogram(plot_angles, bins=n_bins, range=(0, 360))

    if equal_area:
        heights = np.sqrt(counts.astype(float))
    else:
        heights = counts.astype(float)

    # Draw bars using ax.bar() — this correctly applies the polar
    # transform (theta_direction, theta_offset).  PatchCollection
    # bypasses the transform and produces a mirrored diagram.
    edges_rad = np.radians(edges)
    widths = np.diff(edges_rad)

    ax.bar(edges_rad[:-1], heights, width=widths, bottom=0,
           align='edge', color=color, edgecolor='k', linewidth=0.5)

    # Tick labels: compass directions
    ax.set_xticks(np.radians(range(0, 360, 45)))
    ax.set_xticklabels(['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW'])

    # Radial grid
    max_count = max(counts) if len(counts) > 0 else 1
    n_rticks = 5
    rtick_step = int(np.ceil(max_count / n_rticks)) if max_count > 0 else 1
    if equal_area:
        rtick_values = np.sqrt(np.arange(0, max_count + rtick_step,
                                         rtick_step).astype(float))
        ax.set_yticks(rtick_values)
        ax.set_yticklabels([str(int(round(v**2))) for v in rtick_values])
    else:
        ax.set_yticks(np.arange(0, max_count + rtick_step, rtick_step))

    ax.set_axisbelow(True)

    if title is None:
        kind = 'equal-area ' if equal_area else ''
        title = f'Strike rose diagram ({kind}n={n_data})'
    ax.set_title(title, pad=15)

    return fig, ax
