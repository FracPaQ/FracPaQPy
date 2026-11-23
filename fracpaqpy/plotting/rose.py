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
              equal_area=False, color=None, title=None, strike_bin_width=10.0):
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
    color : colour or list of colours, optional
        Colour of the petals.  None (default, 2026-11-23): each petal is
        coloured by its strike class, as the strike map and histogram
        (cyclic romaO, ``plotting.strike_colours``).
    title : str, optional
    strike_bin_width : float
        Class width in degrees for the default colours (10, the classes of
        the strike map; 0 = continuous).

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
    if color is None:
        from .strike_colours import strike_colours
        color = strike_colours((edges[:-1] + edges[1:]) / 2.0, strike_bin_width)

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


def plot_rose_coloured(angles, values, ax=None, n_bins=36, equal_area=False,
                       cmap='viridis', vmin=0.0, vmax=1.0, label=None,
                       title=None, bidirectional=True):
    """Rose diagram with each petal coloured by a per-segment attribute.

    Used for slip and dilation tendency roses: petal length is the number
    of segments in the strike bin (as in ``plot_rose``) and petal colour is
    the mean of ``values`` over the segments in that bin, on the same
    colour map and limits as the corresponding map, so the rose and the map
    share one colour code.

    Parameters
    ----------
    angles : array-like
        Segment strikes in degrees, [0, 180).
    values : array-like
        One value per segment (e.g. normalised slip tendency).
    cmap, vmin, vmax : colour map and limits (match the map plot).
    label : str, optional
        Colour bar label.
    Other parameters as ``plot_rose``.

    Returns
    -------
    fig, ax
    """
    import matplotlib as mpl

    angles = np.asarray(angles, dtype=float)
    values = np.asarray(values, dtype=float)
    if angles.shape != values.shape:
        raise ValueError("angles and values must have the same length.")

    if bidirectional:
        plot_angles = np.concatenate([angles, angles + 180.0]) % 360.0
        plot_values = np.concatenate([values, values])
    else:
        plot_angles = angles % 360.0
        plot_values = values
    counts, _ = np.histogram(plot_angles, bins=n_bins, range=(0, 360))
    sums, _ = np.histogram(plot_angles, bins=n_bins, range=(0, 360),
                           weights=plot_values)
    with np.errstate(invalid='ignore', divide='ignore'):
        means = np.where(counts > 0, sums / np.maximum(counts, 1), vmin)

    norm = mpl.colors.Normalize(vmin=vmin, vmax=vmax)
    cmap = mpl.colormaps[cmap] if isinstance(cmap, str) else cmap
    colours = cmap(norm(means))

    fig, ax = plot_rose(angles, ax=ax, n_bins=n_bins,
                        bidirectional=bidirectional, equal_area=equal_area,
                        color=colours, title=title)
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax, orientation='horizontal', pad=0.1,
                      shrink=0.7)
    if label:
        cb.set_label(label)
    return fig, ax
