"""Colours for strike (axial angle) data, shared by the strike map, the rose
diagram and the strike histogram (2026-11-23, Roberto, after Dave's feedback).

Strike is axial: 0 and 180 degrees are the same direction, so the colour
scale must be cyclic.  Crameri's romaO (cmcrameri; Crameri 2018) is used,
binned into classes of ``bin_width`` degrees with edges at 0, 10, 20, ...
(default 10, the same classes as the default rose diagram and strike
histogram), each class coloured by romaO at its centre.  ``bin_width=0``
gives a continuous scale.
"""

from __future__ import annotations

import warnings

import matplotlib
import numpy as np
from matplotlib.colors import BoundaryNorm, Colormap, ListedColormap, Normalize

STRIKE_CMAP = "romaO"                 # cmcrameri cyclic map
STRIKE_BIN_WIDTH = 10.0               # degrees; 0 = continuous
_FALLBACK = "twilight_shifted"        # cyclic, if cmcrameri is missing


def strike_colormap(name: str | Colormap | None = None) -> Colormap:
    """The cyclic base colour map (romaO, or *name*)."""
    if isinstance(name, Colormap):
        return name
    name = name or STRIKE_CMAP
    try:
        import cmcrameri.cm as cmc
        return getattr(cmc, name)
    except (ImportError, AttributeError):
        if name in matplotlib.colormaps:
            return matplotlib.colormaps[name]
        warnings.warn(f"Colour map {name!r} needs the 'cmcrameri' package "
                      f"(pip install cmcrameri); using {_FALLBACK} instead.")
        return matplotlib.colormaps[_FALLBACK]


def _check_width(bin_width: float) -> float:
    bin_width = float(bin_width)
    if bin_width < 0 or bin_width > 180:
        raise ValueError("bin_width must be between 0 and 180 degrees.")
    if bin_width > 0 and abs(180.0 / bin_width - round(180.0 / bin_width)) > 1e-9:
        raise ValueError("bin_width must divide 180 (e.g. 5, 10, 15, 30).")
    return bin_width


def strike_cmap_norm(bin_width: float = STRIKE_BIN_WIDTH,
                     cmap: str | Colormap | None = None):
    """``(cmap, norm, ticks)`` for strikes in [0, 180].

    Binned: a ListedColormap with one colour per class (romaO at the class
    centre) and a BoundaryNorm on the class edges.  Continuous
    (``bin_width=0``): the base map with Normalize(0, 180).
    """
    bin_width = _check_width(bin_width)
    base = strike_colormap(cmap)
    ticks = np.arange(0, 181, 30)
    if bin_width == 0:
        return base, Normalize(0.0, 180.0), ticks
    n = int(round(180.0 / bin_width))
    edges = np.linspace(0.0, 180.0, n + 1)
    centres = (edges[:-1] + edges[1:]) / 2.0
    listed = ListedColormap(base(centres / 180.0), name=f"{base.name}_{bin_width:g}deg")
    return listed, BoundaryNorm(edges, n), ticks


def strike_colours(angles, bin_width: float = STRIKE_BIN_WIDTH,
                   cmap: str | Colormap | None = None) -> np.ndarray:
    """RGBA colours (N, 4) for strike angles in degrees (any range; taken
    modulo 180, so a petal at 200 degrees has the colour of 20 degrees)."""
    bin_width = _check_width(bin_width)
    a = np.mod(np.asarray(angles, dtype=float), 180.0)
    base = strike_colormap(cmap)
    if bin_width == 0:
        return base(a / 180.0)
    k = np.minimum(np.floor(a / bin_width), 180.0 / bin_width - 1)
    return base((k + 0.5) * bin_width / 180.0)
