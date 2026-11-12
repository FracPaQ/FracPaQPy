"""
Polar plots for the Oda crack tensor and permeability.

Follows MATLAB guiFracPaQ2Dtensor.m conventions:
- ThetaDir = clockwise (geological)
- ThetaZeroLocation = top (North)
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from ..analysis.permeability import PermeabilityResult


def plot_permeability_polar(
    result: PermeabilityResult,
    ax: plt.Axes | None = None,
    color: str = "b",
    lw: float = 1.5,
) -> plt.Axes:
    """Polar plot of directional permeability.

    Parameters
    ----------
    result : PermeabilityResult
        Output of ``compute_permeability()``.
    ax : matplotlib polar Axes, optional
    color : str
    lw : float
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, subplot_kw={"projection": "polar"},
                               figsize=(6, 6))

    ax.plot(result.alpha, result.K_polar, color=color, lw=lw)
    ax.set_theta_direction(-1)       # clockwise
    ax.set_theta_zero_location("N")  # North at top
    ax.set_title(
        f"Permeability tensor\n"
        f"$K_{{max}}$={result.K_max:.2e}, $K_{{min}}$={result.K_min:.2e}",
        pad=20,
    )

    return ax


def plot_fabric_tensor_polar(
    result: PermeabilityResult,
    ax: plt.Axes | None = None,
    color: str = "r",
    lw: float = 1.5,
) -> plt.Axes:
    """Polar plot of the 2nd-rank fabric tensor F2.

    Parameters
    ----------
    result : PermeabilityResult
    ax : matplotlib polar Axes, optional
    color : str
    lw : float
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, subplot_kw={"projection": "polar"},
                               figsize=(6, 6))

    ax.plot(result.alpha, result.F2_polar, color=color, lw=lw)
    ax.set_theta_direction(-1)
    ax.set_theta_zero_location("N")

    F0 = np.trace(result.F2)
    ax.set_title(
        f"Fabric tensor (F2)\ntr(F2) = {F0:.4f}",
        pad=20,
    )

    return ax


def plot_permeability_summary(
    result: PermeabilityResult,
    figsize: tuple = (12, 5),
) -> plt.Figure:
    """Two-panel summary: fabric tensor + permeability tensor.

    Parameters
    ----------
    result : PermeabilityResult
    figsize : tuple

    Returns
    -------
    matplotlib.Figure
    """
    fig, (ax1, ax2) = plt.subplots(
        1, 2, subplot_kw={"projection": "polar"}, figsize=figsize,
    )

    plot_fabric_tensor_polar(result, ax=ax1)
    plot_permeability_polar(result, ax=ax2)

    fig.tight_layout()
    return fig
