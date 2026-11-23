"""
Distribution plots for fracture lengths and segment lengths.

Includes:
- Histogram (linear)
- Log-log density (binned)
- Log-log CCDF with MLE fitted lines and comparison annotation
- PDF with fit overlay
- xmin diagnostic plots

Plotting conventions follow the legacy fpq scripts by David Healy
(fpqTraceLengthHist.py, fpqTraceLengthLogLog.py, fpqSegmentLengthHist.py)
and the ``FittingData.ipynb`` reference notebook.
"""

import numpy as np
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Histogram (linear scale)
# ---------------------------------------------------------------------------

def plot_length_histogram(lengths, ax=None, n_bins=20, xlabel='Length',
                          title=None, color='C0'):
    """Plot a histogram of lengths with count and frequency axes.

    Follows the pattern from fpqTraceLengthHist.py / fpqSegmentLengthHist.py.

    Parameters
    ----------
    lengths : array-like
        Positive length values.
    ax : matplotlib Axes, optional
    n_bins : int
    xlabel : str
    title : str, optional
    color : colour, optional
        None (default, 2026-11-23): each bar is coloured by its strike class,
        as the strike map and rose diagram (cyclic romaO,
        ``plotting.strike_colours``).
    strike_bin_width : float
        Class width in degrees for the default colours (0 = continuous).

    Returns
    -------
    fig, ax
    """
    lengths = np.asarray(lengths)
    n = len(lengths)

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5))
    else:
        fig = ax.get_figure()

    counts, bins, patches = ax.hist(lengths, n_bins, edgecolor='k',
                                    color=color)
    ax.set_ylim(0, max(counts) * 1.05)
    ax.set_xlim(0, max(lengths))
    ax.set_xlabel(xlabel)
    ax.set_ylabel('Count')
    ax.grid(True, alpha=0.3)

    # Frequency axis on the right
    ax2 = ax.twinx()
    ax2.set_ylim(0, (max(counts) * 1.05 / n) * 100)
    ax2.set_ylabel('Frequency, %')

    if title is None:
        title = f'Length distribution, n={n}'
    ax.set_title(title)

    return fig, ax


# ---------------------------------------------------------------------------
# Angle histogram (linear scale, 0-180)
# ---------------------------------------------------------------------------

def plot_angle_histogram(angles, ax=None, n_bins=18,
                         xlabel='Strike angle, degrees',
                         title=None, color=None, strike_bin_width=10.0):
    """Plot a histogram of segment angles [0, 180).

    Follows fpqSegmentAngleHist.py.

    Parameters
    ----------
    angles : array-like
        Segment angles in degrees, range [0, 180).
    ax : matplotlib Axes, optional
    n_bins : int
    xlabel : str
    title : str, optional
    color : str

    Returns
    -------
    fig, ax
    """
    angles = np.asarray(angles)
    n = len(angles)

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5))
    else:
        fig = ax.get_figure()

    counts, bins, patches = ax.hist(angles, n_bins, range=(0, 180),
                                    edgecolor='k',
                                    color='C0' if color is None else color)
    if color is None:
        from .strike_colours import strike_colours
        for patch, rgba in zip(patches, strike_colours((bins[:-1] + bins[1:]) / 2.0,
                                                       strike_bin_width)):
            patch.set_facecolor(rgba)
    ax.set_ylim(0, max(counts) * 1.05)
    ax.set_xlim(0, 180)
    ax.set_xlabel(xlabel)
    ax.set_ylabel('Count')
    ax.grid(True, alpha=0.3)

    ax2 = ax.twinx()
    ax2.set_ylim(0, (max(counts) * 1.05 / n) * 100)
    ax2.set_ylabel('Frequency, %')

    if title is None:
        title = f'Angle distribution, n={n}'
    ax.set_title(title)

    return fig, ax


# ---------------------------------------------------------------------------
# Log-log density and cumulative plots
# ---------------------------------------------------------------------------

def plot_length_loglog(lengths, ax=None, n_bins=20, xlabel='Length',
                       title=None, cumulative=False):
    """Log-log plot of length distribution (binned).

    Follows fpqTraceLengthLogLog.py.

    Parameters
    ----------
    lengths : array-like
    ax : matplotlib Axes, optional
    n_bins : int
    xlabel : str
    title : str, optional
    cumulative : bool
        If True, plot complementary cumulative (survival) function.
        If False, plot density (counts per bin).

    Returns
    -------
    fig, ax
    """
    lengths = np.asarray(lengths, dtype=float)
    n = len(lengths)

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5))
    else:
        fig = ax.get_figure()

    if cumulative:
        # Unit-width bins for cumulative
        bin_edges = np.arange(min(lengths), max(lengths) + 2, 1)
        counts, bin_edges = np.histogram(lengths, bins=bin_edges)
        cumsum = np.cumsum(counts)
        survival = max(cumsum) - cumsum

        # Filter out zeros for log scale
        mask = (counts > 0) & (survival > 0)
        ax.loglog(bin_edges[:-1][mask], survival[mask], 'o',
                  markersize=5, markeredgecolor='k', color='C0')
        ylabel = 'Cumulative count'
    else:
        inc = (max(lengths) - min(lengths)) / n_bins
        bin_edges = np.arange(min(lengths), max(lengths) + 2 * inc, inc)
        counts, bin_edges = np.histogram(lengths, bins=bin_edges)

        mask = counts > 0
        ax.loglog(bin_edges[:-1][mask], counts[mask], 'o',
                  markersize=5, markeredgecolor='k', color='C0')
        ylabel = 'Count'

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_xlim(min(lengths) * 0.9, max(lengths) * 1.1)
    ax.grid(True, which='both', alpha=0.3)
    ax.set_axisbelow(True)

    if title is None:
        kind = 'cumulative' if cumulative else 'density'
        title = f'Length {kind} distribution, n={n}'
    ax.set_title(title)

    return fig, ax


# ---------------------------------------------------------------------------
# CCDF with MLE fitted lines (powerlaw package)
# ---------------------------------------------------------------------------

# Line styles for fitted distributions
_DIST_STYLES = {
    'power_law':           {'color': 'darkorange', 'linestyle': '--',
                            'label': 'power law'},
    'lognormal':           {'color': 'black',      'linestyle': ':',
                            'label': 'lognormal'},
    'exponential':         {'color': 'crimson',    'linestyle': '-.',
                            'label': 'exponential'},
    'truncated_power_law': {'color': 'violet',     'linestyle': '--',
                            'label': 'trunc. power law'},
}


def plot_ccdf_with_fits(fit_result, ax=None, distributions=None,
                        xlabel='Length', title=None,
                        show_comparison=True):
    """Plot empirical CCDF with MLE-fitted distribution lines.

    Follows the pattern from FittingData.ipynb cells 8 and 10.
    Optionally annotates the plot with loglikelihood ratio test results
    from the pairwise comparisons (Alstott et al. 2014).

    Parameters
    ----------
    fit_result : dict
        Output from :func:`fracpaqpy.analysis.statistics.fit_distribution`.
    ax : matplotlib Axes, optional
    distributions : list of str, optional
        Which fitted distributions to overlay.  Default: all distributions
        present in *fit_result*.
    xlabel : str
    title : str, optional
    show_comparison : bool
        If True, add a text box with the loglikelihood ratio test results
        and best-fit determination.

    Returns
    -------
    fig, ax
    """
    fit = fit_result['fit']

    # Default: show all distributions that were fitted
    if distributions is None:
        distributions = [d for d in ['power_law', 'lognormal', 'exponential',
                                     'truncated_power_law']
                         if d in fit_result]

    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 6))
    else:
        fig = ax.get_figure()

    # Empirical CCDF
    fit.plot_ccdf(ax=ax, linewidth=2, linestyle='-', color='teal',
                  label='data')

    # Fitted distribution lines
    for dist_name in distributions:
        style = _DIST_STYLES.get(dist_name, {'color': 'grey', 'linestyle': '-',
                                              'label': dist_name})
        dist_obj = getattr(fit, dist_name, None)
        if dist_obj is not None:
            dist_obj.plot_ccdf(ax=ax, **style)

    ax.grid(True, which='both', alpha=0.3)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(r'$p(X \geq x)$')
    ax.legend(loc='lower left')

    # Title
    if title is None:
        xmin = fit_result['xmin']
        alpha = fit_result.get('power_law', {}).get('alpha', None)
        n_tail = fit_result.get('n_tail', '?')
        if alpha is not None:
            sigma = fit_result['power_law']['sigma']
            title = (f'CCDF with MLE fits\n'
                     f'$x_{{min}}$={xmin:.1f}, '
                     f'$\\alpha$={alpha:.2f} $\\pm$ {sigma:.2f}, '
                     f'$n_{{tail}}$={n_tail}')
        else:
            title = f'CCDF with MLE fits ($x_{{min}}$={xmin:.1f})'
    ax.set_title(title)

    # Comparison annotation
    if show_comparison and 'comparisons' in fit_result:
        annotation = _build_comparison_annotation(fit_result)
        ax.text(0.98, 0.98, annotation, transform=ax.transAxes,
                fontsize=7, verticalalignment='top',
                horizontalalignment='right',
                fontfamily='monospace',
                bbox=dict(boxstyle='round,pad=0.4', facecolor='wheat',
                          alpha=0.7))

    return fig, ax


def _build_comparison_annotation(fit_result):
    """Build a concise annotation string from pairwise comparisons."""
    lines = []

    # Short names for display
    _short = {
        'power_law': 'PL',
        'lognormal': 'LN',
        'exponential': 'Exp',
        'truncated_power_law': 'TPL',
    }

    for (da, db), cmp in fit_result['comparisons'].items():
        sa = _short.get(da, da)
        sb = _short.get(db, db)
        R = cmp['R']
        p = cmp['p']
        sig = '*' if cmp['significant'] else ' '
        lines.append(f'{sa:>3s} vs {sb:<3s}: R={R:+.3f} p={p:.3f}{sig}')

    best = fit_result.get('best', None)
    if best:
        lines.append(f'Best: {_short.get(best, best)}')
    else:
        lines.append('Best: indeterminate')

    return '\n'.join(lines)


def plot_pdf_with_fit(fit_result, ax=None, xlabel='Length', title=None):
    """Plot empirical PDF with power-law fit line.

    Follows FittingData.ipynb cell 14.

    Parameters
    ----------
    fit_result : dict
        Output from :func:`fracpaqpy.analysis.statistics.fit_distribution`.
    ax : matplotlib Axes, optional
    xlabel : str
    title : str, optional

    Returns
    -------
    fig, ax
    """
    fit = fit_result['fit']

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5))
    else:
        fig = ax.get_figure()

    fit.plot_pdf(ax=ax, linewidth=2, color='k', label='data')
    fit.power_law.plot_pdf(ax=ax, linestyle='--', color='teal',
                           label='power law fit')

    ax.grid(True, which='both', alpha=0.3)
    ax.set_xlabel(xlabel)
    ax.set_ylabel('$p(x)$')
    ax.legend()

    if title is None:
        title = 'PDF with power-law fit'
    ax.set_title(title)

    return fig, ax


# ---------------------------------------------------------------------------
# xmin diagnostics (Alstott et al. 2014, Multiple Possible Fits)
# ---------------------------------------------------------------------------

def plot_xmin_diagnostics(fit_result, axes=None):
    """Plot D(xmin), alpha(xmin), and sigma/alpha(xmin) diagnostics.

    Helps identify multiple local minima of D across xmin values,
    following Alstott et al. (2014) Figure 5.

    Parameters
    ----------
    fit_result : dict
        Output from :func:`fracpaqpy.analysis.statistics.fit_distribution`.
    axes : array of 3 matplotlib Axes, optional
        If None, a new figure with 3 subplots is created.

    Returns
    -------
    fig, axes
    """
    from ..analysis.statistics import xmin_diagnostics
    diag = xmin_diagnostics(fit_result)

    xmins = diag['xmins']
    Ds = diag['Ds']
    alphas = diag['alphas']
    sigmas = diag['sigmas']

    if axes is None:
        fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    else:
        fig = axes[0].get_figure()

    # D vs xmin
    axes[0].plot(xmins, Ds, '-', color='steelblue', linewidth=0.8)
    axes[0].axvline(fit_result['xmin'], color='red', linestyle='--',
                    linewidth=0.8, label=f'optimal xmin={fit_result["xmin"]:.1f}')
    axes[0].set_xlabel('$x_{min}$')
    axes[0].set_ylabel('KS distance $D$')
    axes[0].set_title('Goodness of fit vs $x_{min}$')
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)

    # alpha vs xmin
    axes[1].plot(xmins, alphas, '-', color='steelblue', linewidth=0.8)
    axes[1].axvline(fit_result['xmin'], color='red', linestyle='--',
                    linewidth=0.8)
    axes[1].set_xlabel('$x_{min}$')
    axes[1].set_ylabel(r'$\alpha$')
    axes[1].set_title(r'Exponent $\alpha$ vs $x_{min}$')
    axes[1].grid(True, alpha=0.3)

    # sigma/alpha vs xmin (relative uncertainty)
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = sigmas / alphas
    axes[2].plot(xmins, rel, '-', color='steelblue', linewidth=0.8)
    axes[2].axvline(fit_result['xmin'], color='red', linestyle='--',
                    linewidth=0.8)
    axes[2].axhline(0.05, color='grey', linestyle=':', linewidth=0.8,
                    label=r'$\sigma/\alpha = 0.05$')
    axes[2].set_xlabel('$x_{min}$')
    axes[2].set_ylabel(r'$\sigma / \alpha$')
    axes[2].set_title(r'Relative uncertainty vs $x_{min}$')
    axes[2].legend(fontsize=8)
    axes[2].grid(True, alpha=0.3)

    fig.tight_layout()
    return fig, axes


# ---------------------------------------------------------------------------
# Angle vs length cross-plot
# ---------------------------------------------------------------------------

def plot_angle_length_crossplot(
    angles,
    lengths,
    ax=None,
    marker='o',
    markersize=5,
    color='C0',
    edgecolor='k',
    title=None,
):
    """Scatter plot of segment angle vs segment length.

    Follows the pattern from fpqSegmentAngleLengthCrossPlot.py.

    Parameters
    ----------
    angles : array-like
        Segment strike angles in degrees [0, 180).
    lengths : array-like
        Segment lengths.
    ax : matplotlib Axes, optional
    marker, markersize, color, edgecolor : str / float
        Marker appearance.
    title : str, optional

    Returns
    -------
    matplotlib.Axes
    """
    angles = np.asarray(angles)
    lengths = np.asarray(lengths)

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 6))

    ax.plot(
        angles, lengths, marker,
        markersize=markersize,
        color=color,
        markeredgecolor=edgecolor,
        markeredgewidth=0.5,
        linestyle='none',
    )
    ax.set_xlabel('Segment angle [\u00b0]')
    ax.set_ylabel('Segment length')
    ax.set_xlim(-5, 185)
    ax.set_ylim(0, lengths.max() * 1.05 if len(lengths) > 0 else 1)

    if title is None:
        title = f'Segment angles vs lengths, n={len(angles)}'
    ax.set_title(title)

    return ax
