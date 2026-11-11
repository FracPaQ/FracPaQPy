"""
topology_plots.py — Plotting routines for fracture network topology analysis.

Replicates the key figures of Andresen et al. (2013)
  Front. Physics 1:7. doi: 10.3389/fphy.2013.00007

Figure equivalents
------------------
Fig 1A  plot_fracture_traces()          — original trace map
Fig 1B  plot_dual_graph_geographic()    — dual graph, nodes at centroids
        plot_dual_graph_abstract()      — dual graph, spring layout
Fig 4   plot_degree_ccdf()              — degree CCDF on log-log + power-law fit
Fig 5   plot_degree_correlation_heatmap() — C(k1,k2) heatmap
Table 1 export_summary_csv()            — CSV with all topology metrics
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import networkx as nx

# Colour palette for up to two fracture sets
_SET_COLOURS = ['#1565C0', '#BF360C']   # blue, deep-orange
_SET_COLOURS_LIGHT = ['#90CAF9', '#FFCCBC']

# Edge colours in dual graph: X = red, Y = green
_EDGE_X_COLOUR = '#E53935'
_EDGE_Y_COLOUR = '#43A047'


# ── Figure 1A — fracture trace map ────────────────────────────────────────────

def plot_fracture_traces(
    network_dict: dict,
    ax=None,
    linewidth: float = 0.7,
    alpha: float = 0.75,
    title: str = 'Fracture traces',
) -> tuple:
    """
    Plot fracture traces coloured by set (Fig 1A equivalent).

    Parameters
    ----------
    network_dict : dict  {set_label: FractureNetwork}
    ax           : matplotlib Axes (created if None)
    linewidth    : line width
    alpha        : line opacity
    title        : plot title

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 8))
    else:
        fig = ax.get_figure()

    for i, (label, network) in enumerate(network_dict.items()):
        col = _SET_COLOURS[i % len(_SET_COLOURS)]
        first = True
        for trace in network.traces:
            ax.plot(
                trace.nodes[:, 0], trace.nodes[:, 1],
                color=col, linewidth=linewidth, alpha=alpha,
                label=label if first else '',
            )
            first = False

    ax.invert_yaxis()
    ax.set_title(title, fontsize=13)
    ax.set_xlabel('X (map units)', fontsize=11)
    ax.set_ylabel('Y (map units)', fontsize=11)
    if len(network_dict) > 1:
        ax.legend(fontsize=10, loc='upper right')
    ax.set_aspect('equal')

    return fig, ax


# ── Figure 1B — dual graph (geographic) ──────────────────────────────────────

def plot_dual_graph_geographic(
    G: nx.Graph,
    network_dict: dict,
    set_membership: dict,
    ax=None,
    node_scale: float = 60.0,
    edge_alpha: float = 0.35,
    show_traces: bool = True,
    title: str = 'Dual graph (geographic layout)',
) -> tuple:
    """
    Dual graph with nodes positioned at their trace centroids (Fig 1B style).

    Node size scales with degree.  Nodes are coloured by set membership when
    two sets are present.  Edges are red (X-crossing) or green (Y-abutment).

    Parameters
    ----------
    G              : dual graph from build_combined_dual_graph()
    network_dict   : dict {set_label: FractureNetwork} (for trace positions)
    set_membership : dict {trace_id → set_label}
    ax             : matplotlib Axes
    node_scale     : node-size multiplier (size = degree * node_scale)
    edge_alpha     : edge transparency
    show_traces    : if True, draw traces as light grey background
    title          : plot title

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 8))
    else:
        fig = ax.get_figure()

    set_labels = sorted(set(set_membership.values()))
    multi_set = len(set_labels) > 1
    colour_map = {sl: _SET_COLOURS[i % len(_SET_COLOURS)]
                  for i, sl in enumerate(set_labels)}

    # Build centroid position dict from all networks
    trace_map: dict[int, object] = {}
    for network in network_dict.values():
        for trace in network.traces:
            trace_map[trace.trace_id] = trace

    pos: dict = {}
    for node in G.nodes():
        if node in trace_map:
            c = trace_map[node].centroid
            pos[node] = (float(c[0]), float(c[1]))
        else:
            pos[node] = (0.0, 0.0)

    # Background traces
    if show_traces:
        for i, (label, network) in enumerate(network_dict.items()):
            col = _SET_COLOURS_LIGHT[i % len(_SET_COLOURS_LIGHT)]
            for trace in network.traces:
                ax.plot(trace.nodes[:, 0], trace.nodes[:, 1],
                        color=col, linewidth=0.4, zorder=1)

    # Edges
    edge_cols = [
        _EDGE_X_COLOUR if d.get('connection_type', 'Y') == 'X' else _EDGE_Y_COLOUR
        for _, _, d in G.edges(data=True)
    ]
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=edge_alpha,
                           edge_color=edge_cols, width=1.2)

    # Nodes
    degrees = dict(G.degree())
    node_sizes = [max(8.0, degrees.get(n, 0) * node_scale) for n in G.nodes()]
    node_cols = [
        colour_map.get(G.nodes[n].get('set_id', set_labels[0]), '#888888')
        for n in G.nodes()
    ] if multi_set else _SET_COLOURS[0]
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=node_sizes,
                           node_color=node_cols, alpha=0.85)

    # Legend
    if multi_set:
        from matplotlib.lines import Line2D
        handles = [
            Line2D([0], [0], marker='o', color='w', markerfacecolor=colour_map[sl],
                   markersize=8, label=sl)
            for sl in set_labels
        ]
        handles += [
            Line2D([0], [0], color=_EDGE_X_COLOUR, linewidth=1.5, label='X link'),
            Line2D([0], [0], color=_EDGE_Y_COLOUR, linewidth=1.5, label='Y link'),
        ]
        ax.legend(handles=handles, fontsize=9, loc='upper right')

    ax.invert_yaxis()
    ax.set_title(title, fontsize=13)
    ax.set_xlabel('X (map units)', fontsize=11)
    ax.set_ylabel('Y (map units)', fontsize=11)

    return fig, ax


# ── Figure 1B — dual graph (spring layout) ───────────────────────────────────

def plot_dual_graph_abstract(
    G: nx.Graph,
    set_membership: dict,
    ax=None,
    seed: int = 42,
    node_scale: float = 40.0,
    edge_alpha: float = 0.4,
    title: str = 'Dual graph (spring layout)',
) -> tuple:
    """
    Dual graph with force-directed spring layout (abstract topology view).

    Parameters
    ----------
    G              : dual graph
    set_membership : dict {trace_id → set_label}
    ax             : matplotlib Axes
    seed           : spring layout random seed
    node_scale     : node-size multiplier
    edge_alpha     : edge transparency
    title          : plot title

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 8))
    else:
        fig = ax.get_figure()

    set_labels = sorted(set(set_membership.values()))
    multi_set = len(set_labels) > 1
    colour_map = {sl: _SET_COLOURS[i % len(_SET_COLOURS)]
                  for i, sl in enumerate(set_labels)}

    pos = nx.spring_layout(G, seed=seed)
    degrees = dict(G.degree())
    node_sizes = [max(8.0, degrees.get(n, 0) * node_scale) for n in G.nodes()]
    node_cols = [
        colour_map.get(G.nodes[n].get('set_id', set_labels[0]), '#888888')
        for n in G.nodes()
    ] if multi_set else _SET_COLOURS[0]

    edge_cols = [
        _EDGE_X_COLOUR if d.get('connection_type', 'Y') == 'X' else _EDGE_Y_COLOUR
        for _, _, d in G.edges(data=True)
    ]
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=edge_alpha,
                           edge_color=edge_cols, width=1.0)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=node_sizes,
                           node_color=node_cols, alpha=0.85)

    if multi_set:
        from matplotlib.lines import Line2D
        handles = [
            Line2D([0], [0], marker='o', color='w', markerfacecolor=colour_map[sl],
                   markersize=8, label=sl)
            for sl in set_labels
        ]
        ax.legend(handles=handles, fontsize=9, loc='upper right')

    ax.set_title(title, fontsize=13)
    ax.axis('off')

    return fig, ax


# ── Figure 4 — degree CCDF ────────────────────────────────────────────────────

def plot_degree_ccdf(
    G: nx.Graph,
    set_membership: dict | None = None,
    ax=None,
    fit_result=None,
    title: str = 'Degree distribution (CCDF)',
) -> tuple:
    """
    Complementary CDF of the degree distribution on log-log axes (Fig 4).

    When ``set_membership`` contains two or more distinct labels, one CCDF
    line is drawn per set plus a combined line.  A power-law fit overlay is
    added if ``fit_result`` is provided.

    Parameters
    ----------
    G              : dual graph
    set_membership : dict {trace_id → set_label} (None = single set)
    ax             : matplotlib Axes
    fit_result     : powerlaw.Fit object from fit_degree_distribution()
    title          : plot title

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5))
    else:
        fig = ax.get_figure()

    degrees_dict = dict(G.degree())

    def _ccdf(deg_vals: list[int], col: str, lbl: str) -> None:
        arr = np.array(sorted(d for d in deg_vals if d > 0))
        if arr.size == 0:
            return
        unique_k, counts = np.unique(arr, return_counts=True)
        cum = np.cumsum(counts)
        ccdf = 1.0 - cum / arr.size
        # prepend the first k with P(>k) = 1 for visual clarity
        k_plot = np.concatenate([[unique_k[0]], unique_k])
        c_plot = np.concatenate([[1.0], ccdf])
        ax.loglog(k_plot, c_plot, 'o-', markersize=4, linewidth=1.2,
                  color=col, label=lbl, alpha=0.8)

    set_labels = (
        sorted(set(set_membership.values()))
        if set_membership else []
    )
    multi_set = len(set_labels) > 1

    if multi_set:
        palette = ['#1565C0', '#BF360C', '#2E7D32', '#6A1B9A']
        for i, sl in enumerate(set_labels):
            nodes_in_set = [n for n, sid in set_membership.items()
                            if sid == sl and n in degrees_dict]
            _ccdf([degrees_dict[n] for n in nodes_in_set],
                  palette[i % len(palette)], sl)
        # Combined
        _ccdf(list(degrees_dict.values()), 'k', 'Combined')
    else:
        label = set_labels[0] if set_labels else 'Network'
        _ccdf(list(degrees_dict.values()), _SET_COLOURS[0], label)

    # Power-law fit overlay (fitted on combined degrees)
    if fit_result is not None:
        alpha_k = fit_result.power_law.alpha
        x_min = fit_result.xmin
        all_deg = np.array([d for d in degrees_dict.values() if d > 0])
        p_xmin = np.mean(all_deg >= x_min)
        k_fit = np.linspace(x_min, max(all_deg), 200)
        ccdf_fit = p_xmin * (k_fit / x_min) ** (1.0 - alpha_k)
        ax.loglog(k_fit, ccdf_fit, '--', color='red', linewidth=1.8,
                  label=fr'Power law $\alpha_k = {alpha_k:.2f}$')

    ax.set_xlabel('Degree  $k$', fontsize=12)
    ax.set_ylabel('$P(>k)$', fontsize=12)
    ax.set_title(title, fontsize=13)
    ax.legend(fontsize=10)
    ax.grid(True, which='both', linestyle=':', alpha=0.4)

    return fig, ax


# ── Figure 5 — degree correlation heatmap ────────────────────────────────────

def plot_degree_correlation_heatmap(
    C_matrix: np.ndarray,
    k_values: list[int],
    ax=None,
    vmin: float = 0.0,
    vmax: float | None = None,
    cmap: str = 'RdBu_r',
    title: str = 'Degree correlation  $C(k_1, k_2)$',
) -> tuple:
    """
    Heatmap of the Maslov-Sneppen degree correlation matrix (Fig 5).

    Blue  (C > 1): over-represented connections → assortative tendency.
    Red   (C < 1): under-represented          → disassortative tendency.
    White (C = 1): no correlation (colourmap centred here).
    Grey  (NaN)  : never observed in rewired networks.

    Parameters
    ----------
    C_matrix : full (k_max+1, k_max+1) array from degree_correlation_matrix()
    k_values : non-zero degree values (used as axis tick labels)
    ax       : matplotlib Axes
    vmin     : lower colorbar bound (default 0)
    vmax     : upper colorbar bound (default: 95th pct of finite values, ≥ 2)
    cmap     : diverging colourmap
    title    : plot title

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5))
    else:
        fig = ax.get_figure()

    if not k_values:
        ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                transform=ax.transAxes, fontsize=12)
        return fig, ax

    # Sub-matrix restricted to observed degree values
    idx = np.array(k_values, dtype=int)
    sub = C_matrix[np.ix_(idx, idx)]

    if vmax is None:
        finite = sub[np.isfinite(sub)]
        vmax = float(np.nanpercentile(finite, 95)) if finite.size > 0 else 2.0
        vmax = max(vmax, 2.0)

    masked = np.ma.array(sub, mask=np.isnan(sub))
    cmap_obj = plt.colormaps[cmap].copy()
    cmap_obj.set_bad('lightgrey')
    norm = mcolors.TwoSlopeNorm(vcenter=1.0, vmin=vmin, vmax=vmax)

    im = ax.imshow(masked, cmap=cmap_obj, norm=norm,
                   origin='lower', aspect='auto')

    # Axis ticks — show at most ~10 labels
    n = len(k_values)
    step = max(1, n // 10)
    ticks = list(range(0, n, step))
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(k_values[i]) for i in ticks], fontsize=8)
    ax.set_yticks(ticks)
    ax.set_yticklabels([str(k_values[i]) for i in ticks], fontsize=8)

    ax.set_xlabel('$k_1$', fontsize=12)
    ax.set_ylabel('$k_2$', fontsize=12)
    ax.set_title(title, fontsize=13)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label('$C(k_1, k_2)$', fontsize=10)
    cbar.ax.axhline(y=1.0, color='k', linewidth=0.8, linestyle='--')

    return fig, ax


# ── Table 1 — CSV export ──────────────────────────────────────────────────────

def export_summary_csv(results_dict: dict, filepath: str | Path) -> None:
    """
    Export topology summary metrics to CSV (Table 1 equivalent).

    Columns: set_label, n_nodes, n_edges, k_max, k_mean,
             C, C_RW, C_RA, E, E_RW, E_RA, assortativity,
             n_components, largest_component, small_world

    Parameters
    ----------
    results_dict : dict  {set_label: metrics_dict from topology_summary()}
    filepath     : output path (.csv)
    """
    fields = [
        'set_label', 'n_nodes', 'n_edges', 'k_max', 'k_mean',
        'C', 'C_RW', 'C_RA', 'E', 'E_RW', 'E_RA',
        'assortativity', 'n_components', 'largest_component', 'small_world',
    ]
    with open(filepath, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for label, metrics in results_dict.items():
            row: dict = {'set_label': label}
            for k in fields[1:]:
                row[k] = metrics.get(k, '')
            writer.writerow(row)
