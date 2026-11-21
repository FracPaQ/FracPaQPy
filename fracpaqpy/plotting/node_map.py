"""
Node and graph maps for fracture networks.

Node map (FracPaQ convention):
  - Traces: black lines
  - I-nodes: blue filled circles
  - Y-nodes: green filled circles
  - X-nodes: red filled circles

Primal graph: topological graph overlaid on trace map.
Dual graph:   Andresen et al. (2013) equivalent network.
"""

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

from ..core.data_model import FractureNetwork
from ._orient import orient_y_axis


def plot_node_map(network, ax=None, marker_size=4, title_extra='',
                  show_counts=True):
    """Plot traces with I/Y/X nodes overlaid.

    Parameters
    ----------
    network : FractureNetwork
        Must have nodes_I, nodes_Y, nodes_X populated
        (run ``classify_nodes`` first).
    ax : matplotlib Axes, optional
        If None, a new figure is created.
    marker_size : float
        Marker size for node circles.
    title_extra : str
        Extra text appended to figure title.
    show_counts : bool
        If True, show node counts in title.

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(10, 10))
    else:
        fig = ax.get_figure()

    # Draw traces in black
    for trace in network.traces:
        ax.plot(trace.nodes[:, 0], trace.nodes[:, 1],
                '-k', linewidth=0.5)

    # Plot nodes
    handles = []

    if network.nodes_I:
        xi, yi = zip(*network.nodes_I)
        h = ax.plot(xi, yi, 'o', color='blue', markerfacecolor='blue',
                    markersize=marker_size, label='I', zorder=3)
        handles.append(h[0])

    if network.nodes_X:
        xx, yx = zip(*network.nodes_X)
        h = ax.plot(xx, yx, 'o', color='red', markerfacecolor='red',
                    markersize=marker_size, label='X', zorder=4)
        handles.append(h[0])

    if network.nodes_Y:
        xy, yy = zip(*network.nodes_Y)
        h = ax.plot(xy, yy, 'o', color='green', markerfacecolor='green',
                    markersize=marker_size, label='Y', zorder=4)
        handles.append(h[0])

    censored = getattr(network, 'nodes_censored', [])
    if censored:
        # I-nodes removed by boundary censoring: not counted, shown in grey
        xc, yc = zip(*censored)
        h = ax.plot(xc, yc, 'x', color='0.45', markersize=marker_size * 1.6,
                    markeredgewidth=1.2, label=f'censored ({len(censored)})',
                    zorder=3)
        handles.append(h[0])

    ax.set_aspect('equal')
    ax.grid(True, alpha=0.3)
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    orient_y_axis(ax, network)

    if handles:
        # Outside the map, top right, so it never hides traces, nodes or
        # tick labels.  Kept in saved files by constrained layout (GUI) or
        # bbox_inches="tight" (run_fracpaqpy.py, notebook).
        ax.legend(handles=handles, loc='upper left', bbox_to_anchor=(1.02, 1.0),
                  borderaxespad=0.0, frameon=True, title='Nodes')

    if show_counts:
        nI = len(network.nodes_I)
        nY = len(network.nodes_Y)
        nX = len(network.nodes_X)
        title = f'Connectivity node types\n$n_I$={nI}, $n_Y$={nY}, $n_X$={nX}'
    else:
        title = 'Connectivity node types'

    if title_extra:
        title += f'\n{title_extra}'

    ax.set_title(title)

    return fig, ax


# ---------------------------------------------------------------------------
# Primal graph map
# ---------------------------------------------------------------------------

def plot_primal_graph(network, ax=None, edge_color='steelblue',
                      edge_alpha=0.6, node_size=20):
    """Plot the primal (topological) graph overlaid on the trace map.

    Graph edges are drawn between I/Y/X node locations.  Traces are
    shown as thin grey lines in the background for reference.

    Parameters
    ----------
    network : FractureNetwork
        Must have ``graph`` populated (run ``build_graph`` first).
    ax : matplotlib Axes, optional
    edge_color : str
    edge_alpha : float
    node_size : float

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(10, 10))
    else:
        fig = ax.get_figure()

    G = network.graph
    if G is None:
        raise ValueError('Run build_graph(network) first')

    # Background traces
    for trace in network.traces:
        ax.plot(trace.nodes[:, 0], trace.nodes[:, 1],
                '-', color='lightgrey', linewidth=0.5, zorder=1)

    # Node positions are the (x, y) tuples used as node keys
    pos = {node: node for node in G.nodes()}

    # Colour by type
    node_colors = []
    for node, data in G.nodes(data=True):
        t = data.get('type', '?')
        if t == 'I':
            node_colors.append('blue')
        elif t == 'Y':
            node_colors.append('green')
        elif t == 'X':
            node_colors.append('red')
        else:
            node_colors.append('grey')

    nx.draw_networkx_edges(G, pos, ax=ax, edge_color=edge_color,
                           alpha=edge_alpha, width=0.8)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors,
                           node_size=node_size, edgecolors='k',
                           linewidths=0.3)

    ax.set_aspect('equal')
    orient_y_axis(ax, network)
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_title(f'Primal graph\n'
                 f'{G.number_of_nodes()} nodes, '
                 f'{G.number_of_edges()} edges')
    ax.grid(True, alpha=0.2)

    return fig, ax


# ---------------------------------------------------------------------------
# Dual graph maps
# ---------------------------------------------------------------------------

def plot_dual_graph_map(network, G_dual, ax=None, node_scale=30,
                        edge_alpha=0.4):
    """Plot the dual graph overlaid on the trace map (geographic layout).

    Nodes are positioned at trace centroids.  Node size is proportional
    to degree.  Edge colour indicates connection type (red = X, green = Y).

    Parameters
    ----------
    network : FractureNetwork
    G_dual : nx.Graph
        Dual graph from ``build_dual_graph``.
    ax : matplotlib Axes, optional
    node_scale : float
        Base size multiplier for nodes.
    edge_alpha : float

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(10, 10))
    else:
        fig = ax.get_figure()

    # Background traces
    for trace in network.traces:
        ax.plot(trace.nodes[:, 0], trace.nodes[:, 1],
                '-', color='lightgrey', linewidth=0.5, zorder=1)

    # Node positions = trace centroids
    pos = {}
    for node, data in G_dual.nodes(data=True):
        pos[node] = (data['centroid_x'], data['centroid_y'])

    # Node sizes proportional to degree
    degrees = dict(G_dual.degree())
    sizes = [max(node_scale * (degrees[n] + 1), node_scale) for n in G_dual.nodes()]

    # Edge colours by connection type
    edge_colors = []
    for u, v, data in G_dual.edges(data=True):
        ct = data.get('connection_type', 'Y')
        edge_colors.append('red' if ct == 'X' else 'green')

    nx.draw_networkx_edges(G_dual, pos, ax=ax, edge_color=edge_colors,
                           alpha=edge_alpha, width=0.8)
    nx.draw_networkx_nodes(G_dual, pos, ax=ax, node_color='steelblue',
                           node_size=sizes, alpha=0.7, edgecolors='k',
                           linewidths=0.3)

    ax.set_aspect('equal')
    orient_y_axis(ax, network)
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_title(f'Dual graph (geographic layout)\n'
                 f'{G_dual.number_of_nodes()} nodes, '
                 f'{G_dual.number_of_edges()} edges')
    ax.grid(True, alpha=0.2)

    return fig, ax


def plot_dual_graph_abstract(G_dual, ax=None, node_scale=50, seed=42):
    """Plot the dual graph using a force-directed (spring) layout.

    This is the abstract network view as in Andresen et al. (2013)
    Figure 1B.  Node size is proportional to degree.

    Parameters
    ----------
    G_dual : nx.Graph
    ax : matplotlib Axes, optional
    node_scale : float
    seed : int
        Random seed for layout reproducibility.

    Returns
    -------
    fig, ax
    """
    if ax is None:
        fig, ax = plt.subplots(1, 1, figsize=(10, 10))
    else:
        fig = ax.get_figure()

    if G_dual.number_of_nodes() == 0:
        ax.set_title('Dual graph (empty)')
        return fig, ax

    pos = nx.spring_layout(G_dual, seed=seed, k=1.5/np.sqrt(G_dual.number_of_nodes()))

    degrees = dict(G_dual.degree())
    sizes = [max(node_scale * (degrees[n] + 1), node_scale) for n in G_dual.nodes()]

    # Edge colours
    edge_colors = []
    for u, v, data in G_dual.edges(data=True):
        ct = data.get('connection_type', 'Y')
        edge_colors.append('red' if ct == 'X' else 'green')

    nx.draw_networkx_edges(G_dual, pos, ax=ax, edge_color=edge_colors,
                           alpha=0.3, width=0.5)
    nx.draw_networkx_nodes(G_dual, pos, ax=ax, node_color='steelblue',
                           node_size=sizes, alpha=0.7, edgecolors='k',
                           linewidths=0.3)

    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title(f'Dual graph (spring layout)\n'
                 f'{G_dual.number_of_nodes()} nodes, '
                 f'{G_dual.number_of_edges()} edges')

    return fig, ax
