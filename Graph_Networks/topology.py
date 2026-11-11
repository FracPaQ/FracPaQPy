"""
topology.py — Dual-graph topology analysis for fracture networks.

Implements the analysis framework of Andresen et al. (2013)
  Front. Physics 1:7. doi: 10.3389/fphy.2013.00007

The central idea: each fracture trace → graph node; each crossing → graph edge.
The resulting "equivalent network" is characterised by degree distribution,
clustering, efficiency, and degree correlations.

Functions
---------
fit_degree_distribution(G)
    MLE power-law fit of the degree distribution (discrete).

degree_correlation_matrix(G, n_rewire, seed)
    Maslov & Sneppen (2002) C(k1,k2) = P(k1,k2) / P_R(k1,k2).

topology_summary(G, n_rewire, n_random, seed)
    Full Table-1 metrics: C, C_RW, C_RA, E, E_RW, E_RA, assortativity, …

merge_networks(network_dict)
    Combine two FractureNetworks into one with globally unique trace_ids.

build_combined_dual_graph(network_dict, snap_radius)
    Build a dual graph from one or two fracture sets; tags nodes with set_id.
"""

from __future__ import annotations

import copy

import numpy as np
import networkx as nx


# ── degree distribution ───────────────────────────────────────────────────────

def fit_degree_distribution(G: nx.Graph):
    """
    Fit a power law to the non-zero degree distribution using MLE.

    Wraps the ``powerlaw`` package (Alstott et al. 2014, PLOS ONE),
    discrete mode.  Isolated nodes (k=0) are excluded before fitting.

    Returns
    -------
    powerlaw.Fit object, or None if fewer than 3 non-zero-degree nodes exist.
    """
    import powerlaw  # type: ignore

    degrees = [d for _, d in G.degree() if d > 0]
    if len(degrees) < 3:
        return None
    return powerlaw.Fit(degrees, discrete=True, verbose=False)


# ── degree correlation matrix ─────────────────────────────────────────────────

def degree_correlation_matrix(
    G: nx.Graph,
    n_rewire: int = 1000,
    seed: int = 42,
) -> tuple[np.ndarray, list[int]]:
    """
    Maslov & Sneppen (2002) degree correlation matrix.

    C(k1, k2) = P(k1, k2) / P_R(k1, k2)

    where P(k1, k2) is the probability that a randomly chosen directed edge
    stub connects a node of degree k1 to one of degree k2 (matrix is
    symmetric), and P_R is the same quantity averaged over ``n_rewire``
    degree-preserving rewirings of G.

    Interpretation
    --------------
    C > 1  over-representation  → assortative tendency at those (k1, k2)
    C < 1  under-representation → disassortative tendency
    C = NaN denominator is zero in all rewired realisations (rare cell)

    Parameters
    ----------
    G        : undirected NetworkX graph
    n_rewire : number of rewired realisations for P_R (default 1000)
    seed     : random seed for reproducibility

    Returns
    -------
    C_matrix : np.ndarray, shape (k_max+1, k_max+1), NaN where P_R = 0
    k_values : sorted list of unique non-zero degree values present in G
    """
    rng = np.random.default_rng(seed)
    deg_dict = dict(G.degree())
    k_max = max(deg_dict.values()) if deg_dict else 0

    if k_max == 0 or G.number_of_edges() == 0:
        return np.full((1, 1), np.nan), []

    def _pair_counts(H: nx.Graph) -> np.ndarray:
        counts = np.zeros((k_max + 1, k_max + 1))
        d = dict(H.degree())
        for u, v in H.edges():
            ku, kv = d.get(u, 0), d.get(v, 0)
            if ku <= k_max and kv <= k_max:
                counts[ku, kv] += 1
                counts[kv, ku] += 1
        return counts

    # Original network
    P_counts = _pair_counts(G)
    total = P_counts.sum()
    P = P_counts / total if total > 0 else P_counts

    # Rewired null model (degree-preserving)
    P_R = np.zeros((k_max + 1, k_max + 1))
    n_swaps = max(G.number_of_edges(), 1)
    for _ in range(n_rewire):
        G_rw = G.copy()
        try:
            nx.double_edge_swap(
                G_rw,
                nswap=n_swaps,
                max_tries=n_swaps * 20,
                seed=int(rng.integers(1_000_000_000)),
            )
        except nx.NetworkXError:
            pass  # graph too sparse for a swap — use the copy as-is
        rw_counts = _pair_counts(G_rw)
        rw_total = rw_counts.sum()
        if rw_total > 0:
            P_R += rw_counts / rw_total
    P_R /= n_rewire

    with np.errstate(divide='ignore', invalid='ignore'):
        C_matrix = np.where(P_R > 0, P / P_R, np.nan)

    k_values = sorted({d for d in deg_dict.values() if d > 0})
    return C_matrix, k_values


# ── topology summary ──────────────────────────────────────────────────────────

def topology_summary(
    G: nx.Graph,
    n_rewire: int = 1000,
    n_random: int = 1000,
    seed: int = 42,
) -> dict:
    """
    Compute all Andresen (2013) Table-1 metrics for a dual graph.

    Metrics
    -------
    n_nodes, n_edges          basic size
    k_max, k_mean             degree statistics
    C, C_RW, C_RA             clustering (original / rewired / random)
    E, E_RW, E_RA             global efficiency (Boccaletti et al. 2006)
    assortativity             degree assortativity coefficient (Newman 2002)
    n_components              number of connected components
    largest_component         size of the largest connected component
    small_world               bool — C >> C_RW and E of same order as E_RW

    Characteristic path length L is omitted: disconnected graphs make L
    ill-defined (dij = ∞ for unreachable pairs); E handles this gracefully
    via 1/∞ → 0 and is the preferred measure (Andresen 2013, §3).

    Parameters
    ----------
    G        : NetworkX undirected graph
    n_rewire : rewired realisations for null-model C_RW / E_RW (default 1000)
    n_random : Erdős-Rényi realisations for C_RA / E_RA (default 1000)
    seed     : random seed
    """
    rng = np.random.default_rng(seed)
    n = G.number_of_nodes()
    m = G.number_of_edges()

    if n == 0:
        return {'n_nodes': 0, 'n_edges': 0}

    degrees = [d for _, d in G.degree()]
    k_max = max(degrees) if degrees else 0
    k_mean = float(np.mean(degrees))

    C = nx.average_clustering(G)
    E = nx.global_efficiency(G)

    try:
        r = nx.degree_assortativity_coefficient(G)
    except Exception:
        r = float('nan')

    n_components = nx.number_connected_components(G)
    largest = max((len(c) for c in nx.connected_components(G)), default=0)

    # Rewired null model
    n_swaps = max(m, 1)
    C_rw_vals: list[float] = []
    E_rw_vals: list[float] = []
    for _ in range(n_rewire):
        G_rw = G.copy()
        try:
            nx.double_edge_swap(
                G_rw,
                nswap=n_swaps,
                max_tries=n_swaps * 20,
                seed=int(rng.integers(1_000_000_000)),
            )
        except nx.NetworkXError:
            pass
        C_rw_vals.append(nx.average_clustering(G_rw))
        E_rw_vals.append(nx.global_efficiency(G_rw))

    # Random (Erdős-Rényi) null model
    C_ra_vals: list[float] = []
    E_ra_vals: list[float] = []
    for _ in range(n_random):
        G_ra = nx.gnm_random_graph(n, m, seed=int(rng.integers(1_000_000_000)))
        C_ra_vals.append(nx.average_clustering(G_ra))
        E_ra_vals.append(nx.global_efficiency(G_ra))

    C_rw = float(np.mean(C_rw_vals))
    E_rw = float(np.mean(E_rw_vals))
    C_ra = float(np.mean(C_ra_vals))
    E_ra = float(np.mean(E_ra_vals))

    # Small-world criterion (Andresen 2013): C >> C_RW and E ≈ E_RW
    small_world = bool(C > 2.0 * C_rw and E > 0.5 * E_rw)

    def _r(x: float, n: int = 4) -> float:
        return round(x, n) if np.isfinite(x) else float('nan')

    return {
        'n_nodes': n,
        'n_edges': m,
        'k_max': k_max,
        'k_mean': _r(k_mean, 3),
        'C': _r(C, 4),
        'C_RW': _r(C_rw, 5),
        'C_RA': _r(C_ra, 5),
        'E': _r(E, 4),
        'E_RW': _r(E_rw, 4),
        'E_RA': _r(E_ra, 4),
        'assortativity': _r(r, 4),
        'n_components': n_components,
        'largest_component': largest,
        'small_world': small_world,
    }


# ── multi-set support ─────────────────────────────────────────────────────────

def merge_networks(network_dict: dict) -> tuple:
    """
    Merge multiple FractureNetworks into one with globally unique trace_ids.

    Each network's trace_ids are offset so they do not collide.  The merged
    network uses the domain_bounds of the first network (the sets are assumed
    to share the same mapped area).

    Parameters
    ----------
    network_dict : dict  {set_label: FractureNetwork}

    Returns
    -------
    combined     : FractureNetwork  (all traces, globally unique trace_ids)
    set_membership : dict  {trace_id (int) → set_label (str)}
    """
    from fracpaqpy.core.data_model import FractureNetwork  # type: ignore

    all_traces = []
    set_membership: dict[int, str] = {}
    offset = 0

    for set_label, network in network_dict.items():
        for trace in network.traces:
            t = copy.deepcopy(trace)
            new_id = trace.trace_id + offset
            t.trace_id = new_id
            for seg in t.segments:
                seg.trace_id = new_id
            all_traces.append(t)
            set_membership[new_id] = set_label
        offset += len(network.traces)

    first = next(iter(network_dict.values()))
    combined = FractureNetwork(
        traces=all_traces,
        domain_area=first.domain_area,
        domain_bounds=first.domain_bounds,
    )
    return combined, set_membership


def build_combined_dual_graph(
    network_dict: dict,
    snap_radius: float = 1.0,
) -> tuple[nx.Graph, dict]:
    """
    Build a dual graph from one or two fracture sets.

    Each fracture trace becomes a node; crossings (X) and abutments (Y) become
    edges.  Node attribute ``'set_id'`` records which input network the trace
    came from, enabling per-set colouring and sub-graph analysis.

    When two sets are provided, cross-set intersections are detected: a joint
    from set B that crosses a fault from set A produces an edge in the combined
    graph.

    Parameters
    ----------
    network_dict : dict  {set_label: FractureNetwork}
    snap_radius  : Y-node snap radius in map units (default 1.0)

    Returns
    -------
    G              : nx.Graph — combined dual graph with node attr ``'set_id'``
    set_membership : dict  {trace_id → set_label}
    """
    from fracpaqpy.analysis.network import build_dual_graph  # type: ignore

    if len(network_dict) == 1:
        set_label = next(iter(network_dict))
        network = next(iter(network_dict.values()))
        G = build_dual_graph(network, snap_radius=snap_radius)
        for node in G.nodes():
            G.nodes[node]['set_id'] = set_label
        set_membership = {t.trace_id: set_label for t in network.traces}
        return G, set_membership

    # Two (or more) sets: merge first so cross-set intersections are detected
    combined, set_membership = merge_networks(network_dict)
    G = build_dual_graph(combined, snap_radius=snap_radius)
    for node in G.nodes():
        G.nodes[node]['set_id'] = set_membership.get(node, 'unknown')
    return G, set_membership
