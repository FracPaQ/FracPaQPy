"""
Network topology: I/Y/X node classification for fracture networks.

Algorithm (I/Y/X node classification):
1. Detect all segment-segment intersections between different traces.
   Interior-to-interior crossings become X-nodes.
2. For each trace endpoint, compute distance to all other traces.
   If within snap_radius of another trace → Y-node.
3. Remaining endpoints → I-nodes.
4. Overshoots: a trace that crosses another and ends just beyond it, within
   snap_radius, is an abutment traced slightly too long.  Its crossing is
   not an X-node; the end is the Y-node, as for an undershoot (FracPaQ 2.8
   User Guide, Figs 26-27).

Intersection math follows lineSegmentIntersect.m (Erdem 2010).
Point-to-segment distance follows distancePointEdge.m (Legland 2004).
"""

import numpy as np
import networkx as nx

from ..core.data_model import FractureNetwork


# ---------------------------------------------------------------------------
# NODE CLASSIFICATION
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Scale-safe comparisons (2026-11-21)
# ---------------------------------------------------------------------------
# Data digitised on a pixel grid often has endpoints exactly 1, 2, ... pixels
# from another trace.  Multiplying by a scale (e.g. 0.01) rounds those
# distances by an ulp either way, so a plain ``d <= snap_radius`` gave
# different node counts at different scales (Tile1_No_BG.svg: 18 endpoints).
# Distances equal to the snap radius up to this relative tolerance are treated
# as equal, whatever the scale.
_REL_TOL = 1e-9


def _within_snap(dist, snap_radius):
    """``dist <= snap_radius``, robust to rounding after scaling."""
    return dist <= snap_radius * (1.0 + _REL_TOL)


def _coord_tol(points):
    """Tolerance for 'same point' tests: 1e-9 of the coordinate magnitude."""
    pts = np.asarray(points, dtype=float)
    if pts.size == 0:
        return 0.0
    return _REL_TOL * max(float(np.max(np.abs(pts))), 1e-300)


Y_COUNTS = ("per_end", "merged")


def classify_nodes(network, snap_radius=1.0, censored=False, y_count="per_end",
                   boundary_tolerance=0.0):
    """Classify fracture network nodes as I, Y, or X.

    Parameters
    ----------
    network : FractureNetwork
        Must have traces already loaded.
    snap_radius : float
        Maximum distance (map units) for snapping a trace endpoint to
        another trace to form a Y-node.  Default 1.0.
    censored : bool
        If True, remove I-nodes that lie exactly on the domain boundary
        (xmin, xmax, ymin, ymax).  Boundary endpoints are ambiguous
        because the trace may continue beyond the mapped area.
        Default False.  The removed nodes are kept in
        ``network.nodes_censored``.
    boundary_tolerance : float
        With *censored*, I-nodes within this distance (map units) of the
        domain box are removed (2026-11-21, Roberto).  0 (default) removes
        only I-nodes exactly on it, as MATLAB getConnectivity.m; then
        usually only the few ends that define the box go.
    y_count : {"per_end", "merged"}
        How Y-nodes are counted (2026-11-21, Roberto).  ``"per_end"``
        (default): one Y-node per trace end within *snap_radius* of another
        trace, so every trace end is exactly one I- or Y-node and
        N_I + N_Y = 2 x number of traces, the identity behind
        C_L = 4(N_Y + N_X)/(N_I + N_Y) (Sanderson & Nixon 2015).
        ``"merged"``: Y endpoints closer than *snap_radius* to each other
        are merged into one Y-node (the rule before 2026-11-21, as in
        MATLAB FracPaQ getConnectivity.m); at larger radii this also merges
        separate abutments on the same trace.

    Returns
    -------
    FractureNetwork
        Same object, with ``nodes_I``, ``nodes_Y``, ``nodes_X`` populated.
        Each is a list of ``(x, y)`` tuples.
    """
    if y_count not in Y_COUNTS:
        raise ValueError(f"y_count must be one of {Y_COUNTS}, not {y_count!r}")
    if not network.traces:
        return network

    # Pre-compute segment array shared by all steps
    seg_xy, trace_ids, is_first, is_last = _build_segment_array(network)

    # Step 1 — X-nodes (interior crossings)
    x_nodes, x_trace_pairs = _find_x_nodes(
        seg_xy, trace_ids, is_first, is_last,
    )

    # Step 2 — Y / I classification of every trace endpoint
    y_nodes, i_nodes = _classify_endpoints(
        network, seg_xy, trace_ids, is_first, is_last, snap_radius,
        merge=(y_count == "merged"),
    )

    # Step 2b — an overshoot within snap_radius is a Y-node, not X + Y
    x_nodes, x_trace_pairs = _remove_overshoot_x_nodes(
        network, x_nodes, x_trace_pairs, snap_radius,
    )

    # Step 3 — optionally remove boundary I-nodes (censoring)
    removed = []
    if censored and network.domain_bounds is not None:
        if boundary_tolerance < 0:
            raise ValueError("boundary_tolerance must be >= 0")
        kept = _remove_boundary_nodes(
            i_nodes, network.domain_bounds,
            tol=max(boundary_tolerance * (1.0 + _REL_TOL), _coord_tol(seg_xy)))
        kept_set = set(kept)
        removed = [p for p in i_nodes if p not in kept_set]
        i_nodes = kept

    network.nodes_X = x_nodes
    network.nodes_Y = y_nodes
    network.nodes_I = i_nodes
    network.nodes_censored = removed

    return network


def connectivity_fractions(network):
    """Compute Manzocchi (2002) connectivity fractions.

    Returns
    -------
    dict with keys ``'CI'``, ``'CY'``, ``'CX'`` (floats summing to 1.0),
    and ``'nI'``, ``'nY'``, ``'nX'`` (integer counts).
    """
    nI = len(network.nodes_I)
    nY = len(network.nodes_Y)
    nX = len(network.nodes_X)
    total = nI + nY + nX

    if total == 0:
        return {'CI': 0.0, 'CY': 0.0, 'CX': 0.0, 'nI': 0, 'nY': 0, 'nX': 0}

    return {
        'CI': nI / total,
        'CY': nY / total,
        'CX': nX / total,
        'nI': nI,
        'nY': nY,
        'nX': nX,
    }


def build_graph(network, progress=None):
    """Build a NetworkX graph from the classified fracture network.

    Graph nodes are topological points (I/Y/X locations) keyed by
    ``(x, y)`` tuple.  Each graph node has a ``'type'`` attribute
    (``'I'``, ``'Y'``, or ``'X'``).

    Graph edges are branches: they connect consecutive nodes along each
    trace -- its two ends, the X-nodes it passes through, and the Y-nodes
    where other traces abut it -- ordered along the trace.  A Y end is
    placed on the abutted trace at the nearest point of that trace's
    segments (2026-11-21), so abutting traces are connected and the graph
    has the same connected components as the dual graph.

    Parameters
    ----------
    network : FractureNetwork
        Must have been processed by :func:`classify_nodes` first.
    progress : callable, optional
        ``progress(done, total)`` is called as traces are processed (about
        200 times in all, and once at the end), e.g. to drive a progress bar.
        It does not change the result.

    Returns
    -------
    nx.Graph
    """
    G = nx.Graph()

    # Register all topological nodes
    all_nodes = []
    for pt in network.nodes_I:
        G.add_node(pt, type='I')
        all_nodes.append(pt)
    for pt in network.nodes_Y:
        G.add_node(pt, type='Y')
        all_nodes.append(pt)
    for pt in network.nodes_X:
        G.add_node(pt, type='X')
        all_nodes.append(pt)
    # Censored I-nodes are still the ends of their traces: keep them, marked,
    # so those ends are not snapped onto some other node (before 2026-11-21
    # they were, e.g. 17-67 map units away on Faults_LiDAR).
    for pt in getattr(network, 'nodes_censored', []):
        G.add_node(pt, type='I', censored=True)
        all_nodes.append(pt)

    all_nodes_arr = np.array(all_nodes, dtype=float) if all_nodes else np.empty((0, 2))
    x_nodes = list(network.nodes_X)
    x_arr = np.array(x_nodes, dtype=float) if x_nodes else np.empty((0, 2))

    # Nodes along each trace, as (distance along the trace, node): its two
    # ends, the X-nodes on it (vectorised 2026-11-20; the arithmetic and the
    # tie-breaking are those of the original per-node loops,
    # tests/test_build_graph_fast.py keeps those loops to check) and, since
    # 2026-11-21, the Y-nodes of other traces that abut it.
    seg_xy, seg_tid, _, _ = _build_segment_array(network)
    on_tol = max(_coord_tol(seg_xy), 1e-300)     # X-node on a segment
    traces_by_id = {t.trace_id: t for t in network.traces}
    seg_first = {}
    for k, t_id in enumerate(seg_tid):
        seg_first.setdefault(int(t_id), k)
    ends = {}                                        # trace -> [start, end]
    abutting = {t.trace_id: [] for t in network.traces}   # Y ends of others
    x_along = {}

    n_traces = len(network.traces)
    report_every = max(1, n_traces // 200)
    for i_trace, trace in enumerate(network.traces):
        if progress is not None and i_trace % report_every == 0:
            progress(i_trace, n_traces)
        ordered = ends[trace.trace_id] = []
        for end_xy, s_end in ((trace.nodes[0], 0.0),
                              (trace.nodes[-1], trace.polyline_length)):
            end_xy = np.array([end_xy[0], end_xy[1]])
            # Snap the trace end to the nearest registered node
            node = _snap_to_nearest(end_xy, all_nodes, all_nodes_arr)
            ordered.append((s_end, node))
            # A Y end also lies on the trace it abuts (nearest other segment):
            # put it there too, so the abutted trace is split into branches
            # and the two traces are connected (2026-11-21, Roberto).
            if G.nodes[node].get('type') == 'Y':
                other = seg_tid != trace.trace_id
                if np.any(other):
                    dists, pos = _point_to_segments_distance(end_xy, seg_xy[other])
                    # first segment within on_tol of the nearest (an end
                    # lying on two traces at once must not pick one by
                    # rounding after scaling)
                    k = int(np.argmax(dists <= dists.min() + on_tol))
                    k_all = int(np.flatnonzero(other)[k])
                    o_id = int(seg_tid[k_all])
                    o = traces_by_id[o_id]
                    k_seg = k_all - seg_first[o_id]
                    s_o = (sum(sg.length for sg in o.segments[:k_seg])
                           + float(pos[k]) * o.segments[k_seg].length)
                    # On an end of o (tips meeting): exactly there, so the tie
                    # with o's own end node does not depend on rounding
                    # after scaling (2026-11-21)
                    L_o = o.polyline_length
                    if s_o <= _REL_TOL * L_o:
                        s_o = 0.0
                    elif s_o >= L_o * (1.0 - _REL_TOL):
                        s_o = L_o
                    abutting[o_id].append((s_o, node))

        # X-nodes on this trace (within on_tol of one of its segments)
        x_along[trace.trace_id] = _x_nodes_on_trace(trace, x_nodes, x_arr, on_tol)

    # Branches: consecutive nodes along each trace (ties keep the order
    # ends, abutting Y-nodes, X-nodes)
    for trace in network.traces:
        t_id = trace.trace_id
        ordered = ends[t_id] + abutting[t_id] + x_along[t_id]
        ordered.sort(key=lambda t: t[0])
        for k in range(len(ordered) - 1):
            n1 = ordered[k][1]
            n2 = ordered[k + 1][1]
            if n1 != n2:
                G.add_edge(n1, n2, trace_id=trace.trace_id)

    if progress is not None:
        progress(n_traces, n_traces)
    network.graph = G
    return G


# ---------------------------------------------------------------------------
# DUAL GRAPH — Andresen et al. (2013) Frontiers in Physics 1:7
# ---------------------------------------------------------------------------

def build_dual_graph(network, snap_radius=1.0):
    """Build the Andresen et al. (2013) dual (equivalent) network.

    Each fracture **trace** becomes a graph **node**.  An **edge** is placed
    between two nodes whenever their traces are connected — either by
    an interior crossing (X-type) or by an endpoint abutment within
    *snap_radius* (Y-type).

    Parameters
    ----------
    network : FractureNetwork
        Must have traces loaded.  ``classify_nodes`` need not have been
        called — this function computes connections independently.
    snap_radius : float
        Snap radius for endpoint connections (same meaning as in
        ``classify_nodes``).

    Returns
    -------
    nx.Graph
        Nodes keyed by ``trace_id`` (int) with attributes:
        ``polyline_length``, ``mean_angle``, ``n_segments``,
        ``centroid_x``, ``centroid_y``.
        Edges have attribute ``connection_type`` (``'X'`` or ``'Y'``).
    """
    if not network.traces:
        return nx.Graph()

    seg_xy, trace_ids, is_first, is_last = _build_segment_array(network)

    # X-type connections (interior crossings), without overshoots within
    # snap_radius, which are Y-type connections (as in classify_nodes)
    x_nodes, x_pairs = _find_x_nodes(seg_xy, trace_ids, is_first, is_last)
    _, x_pairs = _remove_overshoot_x_nodes(network, x_nodes, x_pairs, snap_radius)

    # Y-type connections (endpoint near another trace)
    y_pairs = _find_y_trace_pairs(network, seg_xy, trace_ids, snap_radius)

    # Build dual graph
    G = nx.Graph()

    for trace in network.traces:
        G.add_node(
            trace.trace_id,
            polyline_length=trace.polyline_length,
            mean_angle=trace.mean_angle,
            n_segments=len(trace.segments),
            centroid_x=float(trace.centroid[0]),
            centroid_y=float(trace.centroid[1]),
        )

    # Add edges; if both X and Y exist for same pair, keep X
    edge_types = {}
    for t1, t2 in x_pairs:
        key = (min(t1, t2), max(t1, t2))
        edge_types[key] = 'X'
    for t1, t2 in y_pairs:
        key = (min(t1, t2), max(t1, t2))
        if key not in edge_types:
            edge_types[key] = 'Y'

    for (t1, t2), ctype in edge_types.items():
        G.add_edge(t1, t2, connection_type=ctype)

    return G


def topology_metrics(G):
    """Compute Andresen et al. (2013) network topology metrics.

    Parameters
    ----------
    G : nx.Graph
        Typically the dual graph from :func:`build_dual_graph`, but works
        with any NetworkX graph (including the primal graph).

    Returns
    -------
    dict with keys:
        ``n_nodes``, ``n_edges``, ``max_degree`` (k_max),
        ``mean_degree`` (k_bar), ``clustering_coefficient`` (C),
        ``efficiency`` (E), ``n_components``,
        ``largest_component_size``,
        ``assortativity`` (degree assortativity r;
        positive = assortative, negative = disassortative),
        ``degree_distribution`` (dict k -> count).
    """
    n = G.number_of_nodes()
    m = G.number_of_edges()

    if n == 0:
        return {
            'n_nodes': 0, 'n_edges': 0, 'max_degree': 0,
            'mean_degree': 0.0, 'clustering_coefficient': 0.0,
            'efficiency': 0.0, 'n_components': 0,
            'largest_component_size': 0,
            'assortativity': 0.0, 'degree_distribution': {},
        }

    degrees = list(dict(G.degree()).values())
    k_max = max(degrees)
    k_bar = 2.0 * m / n if n > 0 else 0.0

    # Degree distribution
    deg_dist = {}
    for k in degrees:
        deg_dist[k] = deg_dist.get(k, 0) + 1

    # Clustering coefficient (Watts & Strogatz 1998)
    C = nx.average_clustering(G)

    # Efficiency (Boccaletti et al. 2006, eq. 2 in Andresen)
    E = nx.global_efficiency(G)

    # Connected components
    components = list(nx.connected_components(G))
    n_comp = len(components)
    largest = max(len(c) for c in components)

    # Degree assortativity (Newman 2002)
    if m > 0:
        r = nx.degree_assortativity_coefficient(G)
    else:
        r = 0.0

    return {
        'n_nodes': n,
        'n_edges': m,
        'max_degree': k_max,
        'mean_degree': round(k_bar, 3),
        'clustering_coefficient': round(C, 6),
        'efficiency': round(E, 6),
        'n_components': n_comp,
        'largest_component_size': largest,
        'assortativity': round(r, 4),
        'degree_distribution': deg_dist,
    }


def compare_with_random(G, n_rewire=10, n_random=10, seed=42):
    """Compare network metrics against rewired and random null models.

    Following Andresen et al. (2013):
    - **Rewired**: double-edge swap preserving degree distribution
      (Mathias & Gopal 2001).
    - **Random**: Erdos-Renyi G(n, m) with same node/edge count.

    Parameters
    ----------
    G : nx.Graph
    n_rewire, n_random : int
        Number of realisations for averaging.
    seed : int
        Random seed.

    Returns
    -------
    dict with keys ``'original'``, ``'rewired'``, ``'random'``,
    each containing ``'clustering_coefficient'`` and ``'efficiency'``.
    """
    rng = np.random.default_rng(seed)
    n = G.number_of_nodes()
    m = G.number_of_edges()

    orig_C = nx.average_clustering(G)
    orig_E = nx.global_efficiency(G)

    # Rewired networks (preserve degree distribution)
    rw_C, rw_E = [], []
    for _ in range(n_rewire):
        Gr = G.copy()
        try:
            nx.double_edge_swap(Gr, nswap=max(1, m),
                                max_tries=max(100, m * 10),
                                seed=int(rng.integers(1e9)))
        except nx.NetworkXAlgorithmError:
            pass
        rw_C.append(nx.average_clustering(Gr))
        rw_E.append(nx.global_efficiency(Gr))

    # Random networks (Erdos-Renyi G(n, m))
    ra_C, ra_E = [], []
    for _ in range(n_random):
        Gra = nx.gnm_random_graph(n, m, seed=int(rng.integers(1e9)))
        ra_C.append(nx.average_clustering(Gra))
        ra_E.append(nx.global_efficiency(Gra))

    return {
        'original': {
            'clustering_coefficient': round(orig_C, 6),
            'efficiency': round(orig_E, 6),
        },
        'rewired': {
            'clustering_coefficient': round(float(np.mean(rw_C)), 6),
            'efficiency': round(float(np.mean(rw_E)), 6),
        },
        'random': {
            'clustering_coefficient': round(float(np.mean(ra_C)), 6),
            'efficiency': round(float(np.mean(ra_E)), 6),
        },
    }


def export_graph_metrics(network, filepath, snap_radius=1.0,
                         n_rewire=100, n_random=100, seed=42):
    """Compute and export graph metrics for both primal and dual graphs.

    Writes a structured text file with all topology characteristics
    for later statistical analysis.

    Parameters
    ----------
    network : FractureNetwork
        Must have been processed by :func:`classify_nodes`.
    filepath : str
        Output file path.
    snap_radius : float
        Snap radius used for dual graph construction.
    n_rewire, n_random : int
        Number of null-model realisations for comparison.
    seed : int
        Random seed.
    """
    # Build both graphs
    G_primal = build_graph(network)
    G_dual = build_dual_graph(network, snap_radius=snap_radius)

    # Metrics
    m_primal = topology_metrics(G_primal)
    m_dual = topology_metrics(G_dual)

    # Null-model comparison (dual graph only, following Andresen)
    cmp = compare_with_random(G_dual, n_rewire=n_rewire,
                              n_random=n_random, seed=seed)

    # Connectivity fractions
    conn = connectivity_fractions(network)

    with open(filepath, 'w') as f:
        f.write('# FracPaQPy — Graph Metrics Report\n')
        f.write(f'# Traces: {network.n_traces}  '
                f'Segments: {network.n_segments}\n')
        f.write(f'# snap_radius: {snap_radius}\n')
        f.write('#\n')

        # I-Y-X classification
        f.write('# === I-Y-X NODE CLASSIFICATION ===\n')
        f.write(f'nI\t{conn["nI"]}\n')
        f.write(f'nY\t{conn["nY"]}\n')
        f.write(f'nX\t{conn["nX"]}\n')
        f.write(f'CI\t{conn["CI"]:.6f}\n')
        f.write(f'CY\t{conn["CY"]:.6f}\n')
        f.write(f'CX\t{conn["CX"]:.6f}\n')
        f.write('#\n')

        # Primal graph
        f.write('# === PRIMAL GRAPH (topological) ===\n')
        for key, val in m_primal.items():
            if key == 'degree_distribution':
                continue
            f.write(f'primal_{key}\t{val}\n')
        f.write('#\n')

        # Primal degree distribution
        f.write('# === PRIMAL DEGREE DISTRIBUTION ===\n')
        f.write('# k\tcount\n')
        for k in sorted(m_primal['degree_distribution']):
            f.write(f'{k}\t{m_primal["degree_distribution"][k]}\n')
        f.write('#\n')

        # Dual graph
        f.write('# === DUAL GRAPH (Andresen et al. 2013) ===\n')
        for key, val in m_dual.items():
            if key == 'degree_distribution':
                continue
            f.write(f'dual_{key}\t{val}\n')
        f.write('#\n')

        # Dual degree distribution
        f.write('# === DUAL DEGREE DISTRIBUTION ===\n')
        f.write('# k\tcount\n')
        for k in sorted(m_dual['degree_distribution']):
            f.write(f'{k}\t{m_dual["degree_distribution"][k]}\n')
        f.write('#\n')

        # Null-model comparison
        f.write('# === NULL-MODEL COMPARISON (dual graph) ===\n')
        f.write(f'# n_rewire={n_rewire}  n_random={n_random}  '
                f'seed={seed}\n')
        for model in ['original', 'rewired', 'random']:
            for metric, val in cmp[model].items():
                f.write(f'{model}_{metric}\t{val}\n')
        f.write('#\n')

        # Small-world assessment
        C_orig = cmp['original']['clustering_coefficient']
        C_rw = cmp['rewired']['clustering_coefficient']
        C_ra = cmp['random']['clustering_coefficient']
        E_orig = cmp['original']['efficiency']
        E_rw = cmp['rewired']['efficiency']
        f.write('# === SMALL-WORLD ASSESSMENT ===\n')
        f.write(f'# C/C_rewired = {C_orig/C_rw:.1f}\n' if C_rw > 0
                else '# C/C_rewired = N/A\n')
        f.write(f'# C/C_random  = {C_orig/C_ra:.1f}\n' if C_ra > 0
                else '# C/C_random  = N/A\n')
        f.write(f'# E/E_rewired = {E_orig/E_rw:.2f}\n' if E_rw > 0
                else '# E/E_rewired = N/A\n')
        f.write(f'# Small-world: C >> C_rw AND E ~ E_rw '
                f'(Andresen et al. 2013)\n')
        f.write(f'# Assortativity: {m_dual["assortativity"]} '
                f'(negative = disassortative)\n')


def _find_y_trace_pairs(network, seg_xy, trace_ids, snap_radius):
    """Find trace pairs connected by Y-type (endpoint) connections.

    Returns list of (trace_id_a, trace_id_b).
    """
    pairs = set()

    for trace in network.traces:
        for endpoint in [trace.nodes[0], trace.nodes[-1]]:
            other_mask = trace_ids != trace.trace_id
            if not np.any(other_mask):
                continue

            other_segs = seg_xy[other_mask]
            other_tids = trace_ids[other_mask]

            dists, _ = _point_to_segments_distance(endpoint, other_segs)
            min_idx = np.argmin(dists)
            min_dist = float(dists[min_idx])

            if _within_snap(min_dist, snap_radius):
                other_tid = int(other_tids[min_idx])
                key = (min(trace.trace_id, other_tid),
                       max(trace.trace_id, other_tid))
                pairs.add(key)

    return list(pairs)


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _remove_boundary_nodes(nodes, domain_bounds, tol=1e-6):
    """Remove nodes within *tol* of the domain boundary (inclusive).

    Parameters
    ----------
    nodes : list of (x, y)
    domain_bounds : tuple
        (xmin, xmax, ymin, ymax).
    tol : float
        Tolerance for matching boundary coordinates.

    Returns
    -------
    list of (x, y)
    """
    xmin, xmax, ymin, ymax = domain_bounds
    filtered = []
    for x, y in nodes:
        on_boundary = (
            abs(x - xmin) <= tol or abs(x - xmax) <= tol or
            abs(y - ymin) <= tol or abs(y - ymax) <= tol
        )
        if not on_boundary:
            filtered.append((x, y))
    return filtered


def _snap_to_nearest(point, registered_nodes, registered_arr):
    """The registered node closest to *point* (squared distance; the first
    one on a tie).  *registered_arr* is *registered_nodes* as an (N, 2) array."""
    if len(registered_nodes) == 0:
        return (float(point[0]), float(point[1]))
    d = (point[0] - registered_arr[:, 0]) ** 2 + (point[1] - registered_arr[:, 1]) ** 2
    return registered_nodes[int(np.argmin(d))]


# Points closer than this to a segment lie on it (X-nodes on a trace): the
# default; build_graph() passes 1e-9 of the coordinate magnitude instead, so
# the test follows the scale (2026-11-21).
_ON_SEGMENT_TOL = 1e-6


def _x_nodes_on_trace(trace, x_nodes, x_arr, tol=_ON_SEGMENT_TOL):
    """X-nodes lying on *trace*, as ``[(distance_along_trace, node), ...]`` in
    the order of *x_nodes*.

    A node is on the trace when it lies within *tol* of one of
    its segments (point-to-segment distance as in
    :func:`_point_to_segments_distance`); its distance along the trace is
    measured on the first such segment.  One (nodes x segments) distance
    matrix per trace, after discarding nodes outside the trace's bounding box
    (which cannot be within the tolerance of any of its segments).
    """
    if len(x_nodes) == 0 or not trace.segments:
        return []
    pad = 10 * tol
    xmin, ymin = trace.nodes.min(axis=0) - pad
    xmax, ymax = trace.nodes.max(axis=0) + pad
    near = np.flatnonzero((x_arr[:, 0] >= xmin) & (x_arr[:, 0] <= xmax)
                          & (x_arr[:, 1] >= ymin) & (x_arr[:, 1] <= ymax))
    if near.size == 0:
        return []
    seg = np.array([[s.nodes[0, 0], s.nodes[0, 1], s.nodes[1, 0], s.nodes[1, 1]]
                    for s in trace.segments], dtype=float)
    # Same formula as _point_to_segments_distance, broadcast to (nodes, segments)
    vx = seg[:, 2] - seg[:, 0]
    vy = seg[:, 3] - seg[:, 1]
    delta = vx ** 2 + vy ** 2
    invalid = delta < 1e-24
    delta_safe = np.where(invalid, 1.0, delta)
    pts = x_arr[near]
    dx = pts[:, 0:1] - seg[None, :, 0]
    dy = pts[:, 1:2] - seg[None, :, 1]
    pos = (dx * vx + dy * vy) / delta_safe
    pos = np.clip(pos, 0.0, 1.0)
    pos[:, invalid] = 0.0
    dists = np.hypot(pos * vx - dx, pos * vy - dy)

    on = dists < tol
    hit = np.flatnonzero(on.any(axis=1))
    if hit.size == 0:
        return []
    first = on[hit].argmax(axis=1)                  # first segment within tolerance
    seg_len = [s.length for s in trace.segments]
    cum_before = [0.0]                              # same running sum as the loop
    for length in seg_len[:-1]:
        cum_before.append(cum_before[-1] + length)
    return [(cum_before[k] + float(pos[h, k]) * seg_len[k], x_nodes[near[h]])
            for h, k in zip(hit, first)]


def _build_segment_array(network):
    """Extract all segments as an (N, 4) array with trace metadata.

    Returns
    -------
    seg_xy : ndarray, shape (N, 4)
        Each row ``[x1, y1, x2, y2]``.
    trace_ids : ndarray, shape (N,), int
    is_first : ndarray, shape (N,), bool
        True if the segment is the first in its trace.
    is_last : ndarray, shape (N,), bool
        True if the segment is the last in its trace.
    """
    rows, tids, firsts, lasts = [], [], [], []

    for trace in network.traces:
        n_seg = len(trace.segments)
        for seg in trace.segments:
            rows.append([
                seg.nodes[0, 0], seg.nodes[0, 1],
                seg.nodes[1, 0], seg.nodes[1, 1],
            ])
            tids.append(seg.trace_id)
            firsts.append(seg.segment_id == 0)
            lasts.append(seg.segment_id == n_seg - 1)

    return (
        np.array(rows) if rows else np.empty((0, 4)),
        np.array(tids, dtype=int),
        np.array(firsts, dtype=bool),
        np.array(lasts, dtype=bool),
    )


def _find_x_nodes(seg_xy, trace_ids, is_first, is_last):
    """Vectorised X-node detection using parametric intersection.

    Two segments from *different* traces intersect at interior points of
    both traces → X-node.

    Returns
    -------
    x_nodes : list of (x, y)
    x_trace_pairs : list of (trace_id_a, trace_id_b)
        Which pair of traces each X-node connects.
    """
    n = len(seg_xy)
    if n < 2:
        return [], []

    # Parametric intersection — vectorised (same maths as lineSegmentIntersect.m)
    X1 = seg_xy[:, 0].reshape(-1, 1)
    Y1 = seg_xy[:, 1].reshape(-1, 1)
    X2 = seg_xy[:, 2].reshape(-1, 1)
    Y2 = seg_xy[:, 3].reshape(-1, 1)

    X3 = seg_xy[:, 0].reshape(1, -1)
    Y3 = seg_xy[:, 1].reshape(1, -1)
    X4 = seg_xy[:, 2].reshape(1, -1)
    Y4 = seg_xy[:, 3].reshape(1, -1)

    dX43 = X4 - X3
    dY13 = Y1 - Y3
    dY43 = Y4 - Y3
    dX13 = X1 - X3
    dX21 = X2 - X1
    dY21 = Y2 - Y1

    denom = dY43 * dX21 - dX43 * dY21

    with np.errstate(divide='ignore', invalid='ignore'):
        u_a = (dX43 * dY13 - dY43 * dX13) / denom
        u_b = (dX21 * dY13 - dY21 * dX13) / denom

        EPS = 1e-10

        # Valid segment-segment intersection: both parameters in [0, 1].
        # NaN entries (from parallel segments with denom=0) evaluate to
        # False in all comparisons, which is the desired behaviour.
        valid = (u_a >= -EPS) & (u_a <= 1 + EPS) & (u_b >= -EPS) & (u_b <= 1 + EPS)

        # Intersection coordinates (computed inside errstate because u_a
        # may contain NaN for parallel segment pairs)
        int_x = seg_xy[:, 0].reshape(-1, 1) + dX21 * u_a
        int_y = seg_xy[:, 1].reshape(-1, 1) + dY21 * u_a

    # Different traces only
    valid &= trace_ids.reshape(-1, 1) != trace_ids.reshape(1, -1)

    # Upper triangle — avoid double counting
    valid &= np.triu(np.ones((n, n), dtype=bool), k=1)

    rows, cols = np.where(valid)
    if len(rows) == 0:
        return [], []

    x_nodes = []
    x_pairs = []

    for r, c in zip(rows, cols):
        ua = float(u_a[r, c])
        ub = float(u_b[r, c])

        # Exclude intersections at trace endpoints — those are handled
        # by the Y/I endpoint classification instead.
        at_endpoint_a = (ua < EPS and is_first[r]) or (ua > 1 - EPS and is_last[r])
        at_endpoint_b = (ub < EPS and is_first[c]) or (ub > 1 - EPS and is_last[c])

        if at_endpoint_a or at_endpoint_b:
            continue

        x_nodes.append((float(int_x[r, c]), float(int_y[r, c])))
        x_pairs.append((int(trace_ids[r]), int(trace_ids[c])))

    # Deduplicate nearby points (same crossing seen from adjacent segments);
    # the tolerance is relative to the coordinates, so it follows the scale.
    x_nodes, keep_idx = _deduplicate_points(x_nodes, tol=_coord_tol(seg_xy))
    x_pairs = [x_pairs[i] for i in keep_idx]

    return x_nodes, x_pairs


def _remove_overshoot_x_nodes(network, x_nodes, x_pairs, snap_radius):
    """Drop X-nodes that are overshoots of an abutment (approved by Roberto,
    2026-11-20, following FracPaQ 2.8).

    The X-node where trace *t* crosses trace *o* is an overshoot when one end
    E of *t* lies within *snap_radius* of *o*, the X-node is the crossing of
    *t* with *o* nearest to E along *t*, and every node of *t* between the
    crossing and E also lies within *snap_radius* of *o* (the tail beyond
    the crossing stays close to *o*).  E is then a Y-node (Step 2), exactly
    as if *t* had stopped short of *o*, so the crossing is not counted again
    as an X-node.

    Returns the filtered ``(x_nodes, x_pairs)``.
    """
    if not x_nodes:
        return x_nodes, x_pairs
    traces = {t.trace_id: t for t in network.traces}

    def segs_of(trace):
        return np.array([[s.nodes[0, 0], s.nodes[0, 1], s.nodes[1, 0], s.nodes[1, 1]]
                         for s in trace.segments], dtype=float)

    def dist_to(point, segs):
        return float(np.min(_point_to_segments_distance(point, segs)[0]))

    def position_along(trace, segs, point):
        """Distance from the start of *trace* to *point* (a point on it)."""
        dists, pos = _point_to_segments_distance(point, segs)
        k = int(np.argmin(dists))
        lengths = [s.length for s in trace.segments]
        return float(sum(lengths[:k]) + pos[k] * lengths[k]), k

    # Positions of every crossing along each of its two traces
    seg_cache = {}
    by_pair = {}                      # (t, o) -> [(s_along_t, k_seg, index)]
    for idx, (xy, (ta, tb)) in enumerate(zip(x_nodes, x_pairs)):
        for t, o in ((ta, tb), (tb, ta)):
            if t not in seg_cache:
                seg_cache[t] = segs_of(traces[t])
            s_along, k = position_along(traces[t], seg_cache[t], np.asarray(xy))
            by_pair.setdefault((t, o), []).append((s_along, k, idx))

    drop = set()
    for (t, o), crossings in by_pair.items():
        trace = traces[t]
        if o not in seg_cache:
            seg_cache[o] = segs_of(traces[o])
        o_segs = seg_cache[o]
        for at_start in (True, False):
            end = trace.nodes[0] if at_start else trace.nodes[-1]
            if not _within_snap(dist_to(end, o_segs), snap_radius):
                continue
            # Crossing of t with o nearest to this end, along t
            s_along, k, idx = (min(crossings) if at_start else max(crossings))
            # Nodes of t strictly between the crossing and the end
            tail = trace.nodes[1:k + 1] if at_start else trace.nodes[k + 1:-1]
            if all(_within_snap(dist_to(node, o_segs), snap_radius) for node in tail):
                drop.add(idx)

    keep = [i for i in range(len(x_nodes)) if i not in drop]
    return [x_nodes[i] for i in keep], [x_pairs[i] for i in keep]


def _classify_endpoints(network, seg_xy, trace_ids, is_first, is_last,
                        snap_radius, merge=False):
    """Classify each trace endpoint as Y-node or I-node.

    An endpoint becomes a Y-node if it lies within *snap_radius* of any
    other trace (interior or endpoint).  Two endpoints meeting at the
    same location both become Y-nodes — this matches standard practice
    in fracture network analysis (abutment = Y-junction).

    Returns
    -------
    y_nodes : list of (x, y)
        One per Y endpoint, or with *merge* the deduplicated locations.
    i_nodes : list of (x, y)
        I-node locations (one per isolated endpoint).
    """
    y_endpoints = []
    i_endpoints = []

    for trace in network.traces:
        for endpoint in [trace.nodes[0], trace.nodes[-1]]:
            # Segments from OTHER traces
            other_mask = trace_ids != trace.trace_id
            if not np.any(other_mask):
                i_endpoints.append((float(endpoint[0]), float(endpoint[1])))
                continue

            other_segs = seg_xy[other_mask]

            dists, _ = _point_to_segments_distance(endpoint, other_segs)
            min_dist = float(np.min(dists))

            if _within_snap(min_dist, snap_radius):
                y_endpoints.append((float(endpoint[0]), float(endpoint[1])))
            else:
                i_endpoints.append((float(endpoint[0]), float(endpoint[1])))

    if not merge:
        return y_endpoints, i_endpoints        # one Y-node per trace end

    # Merged count: multiple endpoints at the same physical
    # location count as one topological Y-node.
    # Points closer than snap_radius (box test) merge; snap_radius is shrunk
    # by the relative tolerance so a separation of exactly snap_radius stays
    # separate at any scale, and coincident endpoints always merge (also for
    # snap_radius = 0).
    tol = max(snap_radius * (1.0 - _REL_TOL), _coord_tol(seg_xy))
    y_nodes, _ = _deduplicate_points(y_endpoints, tol=tol)

    return y_nodes, i_endpoints


def _point_to_segments_distance(point, segments_xy):
    """Vectorised point-to-segment distance (distancePointEdge.m).

    Parameters
    ----------
    point : array-like, shape (2,)
    segments_xy : ndarray, shape (M, 4)

    Returns
    -------
    dists : ndarray, shape (M,)
    positions : ndarray, shape (M,)
        Normalised position [0, 1] of closest point on each segment.
    """
    vx = segments_xy[:, 2] - segments_xy[:, 0]
    vy = segments_xy[:, 3] - segments_xy[:, 1]
    delta = vx ** 2 + vy ** 2

    invalid = delta < 1e-24
    delta_safe = np.where(invalid, 1.0, delta)

    dx = point[0] - segments_xy[:, 0]
    dy = point[1] - segments_xy[:, 1]

    pos = (dx * vx + dy * vy) / delta_safe
    pos = np.clip(pos, 0.0, 1.0)
    pos[invalid] = 0.0

    dists = np.hypot(pos * vx - dx, pos * vy - dy)
    return dists, pos


def _deduplicate_points(points, tol=1e-6):
    """Merge points within *tol* distance.

    Returns
    -------
    unique : list of (x, y)
    keep_indices : list of int
        Indices into the original list that were kept.
    """
    if not points:
        return [], []

    unique = [points[0]]
    keep = [0]

    for i, p in enumerate(points[1:], start=1):
        is_dup = False
        for u in unique:
            if abs(p[0] - u[0]) < tol and abs(p[1] - u[1]) < tol:
                is_dup = True
                break
        if not is_dup:
            unique.append(p)
            keep.append(i)

    return unique, keep
