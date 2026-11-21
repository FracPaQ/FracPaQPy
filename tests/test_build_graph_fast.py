"""
build_graph() was vectorised on 2026-11-20 (190 s -> seconds on Altamura,
4481 traces).  These tests rebuild the graph with the original per-node,
per-segment loops and require an identical result: same nodes in the same
order, same edges, same edge attributes.

Since 2026-11-21 a Y end is also placed on the trace it abuts (nearest
segment of another trace); the reference does that with plain loops too.
"""

import os

import numpy as np
import networkx as nx
import pytest

from fracpaqpy.analysis.network import (
    _point_to_segments_distance,
    build_graph,
    classify_nodes,
)
from fracpaqpy.core.data_model import FractureNetwork, build_trace
from fracpaqpy.core.io import load_node_file

FAULTS_FILE = os.path.join(os.path.dirname(__file__), "data", "Faults_LiDAR.txt")


# ---- the original helpers, removed from network.py when it was vectorised ----
def _snap_to_nearest(point, registered_nodes):
    """Return the registered node tuple closest to *point*."""
    best_dist = np.inf
    best = (float(point[0]), float(point[1]))
    for node in registered_nodes:
        d = (point[0] - node[0]) ** 2 + (point[1] - node[1]) ** 2
        if d < best_dist:
            best_dist = d
            best = node
    return best


def _point_to_segment_distance_single(point, seg_nodes):
    """Distance from *point* to a single segment defined by (2, 2) nodes."""
    seg_flat = np.array([
        seg_nodes[0, 0], seg_nodes[0, 1],
        seg_nodes[1, 0], seg_nodes[1, 1],
    ]).reshape(1, 4)
    d, p = _point_to_segments_distance(point, seg_flat)
    return float(d[0]), float(p[0])


def _distance_along_trace(trace, point):
    """Approximate distance from trace start to *point* along the polyline."""
    cum = 0.0
    for seg in trace.segments:
        d, pos = _point_to_segment_distance_single(point, seg.nodes)
        if d < 1e-6:
            return cum + pos * seg.length
        cum += seg.length
    return cum


def _build_graph_reference(network):
    """build_graph() exactly as it was before vectorisation (the slow loops)."""
    G = nx.Graph()
    all_nodes = []
    for kind, pts in (("I", network.nodes_I), ("Y", network.nodes_Y), ("X", network.nodes_X)):
        for pt in pts:
            G.add_node(pt, type=kind)
            all_nodes.append(pt)
    extra = {t.trace_id: [] for t in network.traces}     # abutting Y-nodes
    for trace in network.traces:
        for xy in (trace.nodes[0], trace.nodes[-1]):
            node = _snap_to_nearest(np.array(xy), all_nodes)
            if G.nodes[node]["type"] != "Y":
                continue
            best = (np.inf, None, None)
            for other in network.traces:
                if other.trace_id == trace.trace_id:
                    continue
                cum = 0.0
                for seg in other.segments:
                    d, pos = _point_to_segment_distance_single(np.array(xy), seg.nodes)
                    if d < best[0]:
                        best = (d, other.trace_id, cum + pos * seg.length)
                    cum += seg.length
            if best[1] is not None:
                extra[best[1]].append((best[2], node))
    for trace in network.traces:
        start = _snap_to_nearest(np.array(trace.nodes[0]), all_nodes)
        end = _snap_to_nearest(np.array(trace.nodes[-1]), all_nodes)
        x_on_trace = []
        for xn in network.nodes_X:
            for seg in trace.segments:
                d, _ = _point_to_segment_distance_single(np.array(xn), seg.nodes)
                if d < 1e-6:
                    x_on_trace.append((_distance_along_trace(trace, np.array(xn)), xn))
                    break
        ordered = ([(0.0, start), (trace.polyline_length, end)] + extra[trace.trace_id]
                   + x_on_trace)
        ordered.sort(key=lambda t: t[0])
        for k in range(len(ordered) - 1):
            if ordered[k][1] != ordered[k + 1][1]:
                G.add_edge(ordered[k][1], ordered[k + 1][1], trace_id=trace.trace_id)
    return G


def _assert_identical(G_ref, G):
    assert list(G_ref.nodes(data=True)) == list(G.nodes(data=True))
    def edges(g):
        return sorted((tuple(sorted((u, v))), d["trace_id"]) for u, v, d in g.edges(data=True))
    assert edges(G_ref) == edges(G)


@pytest.mark.parametrize("snap_radius", [0.5, 1.0, 5.0])
def test_faults_lidar_graph_identical_to_reference(snap_radius):
    net = classify_nodes(load_node_file(FAULTS_FILE), snap_radius=snap_radius)
    _assert_identical(_build_graph_reference(net), build_graph(net))


def test_multi_crossing_and_shared_endpoint_identical():
    """A trace crossed several times, crossings on a vertex, a degenerate
    (zero-length) segment, and two traces sharing an endpoint."""
    coords = [
        np.array([[0.0, 5.0], [4.0, 5.0], [4.0, 5.0], [10.0, 5.0]]),   # zero-length segment
        np.array([[2.0, 0.0], [2.0, 10.0]]),
        np.array([[4.0, 0.0], [4.0, 10.0]]),                          # crosses on a vertex
        np.array([[7.0, 0.0], [8.0, 4.0], [7.0, 10.0]]),
        np.array([[10.0, 5.0], [12.0, 8.0]]),                         # shares an endpoint
    ]
    traces = [build_trace(c, trace_id=i) for i, c in enumerate(coords)]
    net = FractureNetwork(traces=traces, domain_area=120.0,
                          domain_bounds=(0.0, 12.0, 0.0, 10.0))
    net = classify_nodes(net, snap_radius=0.5)
    assert len(net.nodes_X) >= 3
    _assert_identical(_build_graph_reference(net), build_graph(net))


def test_no_x_nodes():
    traces = [build_trace(np.array([[0.0, 0.0], [1.0, 0.0]]), trace_id=0),
              build_trace(np.array([[0.0, 3.0], [1.0, 3.0]]), trace_id=1)]
    net = classify_nodes(FractureNetwork(traces=traces, domain_area=3.0,
                                         domain_bounds=(0.0, 1.0, 0.0, 3.0)))
    _assert_identical(_build_graph_reference(net), build_graph(net))
