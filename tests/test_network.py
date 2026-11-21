"""Tests for fracpaqpy.analysis.network — I/Y/X node classification."""

import os
import numpy as np
import networkx as nx
import pytest

from fracpaqpy.core.io import load_node_file
from fracpaqpy.core.data_model import FractureNetwork, build_trace
from fracpaqpy.analysis.network import (
    classify_nodes,
    connectivity_fractions,
    build_graph,
    build_dual_graph,
    topology_metrics,
    compare_with_random,
    export_graph_metrics,
    _point_to_segments_distance,
    _deduplicate_points,
    _remove_boundary_nodes,
)


DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
FAULTS_FILE = os.path.join(DATA_DIR, 'Faults_LiDAR.txt')


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def faults_network():
    """Load and classify the primary test dataset."""
    net = load_node_file(FAULTS_FILE)
    classify_nodes(net, snap_radius=1.0)
    return net


def _make_network(traces_nodes):
    """Build a FractureNetwork from a list of (N,2) node arrays."""
    traces = [build_trace(np.array(nodes), trace_id=i)
              for i, nodes in enumerate(traces_nodes)]
    all_coords = np.vstack([t.nodes for t in traces])
    xmin, ymin = all_coords[:, 0].min(), all_coords[:, 1].min()
    xmax, ymax = all_coords[:, 0].max(), all_coords[:, 1].max()
    return FractureNetwork(
        traces=traces,
        domain_area=(xmax - xmin) * (ymax - ymin),
        domain_bounds=(xmin, xmax, ymin, ymax),
    )


# ---------------------------------------------------------------------------
# Synthetic geometry tests
# ---------------------------------------------------------------------------

class TestXNodeDetection:
    """X-nodes: two traces crossing at interior points."""

    def test_simple_cross(self):
        """Two traces forming an X — should produce exactly 1 X-node."""
        net = _make_network([
            [[0, 5], [10, 5]],   # horizontal
            [[5, 0], [5, 10]],   # vertical
        ])
        classify_nodes(net, snap_radius=0.5)
        assert len(net.nodes_X) == 1
        # Intersection at (5, 5)
        x, y = net.nodes_X[0]
        assert x == pytest.approx(5.0, abs=1e-6)
        assert y == pytest.approx(5.0, abs=1e-6)

    def test_no_crossing_parallel(self):
        """Two parallel traces — no X-nodes."""
        net = _make_network([
            [[0, 0], [10, 0]],
            [[0, 5], [10, 5]],
        ])
        classify_nodes(net, snap_radius=0.5)
        assert len(net.nodes_X) == 0

    def test_no_crossing_separate(self):
        """Two non-intersecting traces — no X-nodes."""
        net = _make_network([
            [[0, 0], [5, 0]],
            [[6, 0], [10, 0]],
        ])
        classify_nodes(net, snap_radius=0.5)
        assert len(net.nodes_X) == 0

    def test_multiple_crossings(self):
        """One trace crossing two others — 2 X-nodes."""
        net = _make_network([
            [[0, 5], [20, 5]],    # horizontal
            [[5, 0], [5, 10]],    # vertical at x=5
            [[15, 0], [15, 10]],  # vertical at x=15
        ])
        classify_nodes(net, snap_radius=0.5)
        assert len(net.nodes_X) == 2

    def test_crossing_at_trace_endpoint_is_not_x_node(self):
        """If one trace ends exactly where another's interior is, it's Y not X."""
        net = _make_network([
            [[0, 5], [10, 5]],   # horizontal
            [[5, 0], [5, 5]],    # vertical ending at intersection
        ])
        classify_nodes(net, snap_radius=1.0)
        # The vertical trace ends at (5,5) which is on the horizontal trace
        # → Y-node, not X-node
        assert len(net.nodes_X) == 0
        assert len(net.nodes_Y) >= 1


class TestYNodeDetection:
    """Y-nodes: trace endpoints within snap_radius of another trace."""

    def test_t_junction(self):
        """One trace ending at another's interior — classic T-junction."""
        net = _make_network([
            [[0, 5], [10, 5]],   # horizontal
            [[5, 0], [5, 4.5]],  # vertical, ending 0.5 units from horizontal
        ])
        classify_nodes(net, snap_radius=1.0)
        assert len(net.nodes_Y) >= 1
        assert len(net.nodes_X) == 0

    def test_endpoint_to_endpoint(self):
        """Two traces meeting tip-to-tip — both classified as Y."""
        net = _make_network([
            [[0, 0], [5, 0]],
            [[5.5, 0], [10, 0]],  # 0.5 units gap
        ])
        classify_nodes(net, snap_radius=1.0)
        # The two close endpoints should both be Y
        assert len(net.nodes_Y) >= 1

    def test_beyond_snap_radius(self):
        """Endpoint too far from any trace — should be I-node."""
        net = _make_network([
            [[0, 0], [10, 0]],
            [[0, 5], [10, 5]],  # 5 units away
        ])
        classify_nodes(net, snap_radius=1.0)
        assert len(net.nodes_Y) == 0
        assert len(net.nodes_I) == 4  # all 4 endpoints isolated


class TestINodeDetection:
    """I-nodes: isolated endpoints."""

    def test_all_isolated(self):
        """Two well-separated traces — all endpoints I."""
        net = _make_network([
            [[0, 0], [5, 0]],
            [[20, 20], [25, 20]],
        ])
        classify_nodes(net, snap_radius=1.0)
        assert len(net.nodes_I) == 4
        assert len(net.nodes_Y) == 0
        assert len(net.nodes_X) == 0

    def test_single_trace(self):
        """A single trace — both endpoints are I-nodes."""
        net = _make_network([
            [[0, 0], [10, 5]],
        ])
        classify_nodes(net, snap_radius=1.0)
        assert len(net.nodes_I) == 2
        assert len(net.nodes_Y) == 0
        assert len(net.nodes_X) == 0


# ---------------------------------------------------------------------------
# Boundary censoring
# ---------------------------------------------------------------------------

class TestOvershoot:
    """An abutment traced slightly too long (an overshoot within the snap
    radius) is one Y-node, exactly like an undershoot -- not an X-node plus a
    Y-node (Roberto, 2026-11-20, following FracPaQ 2.8 Figs 26-27)."""

    A = [[0, 10], [20, 10]]

    def _counts(self, b, snap=1.0):
        net = classify_nodes(_make_network([self.A, b]), snap_radius=snap)
        return len(net.nodes_I), len(net.nodes_Y), len(net.nodes_X)

    def test_undershoot_and_overshoot_agree(self):
        undershoot = self._counts([[10, 0], [10, 9.5]])
        exact = self._counts([[10, 0], [10, 10]])
        overshoot = self._counts([[10, 0], [10, 10.5]])
        assert undershoot == exact == overshoot == (3, 1, 0)

    def test_overshoot_beyond_snap_radius_is_a_crossing(self):
        assert self._counts([[10, 0], [10, 13]]) == (4, 0, 1)

    def test_full_crossing_is_kept(self):
        assert self._counts([[10, 0], [10, 20]]) == (4, 0, 1)

    def test_oblique_overshoot(self):
        # crosses A at (10, 10); the tip is 0.6 beyond A, 0.8 along the trace
        assert self._counts([[4, 0], [12, 10.6]]) == (3, 1, 0)

    def test_two_segment_tail_within_snap_radius(self):
        assert self._counts([[10, 0], [10, 10.4], [11, 10.6]]) == (3, 1, 0)

    def test_crossing_kept_when_trace_ends_near_a_elsewhere(self):
        # crosses A at (10, 10), then comes back to end 0.5 above A at x = 18:
        # the end is a Y-node, but the tail is far from A, so the crossing stays.
        assert self._counts([[10, 0], [10, 15], [18, 15], [18, 10.5]]) == (3, 1, 1)

    def test_dual_graph_calls_overshoot_a_y_connection(self):
        net = _make_network([self.A, [[10, 0], [10, 10.5]]])
        G = build_dual_graph(net, snap_radius=1.0)
        assert [d["connection_type"] for *_, d in G.edges(data=True)] == ["Y"]

    def test_dual_graph_keeps_x_for_long_overshoot(self):
        net = _make_network([self.A, [[10, 0], [10, 13]]])
        G = build_dual_graph(net, snap_radius=1.0)
        assert [d["connection_type"] for *_, d in G.edges(data=True)] == ["X"]


class TestBoundaryCensoring:
    def test_censored_removes_boundary_i_nodes(self):
        """I-nodes on domain edge should be removed when censored=True."""
        net = _make_network([
            [[0, 0], [5, 5]],      # start at (0,0) = on boundary
            [[10, 10], [15, 15]],   # interior, not on boundary
        ])
        classify_nodes(net, snap_radius=0.5, censored=True)
        # (0,0) is on xmin=0 and ymin=0, should be removed
        for node in net.nodes_I:
            assert not (node[0] == pytest.approx(0.0) and
                        node[1] == pytest.approx(0.0))

    def test_uncensored_keeps_boundary_i_nodes(self):
        """Boundary I-nodes should be kept when censored=False."""
        net = _make_network([
            [[0, 0], [5, 5]],
            [[10, 10], [15, 15]],
        ])
        classify_nodes(net, snap_radius=0.5, censored=False)
        # (0,0) should still be present
        boundary = [n for n in net.nodes_I
                    if abs(n[0]) < 1e-6 and abs(n[1]) < 1e-6]
        assert len(boundary) == 1

    def test_censored_default_is_false(self):
        """Default censored=False preserves all I-nodes."""
        net1 = _make_network([[[0, 0], [5, 5]], [[10, 10], [15, 15]]])
        net2 = _make_network([[[0, 0], [5, 5]], [[10, 10], [15, 15]]])
        classify_nodes(net1, snap_radius=0.5)
        classify_nodes(net2, snap_radius=0.5, censored=False)
        assert len(net1.nodes_I) == len(net2.nodes_I)

    # Boundary band (2026-11-21): box 0-100 x 0-100 set by the first trace
    BAND_TRACES = [
        [[0, 0], [100, 100]],        # both ends exactly on the box
        [[3, 50], [20, 50]],         # start 3 from xmin
        [[50, 96], [50, 80]],        # start 4 from ymax
        [[60, 30], [70, 20]],        # interior, off the diagonal
    ]

    @pytest.mark.parametrize("tol, n_removed", [(0.0, 2), (3.0, 3), (4.0, 4), (10.0, 4)])
    def test_boundary_tolerance(self, tol, n_removed):
        net = classify_nodes(_make_network(self.BAND_TRACES), snap_radius=0.5,
                             censored=True, boundary_tolerance=tol)
        assert len(net.nodes_censored) == n_removed
        assert len(net.nodes_I) + len(net.nodes_censored) == 8

    def test_tolerance_ignored_without_censoring(self):
        net = classify_nodes(_make_network(self.BAND_TRACES), snap_radius=0.5,
                             boundary_tolerance=10.0)
        assert net.nodes_censored == [] and len(net.nodes_I) == 8

    def test_negative_tolerance_rejected(self):
        with pytest.raises(ValueError):
            classify_nodes(_make_network(self.BAND_TRACES), censored=True,
                           boundary_tolerance=-1.0)

    def test_band_scale_invariant(self):
        for scale in (0.01, 7.3):
            net = classify_nodes(_scaled(self.BAND_TRACES, scale), snap_radius=0.5 * scale,
                                 censored=True, boundary_tolerance=3.0 * scale)
            assert len(net.nodes_censored) == 3

    def test_censored_ends_stay_in_primal_graph(self):
        """Censored ends are kept (censored=True) instead of being snapped onto
        another node: Faults_LiDAR keeps the 134 components of the dual graph."""
        net = classify_nodes(load_node_file(FAULTS_FILE), snap_radius=1.0, censored=True)
        G = build_graph(net)
        marked = [n for n, d in G.nodes(data=True) if d.get('censored')]
        assert sorted(marked) == sorted(net.nodes_censored) and len(marked) == 4
        assert nx.number_connected_components(G) == 134

    def test_node_map_draws_censored(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fracpaqpy.plotting.node_map import plot_node_map
        net = classify_nodes(_make_network(self.BAND_TRACES), snap_radius=0.5,
                             censored=True, boundary_tolerance=4.0)
        fig, ax = plot_node_map(net)
        labels = [t.get_text() for t in ax.get_legend().get_texts()]
        assert "censored (4)" in labels
        plt.close(fig)


# ---------------------------------------------------------------------------
# Connectivity fractions
# ---------------------------------------------------------------------------

class TestConnectivityFractions:
    def test_fractions_sum_to_one(self, faults_network):
        f = connectivity_fractions(faults_network)
        assert f['CI'] + f['CY'] + f['CX'] == pytest.approx(1.0)

    def test_counts_match_node_lists(self, faults_network):
        f = connectivity_fractions(faults_network)
        assert f['nI'] == len(faults_network.nodes_I)
        assert f['nY'] == len(faults_network.nodes_Y)
        assert f['nX'] == len(faults_network.nodes_X)

    def test_empty_network(self):
        net = FractureNetwork()
        f = connectivity_fractions(net)
        assert f['CI'] == 0.0
        assert f['CY'] == 0.0
        assert f['CX'] == 0.0

    def test_all_isolated_fractions(self):
        """Network with no connections → CI=1, CY=CX=0."""
        net = _make_network([
            [[0, 0], [5, 0]],
            [[20, 20], [25, 20]],
        ])
        classify_nodes(net, snap_radius=0.5)
        f = connectivity_fractions(net)
        assert f['CI'] == pytest.approx(1.0)
        assert f['CY'] == pytest.approx(0.0)
        assert f['CX'] == pytest.approx(0.0)


# ---------------------------------------------------------------------------
# Faults_LiDAR.txt reference values
# ---------------------------------------------------------------------------

class TestFaultsLiDARReference:
    """Cross-check against known reference values for Faults_LiDAR.txt."""

    def test_node_counts(self, faults_network):
        assert len(faults_network.nodes_I) == 286
        # one Y-node per trace end (default since 2026-11-21): every end is
        # an I- or a Y-node, so I + Y = 2 x 214 traces
        assert len(faults_network.nodes_Y) == 142
        assert len(faults_network.nodes_I) + len(faults_network.nodes_Y) == 2 * 214
        # All 9 crossings found geometrically are overshoots within the snap
        # radius (2026-11-20 rule): none is an X-node.
        assert len(faults_network.nodes_X) == 0

    def test_connectivity_fractions(self, faults_network):
        f = connectivity_fractions(faults_network)
        assert f['CI'] == pytest.approx(0.668, abs=0.001)
        assert f['CY'] == pytest.approx(0.332, abs=0.001)
        assert f['CX'] == 0.0

    def test_merged_y_count(self):
        """The rule before 2026-11-21 (as MATLAB getConnectivity.m)."""
        net = classify_nodes(load_node_file(FAULTS_FILE), snap_radius=1.0,
                             y_count="merged")
        assert (len(net.nodes_I), len(net.nodes_Y), len(net.nodes_X)) == (286, 95, 0)
        f = connectivity_fractions(net)
        assert f['CI'] == pytest.approx(0.751, abs=0.001)
        assert f['CY'] == pytest.approx(0.249, abs=0.001)

    def test_per_end_identity_at_every_radius(self):
        for sr in [0.0, 0.5, 1.0, 5.0, 20.0]:
            net = classify_nodes(load_node_file(FAULTS_FILE), snap_radius=sr)
            assert len(net.nodes_I) + len(net.nodes_Y) == 2 * 214

    def test_per_end_y_grows_with_radius(self):
        ys = [len(classify_nodes(load_node_file(FAULTS_FILE), snap_radius=sr).nodes_Y)
              for sr in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0]]
        assert ys == sorted(ys)

    def test_bad_y_count(self):
        with pytest.raises(ValueError):
            classify_nodes(load_node_file(FAULTS_FILE), y_count="pairs")

    def test_x_nodes_only_lose_overshoots_as_snap_radius_grows(self):
        """The 9 geometric crossings of Faults_LiDAR are all overshoots: one
        is longer than 0.5, the others are within 0.5 of the crossed trace."""
        x_counts = []
        for sr in [0.0, 0.5, 1.0, 2.0, 5.0]:
            net = load_node_file(FAULTS_FILE)
            classify_nodes(net, snap_radius=sr)
            x_counts.append(len(net.nodes_X))
        assert x_counts == [9, 1, 0, 0, 0]

    def test_censored_removes_four_i_nodes(self):
        net = load_node_file(FAULTS_FILE)
        classify_nodes(net, snap_radius=1.0, censored=True)
        assert len(net.nodes_I) == 282


# ---------------------------------------------------------------------------
# Graph construction
# ---------------------------------------------------------------------------

class TestBuildGraph:
    def test_graph_node_count(self, faults_network):
        G = build_graph(faults_network)
        # 286 I + 113 Y: the 142 Y ends lie at 113 distinct points (tips that
        # meet exactly share one graph node, keyed by (x, y))
        assert G.number_of_nodes() == 399

    def test_all_nodes_have_type(self, faults_network):
        G = build_graph(faults_network)
        for _, data in G.nodes(data=True):
            assert 'type' in data
            assert data['type'] in ('I', 'Y', 'X')

    def test_node_type_counts(self, faults_network):
        G = build_graph(faults_network)
        types = [d['type'] for _, d in G.nodes(data=True)]
        assert types.count('I') == 286
        assert types.count('Y') == 113
        assert types.count('X') == 0

    def test_graph_stored_on_network(self, faults_network):
        G = build_graph(faults_network)
        assert faults_network.graph is G

    def test_simple_cross_graph(self):
        """Two crossing traces → graph with 4 I-nodes, 1 X-node, 6 edges."""
        net = _make_network([
            [[0, 5], [10, 5]],
            [[5, 0], [5, 10]],
        ])
        classify_nodes(net, snap_radius=0.5)
        G = build_graph(net)
        assert G.number_of_nodes() == 5  # 4 I + 1 X
        assert G.number_of_edges() == 4  # each trace split into 2 edges by X

    def test_t_junction_connects_traces(self):
        """A trace ending on another one's interior (Y) splits it into two
        branches: 3 I + 1 Y nodes, 3 edges, one component (2026-11-21)."""
        net = _make_network([
            [[0, 5], [10, 5]],
            [[5, 0], [5, 4.6]],          # ends 0.4 short of the first trace
        ])
        classify_nodes(net, snap_radius=0.5)
        G = build_graph(net)
        assert G.number_of_nodes() == 4
        assert G.number_of_edges() == 3
        assert nx.number_connected_components(G) == 1
        y = [n for n, d in G.nodes(data=True) if d['type'] == 'Y']
        assert len(y) == 1 and G.degree(y[0]) == 3

    @pytest.mark.parametrize("y_count", ["per_end", "merged"])
    def test_components_match_dual_graph(self, y_count):
        """Primal and dual graphs connect the same traces (Faults_LiDAR: 134
        components; before Y-nodes were linked, the primal graph had 185)."""
        net = classify_nodes(load_node_file(FAULTS_FILE), snap_radius=1.0,
                             y_count=y_count)
        G = build_graph(net)
        D = build_dual_graph(net, snap_radius=1.0)
        assert nx.number_connected_components(G) == \
            nx.number_connected_components(D) == 134


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

class TestPointToSegmentsDistance:
    def test_point_on_segment(self):
        """Distance from a point on a segment should be ~0."""
        segs = np.array([[0, 0, 10, 0]])
        d, p = _point_to_segments_distance(np.array([5, 0]), segs)
        assert d[0] == pytest.approx(0.0, abs=1e-10)
        assert p[0] == pytest.approx(0.5, abs=1e-10)

    def test_point_perpendicular(self):
        """Distance from a point perpendicular to a segment."""
        segs = np.array([[0, 0, 10, 0]])
        d, p = _point_to_segments_distance(np.array([5, 3]), segs)
        assert d[0] == pytest.approx(3.0, abs=1e-10)
        assert p[0] == pytest.approx(0.5, abs=1e-10)

    def test_point_beyond_endpoint(self):
        """Point beyond segment end — closest point is at endpoint."""
        segs = np.array([[0, 0, 10, 0]])
        d, p = _point_to_segments_distance(np.array([15, 0]), segs)
        assert d[0] == pytest.approx(5.0, abs=1e-10)
        assert p[0] == pytest.approx(1.0)

    def test_multiple_segments(self):
        """Vectorised distance to multiple segments."""
        segs = np.array([
            [0, 0, 10, 0],
            [0, 0, 0, 10],
        ])
        d, p = _point_to_segments_distance(np.array([5, 5]), segs)
        assert d[0] == pytest.approx(5.0, abs=1e-10)  # perpendicular to horizontal
        assert d[1] == pytest.approx(5.0, abs=1e-10)  # perpendicular to vertical


class TestDeduplicatePoints:
    def test_no_duplicates(self):
        pts = [(0, 0), (10, 10), (20, 20)]
        unique, idx = _deduplicate_points(pts, tol=1e-6)
        assert len(unique) == 3

    def test_removes_duplicate(self):
        pts = [(0, 0), (0.0001, 0.0001), (10, 10)]
        unique, idx = _deduplicate_points(pts, tol=0.001)
        assert len(unique) == 2

    def test_empty_list(self):
        unique, idx = _deduplicate_points([], tol=1e-6)
        assert unique == []
        assert idx == []


class TestRemoveBoundaryNodes:
    def test_removes_boundary(self):
        nodes = [(0, 5), (5, 0), (5, 10), (10, 5), (5, 5)]
        bounds = (0, 10, 0, 10)
        filtered = _remove_boundary_nodes(nodes, bounds)
        assert (5, 5) in filtered
        assert len(filtered) == 1  # only interior point survives

    def test_keeps_interior(self):
        nodes = [(5, 5), (3, 7)]
        bounds = (0, 10, 0, 10)
        filtered = _remove_boundary_nodes(nodes, bounds)
        assert len(filtered) == 2


# ---------------------------------------------------------------------------
# Dual graph construction
# ---------------------------------------------------------------------------

class TestBuildDualGraph:
    def test_simple_cross_dual(self):
        """Two crossing traces → 2 dual nodes connected by 1 X-type edge."""
        net = _make_network([
            [[0, 5], [10, 5]],
            [[5, 0], [5, 10]],
        ])
        G = build_dual_graph(net, snap_radius=0.5)
        assert G.number_of_nodes() == 2
        assert G.number_of_edges() == 1
        # Edge should be X-type
        for _, _, data in G.edges(data=True):
            assert data['connection_type'] == 'X'

    def test_t_junction_dual(self):
        """T-junction → 2 dual nodes connected by 1 Y-type edge."""
        net = _make_network([
            [[0, 5], [10, 5]],
            [[5, 0], [5, 4.5]],  # ends 0.5 from horizontal
        ])
        G = build_dual_graph(net, snap_radius=1.0)
        assert G.number_of_nodes() == 2
        assert G.number_of_edges() == 1
        for _, _, data in G.edges(data=True):
            assert data['connection_type'] == 'Y'

    def test_isolated_traces_dual(self):
        """Two separate traces → 2 nodes, 0 edges."""
        net = _make_network([
            [[0, 0], [5, 0]],
            [[20, 20], [25, 20]],
        ])
        G = build_dual_graph(net, snap_radius=1.0)
        assert G.number_of_nodes() == 2
        assert G.number_of_edges() == 0

    def test_dual_node_attributes(self):
        """Dual nodes should carry trace attributes."""
        net = _make_network([
            [[0, 0], [10, 0]],
            [[20, 0], [30, 0]],
        ])
        G = build_dual_graph(net, snap_radius=0.5)
        for _, data in G.nodes(data=True):
            assert 'polyline_length' in data
            assert 'mean_angle' in data
            assert 'n_segments' in data
            assert 'centroid_x' in data
            assert 'centroid_y' in data

    def test_empty_network_dual(self):
        """Empty network → empty dual graph."""
        net = FractureNetwork()
        G = build_dual_graph(net)
        assert G.number_of_nodes() == 0
        assert G.number_of_edges() == 0


class TestDualGraphFaultsLiDAR:
    """Reference values for dual graph on Faults_LiDAR.txt."""

    def test_dual_node_count(self):
        net = load_node_file(FAULTS_FILE)
        G = build_dual_graph(net, snap_radius=1.0)
        assert G.number_of_nodes() == 214  # one per trace

    def test_dual_edge_count(self):
        net = load_node_file(FAULTS_FILE)
        G = build_dual_graph(net, snap_radius=1.0)
        assert G.number_of_edges() == 85


# ---------------------------------------------------------------------------
# Topology metrics
# ---------------------------------------------------------------------------

class TestTopologyMetrics:
    def test_empty_graph(self):
        G = nx.Graph()
        m = topology_metrics(G)
        assert m['n_nodes'] == 0
        assert m['n_edges'] == 0

    def test_single_edge(self):
        G = nx.Graph()
        G.add_edge(0, 1)
        m = topology_metrics(G)
        assert m['n_nodes'] == 2
        assert m['n_edges'] == 1
        assert m['max_degree'] == 1
        assert m['mean_degree'] == pytest.approx(1.0)
        assert m['n_components'] == 1
        assert m['largest_component_size'] == 2

    def test_triangle(self):
        """Complete graph K3 → clustering = 1.0."""
        G = nx.complete_graph(3)
        m = topology_metrics(G)
        assert m['clustering_coefficient'] == pytest.approx(1.0)
        assert m['n_components'] == 1

    def test_degree_distribution(self):
        G = nx.path_graph(4)  # 0-1-2-3: degrees 1,2,2,1
        m = topology_metrics(G)
        assert m['degree_distribution'][1] == 2
        assert m['degree_distribution'][2] == 2


# ---------------------------------------------------------------------------
# Null-model comparison
# ---------------------------------------------------------------------------

class TestCompareWithRandom:
    def test_returns_expected_keys(self):
        G = nx.cycle_graph(10)
        cmp = compare_with_random(G, n_rewire=5, n_random=5, seed=42)
        assert 'original' in cmp
        assert 'rewired' in cmp
        assert 'random' in cmp
        for model in cmp.values():
            assert 'clustering_coefficient' in model
            assert 'efficiency' in model

    def test_deterministic_with_seed(self):
        G = nx.cycle_graph(10)
        cmp1 = compare_with_random(G, n_rewire=10, n_random=10, seed=42)
        cmp2 = compare_with_random(G, n_rewire=10, n_random=10, seed=42)
        assert cmp1['random']['clustering_coefficient'] == \
               cmp2['random']['clustering_coefficient']


# ---------------------------------------------------------------------------
# Export graph metrics
# ---------------------------------------------------------------------------

class TestExportGraphMetrics:
    def test_export_creates_file(self, faults_network, tmp_path):
        outfile = str(tmp_path / 'metrics.txt')
        export_graph_metrics(faults_network, outfile, snap_radius=1.0,
                             n_rewire=5, n_random=5, seed=42)
        assert os.path.isfile(outfile)

    def test_export_contains_sections(self, faults_network, tmp_path):
        outfile = str(tmp_path / 'metrics.txt')
        export_graph_metrics(faults_network, outfile, snap_radius=1.0,
                             n_rewire=5, n_random=5, seed=42)
        with open(outfile) as f:
            text = f.read()
        assert 'I-Y-X NODE CLASSIFICATION' in text
        assert 'PRIMAL GRAPH' in text
        assert 'DUAL GRAPH' in text
        assert 'NULL-MODEL COMPARISON' in text
        assert 'SMALL-WORLD ASSESSMENT' in text


# ---------------------------------------------------------------------------
# Scale invariance (2026-11-21)
# ---------------------------------------------------------------------------

SCALES = [0.01, 0.03, 0.07, 0.1, 0.3, 0.7, 1.0, 1.1, 3.3, 7.3, 1000.0]


def _scaled(traces, scale):
    return _make_network([np.array(t, dtype=float) * scale for t in traces])


class TestScaleInvariance:
    """Node counts must not change when coordinates and snap radius are
    scaled together, even for endpoints exactly one snap radius away
    (pixel-grid data, e.g. Tile1_No_BG.svg)."""

    # 30 endpoints exactly 1 px from a vertical trace at x = 0
    TRACES = [[[0, 0], [0, 100]]] + [[[1, 3 * k + 1], [7, 3 * k + 2]]
                                     for k in range(30)]

    @pytest.mark.parametrize("scale", SCALES)
    def test_endpoint_at_exactly_snap_radius_is_Y(self, scale):
        net = classify_nodes(_scaled(self.TRACES, scale), snap_radius=1.0 * scale)
        assert len(net.nodes_Y) == 30
        assert len(net.nodes_I) == 2 + 30

    @pytest.mark.parametrize("scale", SCALES)
    def test_Y_nodes_exactly_snap_radius_apart_stay_separate(self, scale):
        traces = [[[0, 0], [0, 10]], [[1, 4], [5, 4]], [[1, 5], [5, 5]]]
        net = classify_nodes(_scaled(traces, scale), snap_radius=1.0 * scale,
                             y_count="merged")
        # all four tips are within 1 of another trace; (1,4)-(1,5) and
        # (5,4)-(5,5) are exactly 1 apart, so they stay four separate Y-nodes
        assert len(net.nodes_Y) == 4

    def test_coincident_endpoints_merge_with_zero_snap(self):
        # two tips meeting exactly at (5, 5): merged, one Y-node; per end, two
        traces = [[[0, 0], [5, 5]], [[5, 5], [10, 0]]]
        net = classify_nodes(_make_network(traces), snap_radius=0.0, y_count="merged")
        assert len(net.nodes_Y) == 1
        net = classify_nodes(_make_network(traces), snap_radius=0.0)
        assert len(net.nodes_Y) == 2

    def test_within_snap_helper(self):
        from fracpaqpy.analysis.network import _within_snap
        assert _within_snap(0.01 * 1.0000000000000002, 0.01)
        assert not _within_snap(0.0100001, 0.01)

    @pytest.mark.parametrize("name, scales", [
        ("Faults_LiDAR.txt", (1.0, 0.01, 1000.0)),
        ("Pirro2.txt", (1.0, 7.3)),      # an end lying on two traces at once
    ])
    def test_primal_graph_invariant(self, name, scales):
        """Same primal graph (nodes, edges, components, degrees) at every
        scale (2026-11-21: ties at trace ends and between two traces)."""
        path = os.path.join(os.path.dirname(__file__), "..", "input", name)
        if not os.path.exists(path):
            pytest.skip(f"input/{name} not available")
        sigs = []
        for scale in scales:
            G = build_graph(classify_nodes(load_node_file(path, scale=scale),
                                           snap_radius=scale))
            sigs.append((G.number_of_nodes(), G.number_of_edges(),
                         nx.number_connected_components(G),
                         sorted(d for _, d in G.degree())))
        assert all(sg == sigs[0] for sg in sigs)

    def test_tile1_svg_invariant(self):
        from fracpaqpy.core.io import load_svg_file
        path = os.path.join(os.path.dirname(__file__), "..", "input", "Tile1_No_BG.svg")
        if not os.path.exists(path):
            pytest.skip("input/Tile1_No_BG.svg not available")
        counts = []
        for scale in (1.0, 0.01):
            net = classify_nodes(load_svg_file(path, scale=scale), snap_radius=scale)
            counts.append((len(net.nodes_I), len(net.nodes_Y), len(net.nodes_X)))
        assert counts[0] == counts[1] == (4535, 1991, 3453)
