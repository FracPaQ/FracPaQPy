"""Tests for fracpaqpy.core.io and data_model integration."""

import os
import numpy as np
import pytest

from fracpaqpy.core.io import load_node_file, load_svg_file


DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
FAULTS_FILE = os.path.join(DATA_DIR, 'Faults_LiDAR.txt')


@pytest.fixture
def faults_network():
    return load_node_file(FAULTS_FILE)


class TestLoadNodeFile:
    def test_loads_214_traces(self, faults_network):
        assert faults_network.n_traces == 214

    def test_origin_normalised(self, faults_network):
        """Coordinates should be normalised so min x and min y are 0."""
        all_nodes = np.vstack([t.nodes for t in faults_network.traces])
        assert all_nodes[:, 0].min() == pytest.approx(0.0)
        assert all_nodes[:, 1].min() == pytest.approx(0.0)

    def test_domain_bounds(self, faults_network):
        xmin, xmax, ymin, ymax = faults_network.domain_bounds
        assert xmin == pytest.approx(0.0)
        assert ymin == pytest.approx(0.0)
        assert xmax > 0
        assert ymax > 0

    def test_domain_area_positive(self, faults_network):
        assert faults_network.domain_area > 0


class TestAngleConvention:
    def test_angles_in_range(self, faults_network):
        """All segment angles must be in [0, 180)."""
        for trace in faults_network.traces:
            for seg in trace.segments:
                assert 0.0 <= seg.angle < 180.0, (
                    f"trace {trace.trace_id} seg {seg.segment_id}: "
                    f"angle={seg.angle}"
                )

    def test_mean_angle_in_range(self, faults_network):
        for trace in faults_network.traces:
            assert 0.0 <= trace.mean_angle < 180.0


class TestLengths:
    def test_chord_vs_polyline(self, faults_network):
        """For multi-segment traces, polyline_length >= chord_length."""
        for trace in faults_network.traces:
            assert trace.polyline_length >= trace.chord_length - 1e-10

    def test_multi_segment_chord_differs(self, faults_network):
        """At least some multi-segment traces should have polyline > chord."""
        multi = [t for t in faults_network.traces if len(t.segments) > 1]
        assert len(multi) > 0, "No multi-segment traces found"
        differs = [
            t for t in multi
            if abs(t.polyline_length - t.chord_length) > 1e-6
        ]
        assert len(differs) > 0, "No trace has polyline != chord"

    def test_all_lengths_positive(self, faults_network):
        for trace in faults_network.traces:
            assert trace.chord_length > 0
            assert trace.polyline_length > 0
            for seg in trace.segments:
                assert seg.length > 0


class TestCentroid:
    def test_centroid_within_bounds(self, faults_network):
        xmin, xmax, ymin, ymax = faults_network.domain_bounds
        for trace in faults_network.traces:
            cx, cy = trace.centroid
            assert xmin <= cx <= xmax, f"trace {trace.trace_id} centroid x out of bounds"
            assert ymin <= cy <= ymax, f"trace {trace.trace_id} centroid y out of bounds"

    def test_centroid_is_length_weighted(self):
        """For an L-shaped trace, centroid should NOT be the midpoint of endpoints."""
        from fracpaqpy.core.data_model import build_trace
        # Long horizontal + short vertical
        nodes = np.array([[0, 0], [10, 0], [10, 1]])
        trace = build_trace(nodes, trace_id=0)
        # Simple midpoint of endpoints would be (5, 0.5)
        # Length-weighted should be close to (5, 0) since horizontal segment dominates
        assert trace.centroid[0] == pytest.approx(5.0, abs=0.5)
        assert trace.centroid[1] < 0.3  # pulled toward horizontal


# ---------------------------------------------------------------------------
# Y-down coordinate correction (y_is_north parameter)
# ---------------------------------------------------------------------------

class TestYIsNorthParameter:
    """Test the y_is_north parameter for handling screen vs geographic coords."""

    def test_default_is_y_down(self):
        """load_node_file defaults to y_is_north=False (screen/MATLAB coords)."""
        net = load_node_file(FAULTS_FILE)
        # Should still produce valid angles in [0, 180)
        for trace in net.traces:
            for seg in trace.segments:
                assert 0.0 <= seg.angle < 180.0

    def test_y_is_north_true_matches_legacy(self):
        """y_is_north=True should give raw geometric angles (no correction)."""
        from fracpaqpy.core.data_model import build_trace
        # NE-pointing segment in Y-up coords: dx=1, dy=1 → atan2(1,1) = 45°
        nodes = np.array([[0, 0], [1, 1]])
        trace = build_trace(nodes, trace_id=0, y_is_north=True)
        assert trace.segments[0].angle == pytest.approx(45.0, abs=0.1)

    def test_y_down_correction(self):
        """y_is_north=False should apply 180-angle correction."""
        from fracpaqpy.core.data_model import build_trace
        # Same segment, but now Y-down: raw angle is 45°, corrected = 180-45 = 135°
        nodes = np.array([[0, 0], [1, 1]])
        trace_raw = build_trace(nodes, trace_id=0, y_is_north=True)
        trace_corrected = build_trace(nodes, trace_id=0, y_is_north=False)
        raw_angle = trace_raw.segments[0].angle
        corrected_angle = trace_corrected.segments[0].angle
        assert corrected_angle == pytest.approx(180.0 - raw_angle, abs=0.1)

    def test_correction_preserves_range(self):
        """Corrected angles should still be in [0, 180)."""
        from fracpaqpy.core.data_model import build_trace
        test_cases = [
            [[0, 0], [1, 0]],   # due east: 90° → 90°
            [[0, 0], [0, 1]],   # due north: 0° → 180→0°
            [[0, 0], [1, 1]],   # NE: 45° → 135°
            [[0, 0], [-1, 1]],  # NW: 135° → 45°
        ]
        for coords in test_cases:
            trace = build_trace(np.array(coords), trace_id=0, y_is_north=False)
            angle = trace.segments[0].angle
            assert 0.0 <= angle < 180.0, f"Corrected angle {angle} out of range"

    def test_y_down_angles_differ_from_y_up(self):
        """Angles should differ between y_is_north=True and False (except 90°)."""
        net_up = load_node_file(FAULTS_FILE, y_is_north=True)
        net_down = load_node_file(FAULTS_FILE, y_is_north=False)
        # Collect all angles
        angles_up = [s.angle for t in net_up.traces for s in t.segments]
        angles_down = [s.angle for t in net_down.traces for s in t.segments]
        # Most angles should differ (except those near 90° where 180-90=90)
        n_differ = sum(abs(a - b) > 0.1 for a, b in zip(angles_up, angles_down))
        assert n_differ > len(angles_up) * 0.5, \
            "Most angles should change with y_is_north correction"

    def test_due_east_unchanged(self):
        """90° angles should be the same regardless of y_is_north."""
        from fracpaqpy.core.data_model import build_trace
        nodes = np.array([[0, 0], [1, 0]])  # due east → 90°
        trace_up = build_trace(nodes, trace_id=0, y_is_north=True)
        trace_down = build_trace(nodes, trace_id=0, y_is_north=False)
        assert trace_up.segments[0].angle == pytest.approx(90.0, abs=0.1)
        assert trace_down.segments[0].angle == pytest.approx(90.0, abs=0.1)


# =========================================================================
# Tests: load_svg_file
# =========================================================================

class TestLoadSvgFile:

    @pytest.fixture
    def simple_svg(self, tmp_path):
        svg = tmp_path / "traces.svg"
        svg.write_text(
            '<?xml version="1.0"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" width="200" height="200">\n'
            '  <line x1="10" y1="20" x2="50" y2="60" stroke="#000"/>\n'
            '  <polyline points="100,10 120,30 140,10" stroke="#FF0000"/>\n'
            '  <path d="M 0 0 L 80 80" stroke="#0000FF"/>\n'
            '</svg>\n'
        )
        return svg

    def test_returns_network(self, simple_svg):
        net = load_svg_file(simple_svg)
        from fracpaqpy.core.data_model import FractureNetwork
        assert isinstance(net, FractureNetwork)

    def test_correct_trace_count(self, simple_svg):
        net = load_svg_file(simple_svg)
        assert len(net.traces) == 3

    def test_normalised_to_origin(self, simple_svg):
        net = load_svg_file(simple_svg)
        all_nodes = np.vstack([t.nodes for t in net.traces])
        assert all_nodes[:, 0].min() == pytest.approx(0.0)
        assert all_nodes[:, 1].min() == pytest.approx(0.0)

    def test_domain_bounds_set(self, simple_svg):
        net = load_svg_file(simple_svg)
        assert net.domain_bounds is not None
        assert net.domain_area is not None
        assert net.domain_area > 0

    def test_segments_created(self, simple_svg):
        net = load_svg_file(simple_svg)
        # line → 1 seg, polyline → 2 segs, path → 1 seg = 4 total
        assert net.n_segments == 4

    def test_multi_node_trace(self, simple_svg):
        net = load_svg_file(simple_svg)
        # polyline has 3 nodes → 2 segments
        polyline_trace = [t for t in net.traces if len(t.segments) == 2]
        assert len(polyline_trace) == 1

    def test_empty_svg(self, tmp_path):
        svg = tmp_path / "empty.svg"
        svg.write_text('<svg xmlns="http://www.w3.org/2000/svg"></svg>')
        net = load_svg_file(svg)
        assert len(net.traces) == 0

    def test_merges_colours(self, tmp_path):
        svg = tmp_path / "colours.svg"
        svg.write_text(
            '<?xml version="1.0"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg">\n'
            '  <line x1="0" y1="0" x2="10" y2="10" stroke="#FF0000"/>\n'
            '  <line x1="20" y1="0" x2="30" y2="10" stroke="#0000FF"/>\n'
            '</svg>\n'
        )
        net = load_svg_file(svg)
        assert len(net.traces) == 2  # merged, not separated


# =========================================================================
# Tests: scale parameter
# =========================================================================

class TestScaleParameter:

    def test_node_file_scale_doubles_lengths(self):
        net1 = load_node_file(FAULTS_FILE, scale=1.0)
        net2 = load_node_file(FAULTS_FILE, scale=2.0)
        L1 = net1.traces[0].polyline_length
        L2 = net2.traces[0].polyline_length
        assert L2 == pytest.approx(L1 * 2.0, rel=1e-10)

    def test_node_file_scale_quadruples_area(self):
        net1 = load_node_file(FAULTS_FILE, scale=1.0)
        net2 = load_node_file(FAULTS_FILE, scale=2.0)
        assert net2.domain_area == pytest.approx(net1.domain_area * 4.0, rel=1e-10)

    def test_node_file_scale_doubles_bounds(self):
        net1 = load_node_file(FAULTS_FILE, scale=1.0)
        net2 = load_node_file(FAULTS_FILE, scale=2.0)
        xmin1, xmax1, ymin1, ymax1 = net1.domain_bounds
        xmin2, xmax2, ymin2, ymax2 = net2.domain_bounds
        assert xmax2 == pytest.approx(xmax1 * 2.0, rel=1e-10)
        assert ymax2 == pytest.approx(ymax1 * 2.0, rel=1e-10)

    def test_node_file_scale_preserves_angles(self):
        net1 = load_node_file(FAULTS_FILE, scale=1.0)
        net2 = load_node_file(FAULTS_FILE, scale=3.5)
        for t1, t2 in zip(net1.traces, net2.traces):
            for s1, s2 in zip(t1.segments, t2.segments):
                assert s1.angle == pytest.approx(s2.angle, abs=1e-10)

    def test_node_file_default_scale_is_one(self):
        net1 = load_node_file(FAULTS_FILE)
        net2 = load_node_file(FAULTS_FILE, scale=1.0)
        assert net1.domain_area == pytest.approx(net2.domain_area)

    def test_svg_scale_doubles_lengths(self, tmp_path):
        svg = tmp_path / "scale_test.svg"
        svg.write_text(
            '<?xml version="1.0"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg">\n'
            '  <line x1="0" y1="0" x2="100" y2="0" stroke="#000"/>\n'
            '</svg>\n'
        )
        net1 = load_svg_file(svg, scale=1.0)
        net2 = load_svg_file(svg, scale=0.5)
        L1 = net1.traces[0].segments[0].length
        L2 = net2.traces[0].segments[0].length
        assert L2 == pytest.approx(L1 * 0.5, rel=1e-10)

    def test_svg_scale_preserves_angles(self, tmp_path):
        svg = tmp_path / "angle_test.svg"
        svg.write_text(
            '<?xml version="1.0"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg">\n'
            '  <line x1="0" y1="0" x2="50" y2="50" stroke="#000"/>\n'
            '</svg>\n'
        )
        net1 = load_svg_file(svg, scale=1.0)
        net2 = load_svg_file(svg, scale=10.0)
        assert net1.traces[0].segments[0].angle == pytest.approx(
            net2.traces[0].segments[0].angle, abs=1e-10
        )
