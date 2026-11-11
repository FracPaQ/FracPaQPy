"""
Tests for fracpaqpy.analysis.intensity_density

Covers:
- Grid setup geometry
- Endpoint-inside-circle counting (P20)
- Segment-circle intersection counting (P21)
- Full pipeline on synthetic and real data
"""

import numpy as np
import pytest

from fracpaqpy.core.data_model import (
    FractureNetwork,
    FractureSegment,
    FractureTrace,
    build_trace,
)
from fracpaqpy.analysis.intensity_density import (
    ScanCircleResult,
    _setup_scan_grid,
    _extract_segments,
    _scan_circle_counts,
    compute_intensity,
    suggest_radius,
)


# =========================================================================
# Helper: build a minimal network from segment endpoint pairs
# =========================================================================

def _make_network(segments_xy, bounds):
    """Build a FractureNetwork from a list of (x1,y1,x2,y2) tuples."""
    traces = []
    for i, (x1, y1, x2, y2) in enumerate(segments_xy):
        t = build_trace(np.array([[x1, y1], [x2, y2]]), trace_id=i)
        traces.append(t)
    net = FractureNetwork(
        traces=traces,
        domain_bounds=bounds,
        domain_area=(bounds[1] - bounds[0]) * (bounds[3] - bounds[2]),
    )
    return net


# =========================================================================
# Tests: _setup_scan_grid
# =========================================================================

class TestSetupScanGrid:
    """Grid setup mirrors MATLAB guiFracPaQ2Dpattern.m lines 68-100."""

    def test_square_domain(self):
        x, y, r = _setup_scan_grid(0, 100, 0, 100, n_circles=5)
        assert len(x) == 5
        assert len(y) == 5
        delta = 100.0 / 6  # (xmax - xmin) / (n + 1)
        assert r == pytest.approx(0.99 * delta / 2, rel=1e-10)

    def test_x_longer_than_y(self):
        """When X is the longer dimension, Y gets n_circles."""
        x, y, r = _setup_scan_grid(0, 200, 0, 100, n_circles=5)
        assert len(y) == 5
        y_delta = 100.0 / 6
        assert r == pytest.approx(0.99 * y_delta / 2, rel=1e-10)
        # X should have more circles than Y
        assert len(x) > len(y)

    def test_y_longer_than_x(self):
        """When Y is the longer dimension, X gets n_circles."""
        x, y, r = _setup_scan_grid(0, 100, 0, 200, n_circles=5)
        assert len(x) == 5
        x_delta = 100.0 / 6
        assert r == pytest.approx(0.99 * x_delta / 2, rel=1e-10)
        assert len(y) > len(x)

    def test_centres_are_evenly_spaced(self):
        x, y, r = _setup_scan_grid(0, 100, 0, 100, n_circles=4)
        dx = np.diff(x)
        dy = np.diff(y)
        np.testing.assert_allclose(dx, dx[0], atol=1e-12)
        np.testing.assert_allclose(dy, dy[0], atol=1e-12)

    def test_centres_inside_domain(self):
        x, y, r = _setup_scan_grid(10, 50, 20, 80, n_circles=6)
        assert np.all(x > 10) and np.all(x < 50)
        assert np.all(y > 20) and np.all(y < 80)

    def test_faults_lidar_grid(self):
        """Check grid dimensions for the actual Faults_LiDAR.txt domain."""
        # Domain: ~589.7 x 633.9, so X is shorter
        x, y, r = _setup_scan_grid(0, 589.733, 0, 633.936, n_circles=10)
        assert len(x) == 10
        assert len(y) == 10  # dy/dx ≈ 1.075 → same count
        assert r > 0


# =========================================================================
# Tests: _scan_circle_counts — synthetic geometries
# =========================================================================

class TestScanCircleCounts:
    """Test the counting logic for individual circles."""

    def test_segment_fully_inside(self):
        """Both endpoints inside → m=2, n=0."""
        p1 = np.array([[0.0, 0.0]])
        p2 = np.array([[1.0, 0.0]])
        n, m = _scan_circle_counts(0.5, 0.0, 10.0, p1, p2)
        assert m == 2
        assert n == 0

    def test_segment_fully_outside_no_crossing(self):
        """Both endpoints outside and segment doesn't cross → m=0, n=0."""
        p1 = np.array([[20.0, 0.0]])
        p2 = np.array([[30.0, 0.0]])
        n, m = _scan_circle_counts(0.0, 0.0, 5.0, p1, p2)
        assert m == 0
        assert n == 0

    def test_one_endpoint_inside(self):
        """One inside, one outside → m=1, n=1."""
        p1 = np.array([[0.0, 0.0]])   # inside circle at (0,0) r=5
        p2 = np.array([[10.0, 0.0]])   # outside
        n, m = _scan_circle_counts(0.0, 0.0, 5.0, p1, p2)
        assert m == 1
        assert n == 1

    def test_segment_crosses_through(self):
        """Both outside but segment passes through circle → m=0, n=2."""
        p1 = np.array([[-10.0, 0.0]])
        p2 = np.array([[10.0, 0.0]])
        n, m = _scan_circle_counts(0.0, 0.0, 5.0, p1, p2)
        assert m == 0
        assert n == 2

    def test_segment_misses_circle(self):
        """Both outside, segment passes far from circle → m=0, n=0."""
        p1 = np.array([[-10.0, 20.0]])
        p2 = np.array([[10.0, 20.0]])
        n, m = _scan_circle_counts(0.0, 0.0, 5.0, p1, p2)
        assert m == 0
        assert n == 0

    def test_multiple_segments(self):
        """Mixed: one inside, one crossing, one outside."""
        p1 = np.array([
            [0.0, 0.0],     # inside
            [-10.0, 0.0],   # crossing
            [20.0, 20.0],   # far away
        ])
        p2 = np.array([
            [1.0, 0.0],     # inside
            [10.0, 0.0],    # crossing
            [30.0, 20.0],   # far away
        ])
        n, m = _scan_circle_counts(0.0, 0.0, 5.0, p1, p2)
        assert m == 2   # both endpoints of first segment
        assert n == 2   # crossing segment contributes 2

    def test_empty_segments(self):
        """No segments → 0, 0."""
        p1 = np.empty((0, 2))
        p2 = np.empty((0, 2))
        n, m = _scan_circle_counts(0.0, 0.0, 5.0, p1, p2)
        assert n == 0
        assert m == 0

    def test_endpoint_exactly_on_perimeter(self):
        """Endpoint at distance == radius is NOT inside (strict <)."""
        p1 = np.array([[5.0, 0.0]])   # exactly at r=5 from origin
        p2 = np.array([[10.0, 0.0]])
        n, m = _scan_circle_counts(0.0, 0.0, 5.0, p1, p2)
        assert m == 0  # strict < means on-perimeter is outside


# =========================================================================
# Tests: P21 and P20 formulas
# =========================================================================

class TestFormulas:
    """Verify P21 = n/(4r) and P20 = m/(2*pi*r^2)."""

    def test_p21_formula(self):
        """A crossing segment gives n=2, so P21 = 2 / (4*r)."""
        net = _make_network(
            [(-10, 0, 10, 0)],
            bounds=(-15, 15, -15, 15),
        )
        # Single circle at origin with r chosen by grid setup
        result = compute_intensity(net, n_circles=1)
        r = result.radius
        # The segment crosses through the single circle → n=2
        expected_p21 = 2.0 / (4.0 * r)
        assert result.P21[0, 0] == pytest.approx(expected_p21, rel=1e-6)

    def test_p20_formula(self):
        """A segment fully inside gives m=2, so P20 = 2 / (2*pi*r^2)."""
        # Small segment at centre of a large domain
        net = _make_network(
            [(0, 0, 0.01, 0)],
            bounds=(-100, 100, -100, 100),
        )
        result = compute_intensity(net, n_circles=1)
        r = result.radius
        # Tiny segment near origin, single circle centred at origin
        # Both endpoints should be inside the circle
        expected_p20 = 2.0 / (2.0 * np.pi * r ** 2)
        assert result.P20[0, 0] == pytest.approx(expected_p20, rel=1e-6)

    def test_empty_circle_gives_zero(self):
        """A circle with no segments nearby gives P21=P20=0."""
        net = _make_network(
            [(0, 0, 1, 0)],
            bounds=(0, 1000, 0, 1000),
        )
        result = compute_intensity(net, n_circles=5)
        # Most circles far from the single segment should be zero
        assert np.sum(result.P21 == 0) > 0
        assert np.sum(result.P20 == 0) > 0


# =========================================================================
# Tests: compute_intensity — integration
# =========================================================================

class TestComputeIntensity:
    """Integration tests on the full pipeline."""

    def test_returns_scan_circle_result(self):
        net = _make_network([(0, 0, 10, 10)], bounds=(0, 100, 0, 100))
        result = compute_intensity(net, n_circles=3)
        assert isinstance(result, ScanCircleResult)
        assert result.P21.shape == (3, 3)
        assert result.P20.shape == (3, 3)
        assert result.radius > 0

    def test_requires_domain_bounds(self):
        net = FractureNetwork()
        with pytest.raises(ValueError, match="domain_bounds"):
            compute_intensity(net)

    def test_p21_p20_non_negative(self):
        net = _make_network(
            [(0, 0, 50, 50), (10, 90, 90, 10), (50, 0, 50, 100)],
            bounds=(0, 100, 0, 100),
        )
        result = compute_intensity(net, n_circles=5)
        assert np.all(result.P21 >= 0)
        assert np.all(result.P20 >= 0)

    def test_dense_network_higher_intensity(self):
        """More fractures → higher mean P21 and P20."""
        sparse = _make_network(
            [(10, 10, 90, 90)],
            bounds=(0, 100, 0, 100),
        )
        dense = _make_network(
            [(10, 10, 90, 90), (10, 90, 90, 10),
             (50, 0, 50, 100), (0, 50, 100, 50)],
            bounds=(0, 100, 0, 100),
        )
        r_sparse = compute_intensity(sparse, n_circles=5)
        r_dense = compute_intensity(dense, n_circles=5)
        assert r_dense.P21.mean() > r_sparse.P21.mean()

    def test_faults_lidar(self):
        """Smoke test on real data — values should be physically plausible."""
        from fracpaqpy.core.io import load_node_file

        net = load_node_file('tests/data/Faults_LiDAR.txt')
        result = compute_intensity(net, n_circles=10)

        assert result.P21.shape[0] > 0
        assert result.P21.shape[1] > 0
        assert np.all(result.P21 >= 0)
        assert np.all(result.P20 >= 0)
        # Should have some non-zero values
        assert result.P21.max() > 0
        assert result.P20.max() > 0
        # P21 should be in reasonable range for this dataset
        # (geological fracture intensity typically 0.001 – 1 m^-1)
        assert result.P21.max() < 10.0

    def test_grid_metadata(self):
        """Check that returned metadata is consistent."""
        net = _make_network([(0, 0, 10, 10)], bounds=(0, 100, 0, 200))
        result = compute_intensity(net, n_circles=5)
        assert len(result.x_centres) == 5  # X is shorter
        assert len(result.y_centres) > 5   # Y is longer
        assert result.domain_bounds == (0, 100, 0, 200)
        assert result.P21.shape == (len(result.y_centres), len(result.x_centres))


# =========================================================================
# Tests: suggest_radius
# =========================================================================

class TestSuggestRadius:
    """Auto-radius heuristic: median trace chord length."""

    def test_returns_median_chord_length(self):
        """suggest_radius == median of chord lengths."""
        net = _make_network(
            [(0, 0, 10, 0), (0, 0, 20, 0), (0, 0, 30, 0)],
            bounds=(0, 100, 0, 100),
        )
        lengths = sorted([t.chord_length for t in net.traces])
        assert suggest_radius(net) == pytest.approx(lengths[1])  # median

    def test_single_trace(self):
        net = _make_network([(0, 0, 50, 0)], bounds=(0, 100, 0, 100))
        assert suggest_radius(net) == pytest.approx(50.0)

    def test_empty_network_raises(self):
        net = FractureNetwork(domain_bounds=(0, 100, 0, 100))
        with pytest.raises(ValueError, match="empty"):
            suggest_radius(net)

    def test_insensitive_to_outliers(self):
        """Median is robust: one very long trace shouldn't dominate."""
        net = _make_network(
            [(0, 0, 10, 0)] * 9 + [(0, 0, 1000, 0)],
            bounds=(0, 1100, 0, 100),
        )
        r = suggest_radius(net)
        assert r == pytest.approx(10.0)  # median, not mean

    def test_faults_lidar(self):
        """Smoke test on real data — radius should be reasonable."""
        from fracpaqpy.core.io import load_node_file
        net = load_node_file('tests/data/Faults_LiDAR.txt')
        r = suggest_radius(net)
        # Median trace length should be between a few map units and
        # a fraction of the domain size
        assert 1.0 < r < 200.0


# =========================================================================
# Tests: auto-radius in compute_intensity
# =========================================================================

class TestAutoRadius:
    """compute_intensity with auto-radius (no n_circles, no radius)."""

    def test_default_uses_auto_radius(self):
        """Calling with no arguments uses suggest_radius."""
        net = _make_network(
            [(0, 0, 20, 0), (0, 0, 30, 0), (0, 0, 40, 0)],
            bounds=(0, 200, 0, 200),
        )
        result = compute_intensity(net)
        expected_r = suggest_radius(net)
        assert result.radius == pytest.approx(expected_r, rel=0.1)

    def test_explicit_radius_overrides(self):
        """Explicit radius takes precedence over n_circles."""
        net = _make_network([(0, 0, 50, 50)], bounds=(0, 100, 0, 100))
        result = compute_intensity(net, radius=10.0)
        # Radius should be exactly 10.0 (passed through)
        assert result.radius == pytest.approx(10.0)

    def test_n_circles_still_works(self):
        """Backwards compatible: n_circles produces same result as before."""
        net = _make_network([(0, 0, 50, 50)], bounds=(0, 100, 0, 100))
        result = compute_intensity(net, n_circles=5)
        assert result.P21.shape == (5, 5)

    def test_radius_overrides_n_circles(self):
        """If both given, radius wins."""
        net = _make_network([(0, 0, 50, 50)], bounds=(0, 100, 0, 100))
        result = compute_intensity(net, n_circles=5, radius=10.0)
        assert result.radius == pytest.approx(10.0)

    def test_faults_lidar_auto(self):
        """Auto-radius on real data produces plausible results."""
        from fracpaqpy.core.io import load_node_file
        net = load_node_file('tests/data/Faults_LiDAR.txt')
        result = compute_intensity(net)  # auto-radius
        assert result.P21.max() > 0
        assert result.P20.max() > 0
        assert np.all(result.P21 >= 0)
        assert np.all(result.P20 >= 0)


# =========================================================================
# Tests: _setup_scan_grid with explicit radius
# =========================================================================

class TestSetupScanGridRadius:
    """Grid setup driven by explicit radius."""

    def test_radius_driven_grid(self):
        x, y, r = _setup_scan_grid(0, 100, 0, 100, radius=10.0)
        assert r == pytest.approx(10.0)
        assert len(x) >= 1
        assert len(y) >= 1

    def test_small_radius_gives_more_circles(self):
        x_small, y_small, _ = _setup_scan_grid(0, 100, 0, 100, radius=5.0)
        x_large, y_large, _ = _setup_scan_grid(0, 100, 0, 100, radius=20.0)
        assert len(x_small) > len(x_large)

    def test_radius_takes_precedence(self):
        """If both radius and n_circles given, radius wins."""
        _, _, r = _setup_scan_grid(0, 100, 0, 100, n_circles=5, radius=15.0)
        assert r == pytest.approx(15.0)
