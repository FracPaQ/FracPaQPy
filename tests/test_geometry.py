"""Tests for fracpaqpy.core.geometry."""

import numpy as np
import pytest

from fracpaqpy.core.geometry import (
    segment_angle,
    segment_length,
    chord_length,
    polyline_length,
    segment_centroid,
    polyline_centroid,
    circular_mean,
    circular_std,
)


# --- segment_angle ---

class TestSegmentAngle:
    """Geological strike: measured from Y-axis (North), range [0, 180)."""

    def test_due_north(self):
        # Segment pointing north (positive dy, zero dx) → 0°
        assert segment_angle([0, 0], [0, 1]) == 0.0

    def test_due_east(self):
        # Segment pointing east (positive dx, zero dy) → 90°
        assert segment_angle([0, 0], [1, 0]) == 90.0

    def test_due_south(self):
        # Segment pointing south → same strike as north → 0°
        # arctan2(0, -1) = pi → 180° → add 0, but >=179.5 → 0.0
        assert segment_angle([0, 0], [0, -1]) == 0.0

    def test_due_west(self):
        # Segment pointing west (negative dx, zero dy)
        # arctan2(-1, 0) = -90° → +180 → 90°
        assert segment_angle([0, 0], [-1, 0]) == 90.0

    def test_northeast_45(self):
        # dx=1, dy=1 → arctan2(1,1) = 45°
        assert segment_angle([0, 0], [1, 1]) == pytest.approx(45.0)

    def test_northwest_135(self):
        # dx=-1, dy=1 → arctan2(-1,1) = -45° → +180 → 135°
        assert segment_angle([0, 0], [-1, 1]) == pytest.approx(135.0)

    def test_range_always_0_180(self):
        """Angles must be in [0, 180) for all directions."""
        for deg in range(360):
            rad = np.radians(deg)
            p2 = [np.sin(rad), np.cos(rad)]
            angle = segment_angle([0, 0], p2)
            assert 0.0 <= angle < 180.0, f"angle={angle} at direction {deg}°"

    def test_179_5_threshold(self):
        # An angle that falls at exactly 179.5 or above should become 0.0
        # arctan2(dx, dy) needs to produce ~179.5°
        # dx = sin(179.5°) ≈ 0.00873, dy = cos(179.5°) ≈ -0.99996
        # But arctan2(small_positive, large_negative) ≈ pi → 180°
        # After add 0 (already positive), >=179.5 → 0.0
        p2 = [np.sin(np.radians(179.5)), np.cos(np.radians(179.5))]
        assert segment_angle([0, 0], p2) == 0.0


# --- segment_length ---

class TestSegmentLength:
    def test_unit(self):
        assert segment_length([0, 0], [1, 0]) == pytest.approx(1.0)

    def test_diagonal(self):
        assert segment_length([0, 0], [3, 4]) == pytest.approx(5.0)

    def test_zero(self):
        assert segment_length([1, 1], [1, 1]) == pytest.approx(0.0)


# --- chord_length and polyline_length ---

class TestTraceLengths:
    def test_straight_line(self):
        """For a straight trace, chord == polyline."""
        nodes = np.array([[0, 0], [3, 4]])
        assert chord_length(nodes) == pytest.approx(polyline_length(nodes))

    def test_bent_trace(self):
        """For a bent trace, polyline > chord."""
        nodes = np.array([[0, 0], [1, 0], [1, 1]])
        assert chord_length(nodes) == pytest.approx(np.sqrt(2))
        assert polyline_length(nodes) == pytest.approx(2.0)

    def test_polyline_three_segments(self):
        nodes = np.array([[0, 0], [1, 0], [2, 0], [3, 0]])
        assert polyline_length(nodes) == pytest.approx(3.0)
        assert chord_length(nodes) == pytest.approx(3.0)


# --- centroids ---

class TestCentroids:
    def test_segment_centroid(self):
        c = segment_centroid(np.array([0, 0]), np.array([2, 4]))
        np.testing.assert_array_almost_equal(c, [1, 2])

    def test_polyline_centroid_straight(self):
        """For a straight line, length-weighted centroid == midpoint."""
        nodes = np.array([[0, 0], [4, 0]])
        c = polyline_centroid(nodes)
        np.testing.assert_array_almost_equal(c, [2, 0])

    def test_polyline_centroid_weighted(self):
        """Centroid should be pulled toward longer segments."""
        # Two segments: [0,0]->[10,0] (length 10) and [10,0]->[11,0] (length 1)
        nodes = np.array([[0, 0], [10, 0], [11, 0]])
        c = polyline_centroid(nodes)
        # Midpoints: [5,0] (weight 10), [10.5,0] (weight 1)
        expected_x = (5 * 10 + 10.5 * 1) / 11
        assert c[0] == pytest.approx(expected_x)
        assert c[1] == pytest.approx(0.0)


# --- circular mean ---

class TestCircularMean:
    def test_uniform_direction(self):
        """All angles the same → mean equals that angle."""
        assert circular_mean(np.array([45, 45, 45])) == pytest.approx(45.0)

    def test_symmetric_around_90(self):
        """45° and 135° → mean should be 90°."""
        assert circular_mean(np.array([45, 135])) == pytest.approx(90.0)

    def test_wrap_around_zero(self):
        """10° and 170° are symmetric around 0°/180° → mean near 0° or 180°."""
        mean = circular_mean(np.array([10, 170]))
        # Should be 0° (or equivalently 180°, but range is [0,180))
        assert mean == pytest.approx(0.0, abs=0.1) or mean == pytest.approx(
            180.0, abs=0.1
        )

    def test_weighted(self):
        """Heavier weight on 30° should pull mean toward 30°."""
        mean = circular_mean(
            np.array([30, 120]), weights=np.array([10, 1])
        )
        assert 29 < mean < 75  # closer to 30 than the unweighted 75


# --- circular_std ---

class TestCircularStd:
    def test_zero_dispersion(self):
        """All identical angles → std = 0."""
        assert circular_std(np.array([90, 90, 90])) == pytest.approx(0.0)

    def test_positive_dispersion(self):
        """Spread angles → positive std."""
        std = circular_std(np.array([0, 45, 90, 135]))
        assert std > 0
