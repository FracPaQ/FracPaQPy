"""
Tests for the new plotting functions added from the legacy audit:
- plot_trace_length_map
- plot_segment_length_map
- plot_segment_angle_map
- plot_angle_length_crossplot
"""

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest

from fracpaqpy.core.data_model import FractureNetwork, build_trace
from fracpaqpy.plotting.maps import (
    plot_trace_length_map,
    plot_segment_length_map,
    plot_segment_angle_map,
)
from fracpaqpy.plotting.distributions import plot_angle_length_crossplot


# =========================================================================
# Helper
# =========================================================================

def _make_network(segments_xy, bounds=(0, 100, 0, 100)):
    traces = []
    for i, (x1, y1, x2, y2) in enumerate(segments_xy):
        t = build_trace(np.array([[x1, y1], [x2, y2]]), trace_id=i)
        traces.append(t)
    area = (bounds[1] - bounds[0]) * (bounds[3] - bounds[2])
    return FractureNetwork(traces=traces, domain_bounds=bounds, domain_area=area)


@pytest.fixture
def sample_network():
    return _make_network([
        (0, 0, 50, 50),
        (10, 0, 10, 80),
        (0, 50, 100, 50),
        (20, 20, 70, 30),
    ])


# =========================================================================
# Tests: trace length map
# =========================================================================

class TestTraceLengthMap:

    def test_returns_axes(self, sample_network):
        ax = plot_trace_length_map(sample_network)
        assert isinstance(ax, plt.Axes)
        plt.close("all")

    def test_accepts_ax(self, sample_network):
        fig, ax = plt.subplots()
        result = plot_trace_length_map(sample_network, ax=ax)
        assert result is ax
        plt.close("all")

    def test_title_contains_n(self, sample_network):
        ax = plot_trace_length_map(sample_network)
        assert "4" in ax.get_title()  # 4 traces
        plt.close("all")

    def test_real_data(self):
        from fracpaqpy.core.io import load_node_file
        net = load_node_file("tests/data/Faults_LiDAR.txt")
        ax = plot_trace_length_map(net)
        assert isinstance(ax, plt.Axes)
        plt.close("all")


# =========================================================================
# Tests: segment length map
# =========================================================================

class TestSegmentLengthMap:

    def test_returns_axes(self, sample_network):
        ax = plot_segment_length_map(sample_network)
        assert isinstance(ax, plt.Axes)
        plt.close("all")

    def test_title_contains_n(self, sample_network):
        ax = plot_segment_length_map(sample_network)
        assert "4" in ax.get_title()  # 4 segments (1 per trace here)
        plt.close("all")

    def test_real_data(self):
        from fracpaqpy.core.io import load_node_file
        net = load_node_file("tests/data/Faults_LiDAR.txt")
        ax = plot_segment_length_map(net)
        assert isinstance(ax, plt.Axes)
        plt.close("all")


# =========================================================================
# Tests: segment angle map
# =========================================================================

class TestSegmentAngleMap:

    def test_returns_axes(self, sample_network):
        ax = plot_segment_angle_map(sample_network)
        assert isinstance(ax, plt.Axes)
        plt.close("all")

    def test_title_contains_n(self, sample_network):
        ax = plot_segment_angle_map(sample_network)
        assert "4" in ax.get_title()
        plt.close("all")

    def test_cmap_customizable(self, sample_network):
        ax = plot_segment_angle_map(sample_network, cmap="hsv")
        assert isinstance(ax, plt.Axes)
        plt.close("all")

    def test_real_data(self):
        from fracpaqpy.core.io import load_node_file
        net = load_node_file("tests/data/Faults_LiDAR.txt")
        ax = plot_segment_angle_map(net)
        assert isinstance(ax, plt.Axes)
        plt.close("all")


# =========================================================================
# Tests: angle vs length cross-plot
# =========================================================================

class TestAngleLengthCrossPlot:

    def test_returns_axes(self):
        angles = np.array([10, 45, 90, 135])
        lengths = np.array([5, 10, 15, 20])
        ax = plot_angle_length_crossplot(angles, lengths)
        assert isinstance(ax, plt.Axes)
        plt.close("all")

    def test_accepts_ax(self):
        fig, ax = plt.subplots()
        result = plot_angle_length_crossplot([10, 20], [5, 10], ax=ax)
        assert result is ax
        plt.close("all")

    def test_xlim_range(self):
        ax = plot_angle_length_crossplot([10, 170], [5, 10])
        xlim = ax.get_xlim()
        assert xlim[0] <= 0
        assert xlim[1] >= 180
        plt.close("all")

    def test_custom_title(self):
        ax = plot_angle_length_crossplot([10], [5], title="Custom Title")
        assert ax.get_title() == "Custom Title"
        plt.close("all")

    def test_real_data(self):
        from fracpaqpy.core.io import load_node_file
        net = load_node_file("tests/data/Faults_LiDAR.txt")
        angles = np.array([s.angle for t in net.traces for s in t.segments])
        lengths = np.array([s.length for t in net.traces for s in t.segments])
        ax = plot_angle_length_crossplot(angles, lengths)
        assert isinstance(ax, plt.Axes)
        plt.close("all")


def test_p21_and_p20_maps_keep_the_domain_limits():
    """The P21 map must not pad its axes beyond the domain (it used to force a
    square box, which stretched the y-limits of an elongated map)."""
    import os
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from fracpaqpy.core.data_model import FractureNetwork, build_trace
    from fracpaqpy.analysis.intensity_density import compute_intensity
    from fracpaqpy.plotting.maps import plot_density_map, plot_intensity_map

    rng = np.random.default_rng(0)
    traces = []
    for i in range(60):                       # an elongated 30 x 7 domain
        x, y = rng.uniform(0, 28), rng.uniform(0, 6)
        traces.append(build_trace(np.array([[x, y], [x + 2, y + 1]]), trace_id=i))
    net = FractureNetwork(traces=traces, domain_bounds=(0, 30, 0, 7), domain_area=210.0)
    scan = compute_intensity(net)
    limits = []
    for plot in (plot_intensity_map, plot_density_map):
        fig = Figure(figsize=(7, 7.5), layout="constrained")
        FigureCanvasAgg(fig)
        ax = fig.add_subplot()
        plot(scan, network=net, ax=ax)
        fig.canvas.draw()
        limits.append(sorted(ax.get_ylim()))
    np.testing.assert_allclose(limits[0], limits[1])
