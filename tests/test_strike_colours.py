"""Cyclic, binned strike colours shared by the strike map, rose diagram and
strike histogram (2026-11-23, Roberto, after Dave's feedback)."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from fracpaqpy.core.io import load_node_file
from fracpaqpy.plotting.distributions import plot_angle_histogram
from fracpaqpy.plotting.maps import plot_segment_angle_map
from fracpaqpy.plotting.rose import plot_rose
from fracpaqpy.plotting.strike_colours import strike_cmap_norm, strike_colours

FAULTS = os.path.join(os.path.dirname(__file__), "data", "Faults_LiDAR.txt")


def test_cyclic_ends_match():
    """0 and 180 degrees (and 179.9 and 0.1) get the same colour."""
    np.testing.assert_allclose(strike_colours([0.0]), strike_colours([180.0]))
    np.testing.assert_allclose(strike_colours([0.0], 0), strike_colours([180.0], 0))
    # the two end classes are neighbours on romaO: close colours
    # (romaO in cmcrameri 2.0 is more saturated: 0.119 apart, 1.x below 0.1)
    a, b = strike_colours([179.9, 0.1])
    assert np.abs(a - b).max() < 0.15


def test_classes_of_10_degrees():
    c = strike_colours([0.0, 9.99, 10.0, 25.0, 205.0])
    np.testing.assert_allclose(c[0], c[1])        # same class 0-10
    assert not np.allclose(c[1], c[2])            # 10 starts a new class
    np.testing.assert_allclose(c[3], c[4])        # taken modulo 180


def test_cmap_norm_matches_colours():
    cmap, norm, ticks = strike_cmap_norm(10)
    assert cmap.N == 18 and list(ticks) == [0, 30, 60, 90, 120, 150, 180]
    for a in (3.0, 47.0, 172.0):
        np.testing.assert_allclose(cmap(norm(a)), strike_colours([a])[0])


@pytest.mark.parametrize("w", [-1, 7, 200])
def test_bad_width(w):
    with pytest.raises(ValueError):
        strike_colours([10.0], w)


def test_map_rose_histogram_same_colours():
    """A segment striking 45 degrees has the colour of the 40-50 degree
    petal (at 40-50 and 220-230) and of the 40-50 degree histogram bar."""
    net = load_node_file(FAULTS)
    angles = [s.angle for t in net.traces for s in t.segments]
    want = strike_colours([45.0])[0]

    fig, ax = plt.subplots()
    plot_segment_angle_map(net, ax=ax)
    lc = ax.collections[0]
    np.testing.assert_allclose(lc.cmap(lc.norm(45.0)), want)
    plt.close(fig)

    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    plot_rose(angles, ax=ax, n_bins=36)
    bars = ax.patches
    np.testing.assert_allclose(bars[4].get_facecolor(), want)     # 40-50
    np.testing.assert_allclose(bars[22].get_facecolor(), want)    # 220-230
    plt.close(fig)

    fig, ax = plt.subplots()
    plot_angle_histogram(angles, ax=ax, n_bins=18)
    np.testing.assert_allclose(ax.patches[4].get_facecolor(), want)
    plt.close(fig)


def test_explicit_colour_still_works():
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"})
    plot_rose([10.0, 20.0], ax=ax, color="red")
    np.testing.assert_allclose(ax.patches[0].get_facecolor(), (1, 0, 0, 1))
    plt.close(fig)
