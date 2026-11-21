"""Snap radius in pixels (2026-11-21, Roberto, option A).

The GUI takes the snap radius in pixels (the units of the input file, before
scaling) and multiplies it by the scale, so I/Y/X counts do not change with
the scaling.  Before, the radius was in map units: with scale 0.01 the default
1.0 was 100 original pixels and Faults_LiDAR gave I/Y/X 1/13/0 instead of
286/95/0 (counts then with merged Y-nodes; per trace end now 286/142/0).
"""
import os

import pytest

from fracpaqpy.gui.controller import DEFAULTS, Session

DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data",
                                    "Faults_LiDAR.txt"))


def _counts(scale, snap="1.0"):
    params = dict(DEFAULTS, scale=str(scale), snap_radius=snap)
    s = Session()
    s.load(DATA, params)
    net = s.classified(params)
    return s, params, (len(net.nodes_I), len(net.nodes_Y), len(net.nodes_X))


@pytest.mark.parametrize("scale", [1.0, 0.01, 25.0])
def test_node_counts_do_not_depend_on_scale(scale):
    _, _, counts = _counts(scale)
    assert counts == (286, 142, 0)


def test_snap_radius_converted_to_map_units():
    s, params, _ = _counts(0.01, snap="2.5")
    assert s.snap_radius(params) == pytest.approx(0.025)


def test_ternary_fractions_do_not_depend_on_scale():
    from fracpaqpy.analysis.network import connectivity_fractions
    s1, p1, _ = _counts(1.0)
    s2, p2, _ = _counts(0.01)
    f1 = connectivity_fractions(s1.classified(p1))
    f2 = connectivity_fractions(s2.classified(p2))
    for key in f1:
        assert f1[key] == pytest.approx(f2[key])


def test_dual_graph_does_not_depend_on_scale():
    s1, p1, _ = _counts(1.0)
    s2, p2, _ = _counts(0.01)
    assert s1.dual_graph(p1).number_of_edges() == s2.dual_graph(p2).number_of_edges() == 85


@pytest.mark.parametrize("scale", [1.0, 0.01])
def test_boundary_band_in_pixels(scale):
    """Censoring band in pixels, like the snap radius (2026-11-21): Faults_LiDAR
    has 8 I-nodes within 5 px of the box, 4 exactly on it."""
    for band, n in (("5.0", 8), ("0", 4)):
        params = dict(DEFAULTS, scale=str(scale), censored=True, boundary_tolerance=band)
        s = Session()
        s.load(DATA, params)
        net = s.classified(params)
        assert len(net.nodes_censored) == n
        assert len(net.nodes_I) == 286 - n
