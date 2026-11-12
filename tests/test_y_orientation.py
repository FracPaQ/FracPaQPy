"""
Y-axis orientation of map plots follows the data's coordinate convention.

Screen/image coordinates (y_is_north=False, the FracPaQ default) are drawn
with an inverted Y axis; geographic coordinates (y_is_north=True) keep North
at the top.  Decision approved by Roberto 2026-11-12 (matches Dave's GUI).
"""

import os

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pytest

from fracpaqpy.core.data_model import FractureNetwork
from fracpaqpy.core.io import load_node_file
from fracpaqpy.analysis.network import classify_nodes, build_graph, build_dual_graph
from fracpaqpy.analysis.intensity_density import compute_intensity
from fracpaqpy.analysis.geomechanics import compute_geomechanics
from fracpaqpy.plotting import maps, node_map

DATA = os.path.join(os.path.dirname(__file__), "data", "Faults_LiDAR.txt")


@pytest.fixture(scope="module", params=[False, True], ids=["screen", "geographic"])
def net(request):
    network = load_node_file(DATA, y_is_north=request.param)
    classify_nodes(network)
    network.graph = build_graph(network)
    return network


def _plots(network):
    scan = compute_intensity(network, n_circles=5)
    geo = compute_geomechanics(network, sigma1=100.0, sigma2=50.0, theta=0.0)
    dual = build_dual_graph(network)
    return {
        "node_map": lambda ax: node_map.plot_node_map(network, ax=ax),
        "primal_graph": lambda ax: node_map.plot_primal_graph(network, ax=ax),
        "dual_graph_map": lambda ax: node_map.plot_dual_graph_map(network, dual, ax=ax),
        "intensity": lambda ax: maps.plot_intensity_map(scan, network=network, ax=ax),
        "density": lambda ax: maps.plot_density_map(scan, network=network, ax=ax),
        "scan_circles": lambda ax: maps.plot_scan_circles(scan, network=network, ax=ax),
        "slip": lambda ax: maps.plot_slip_tendency_map(network, geo, ax=ax),
        "dilation": lambda ax: maps.plot_dilation_tendency_map(network, geo, ax=ax),
        "trace_length": lambda ax: maps.plot_trace_length_map(network, ax=ax),
        "segment_length": lambda ax: maps.plot_segment_length_map(network, ax=ax),
        "segment_angle": lambda ax: maps.plot_segment_angle_map(network, ax=ax),
    }


def test_loader_records_convention(net):
    assert isinstance(net.y_is_north, bool)


def test_every_map_follows_convention(net):
    for name, draw in _plots(net).items():
        fig, ax = plt.subplots()
        draw(ax)
        assert bool(ax.yaxis_inverted()) == (not net.y_is_north), name
        plt.close(fig)


def test_default_network_is_screen_coordinates():
    assert FractureNetwork().y_is_north is False


def test_maps_without_network_keep_inverting():
    network = load_node_file(DATA, y_is_north=True)
    scan = compute_intensity(network, n_circles=5)
    fig, ax = plt.subplots()
    maps.plot_intensity_map(scan, network=None, ax=ax)
    assert ax.yaxis_inverted()
    plt.close(fig)
