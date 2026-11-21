"""
Tests for the Brown & Bruhn (1998) options of compute_permeability:
tanh aperture, fitted lambda with a percolation threshold, matrix
permeability, Walsh closure and shear dilation.

The stress-dependent results are checked against the independent
re-implementation of the (bug-fixed) Oda2d code in tools/oda2d_compare.py.
"""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from fracpaqpy.analysis.geomechanics import compute_geomechanics
from fracpaqpy.analysis.network import classify_nodes
from fracpaqpy.analysis.permeability import (
    PermeabilityWarning,
    compute_permeability,
    connections_per_line,
    intersections_per_line,
    lambda_fit,
    walsh_closure,
)
from fracpaqpy.core.data_model import FractureNetwork, build_trace
from fracpaqpy.core.io import load_node_file

ROOT = Path(__file__).resolve().parents[1]
LIDAR = ROOT / "tests" / "data" / "Faults_LiDAR.txt"
SLIP = dict(C=8.3e-6, D=2.41, mu=0.6, beta=0.001)


@pytest.fixture(scope="module")
def ref():
    spec = importlib.util.spec_from_file_location(
        "oda2d_compare", ROOT / "tools" / "oda2d_compare.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def lidar():
    return load_node_file(str(LIDAR))


def _ref_inputs(ref, net):
    strike, L = ref.segments_of(net)
    return ref.strike_to_theta(strike), L, net.domain_area


def _close(res, r, rel=1e-9):
    assert res.K_max == pytest.approx(r["K_max"], rel=rel)
    assert res.K_min == pytest.approx(r["K_min"], rel=rel)
    assert res.K_max_azimuth == pytest.approx(r["K_az"], abs=1e-6)


def _network(segments, area=None):
    traces = [build_trace(np.array([[x1, y1], [x2, y2]]), trace_id=i, y_is_north=True)
              for i, (x1, y1, x2, y2) in enumerate(segments)]
    return FractureNetwork(traces=traces, domain_area=area or 100.0 * 100.0,
                           y_is_north=True)


# ---------------------------------------------------------------- defaults
class TestDefaultsUnchanged:
    def test_reference_values(self, lidar):
        r = compute_permeability(lidar)
        assert r.K_max == pytest.approx(1.07e-12, rel=5e-3)
        assert r.K_min == pytest.approx(9.60e-14, rel=5e-3)
        assert np.trace(r.F2) == pytest.approx(0.247, abs=5e-4)
        assert r.connectivity == 1.0 and r.connectivity_mode == "fixed"
        np.testing.assert_array_equal(r.K_matrix, np.zeros((2, 2)))
        np.testing.assert_array_equal(r.K, r.K_fracture)
        assert not r.slipped.any() and r.warnings == []

    def test_metres_per_unit_scales_K(self, lidar):
        a = compute_permeability(lidar)
        b = compute_permeability(lidar, metres_per_unit=1.0)
        np.testing.assert_allclose(b.K, a.K, rtol=1e-14)
        # K = (1/12) t^3 L / A: with fixed metre apertures, doubling the unit
        # length halves L/A, so K halves.
        c = compute_permeability(lidar, metres_per_unit=2.0)
        np.testing.assert_allclose(c.K, a.K / 2.0, rtol=1e-12)

    def test_connectivity_out_of_range(self, lidar):
        with pytest.raises(ValueError):
            compute_permeability(lidar, connectivity=1.5)


class TestKmaxAzimuth:
    def test_north_south_set(self):
        net = _network([(10.0 * i, 0, 10.0 * i, 50) for i in range(5)])
        r = compute_permeability(net)
        assert r.K_max_azimuth == pytest.approx(0.0, abs=1e-9) or \
            r.K_max_azimuth == pytest.approx(180.0, abs=1e-9)

    def test_lidar_matches_reference(self, ref, lidar):
        th, L, A = _ref_inputs(ref, lidar)
        _close(compute_permeability(lidar),
               ref.oda2d_reference(th, L, area=A, apertures=1e-3, lam=1 / 12))


# --------------------------------------------------------------- apertures
class TestTanhAperture:
    def test_matches_reference(self, ref, lidar):
        th, L, A = _ref_inputs(ref, lidar)
        r = compute_permeability(lidar, aperture_model="tanh")
        _close(r, ref.oda2d_reference(th, L, area=A, lam=1 / 12))
        assert r.apertures.max() <= 1e-3

    def test_formula(self, lidar):
        r = compute_permeability(lidar, aperture_model="tanh",
                                 aperture_tanh=(1e-4, 2e-3, 10.0))
        L = np.array([s.length for t in lidar.traces for s in t.segments])
        np.testing.assert_allclose(r.apertures, 1e-4 + 2e-3 * np.tanh(L / 10.0))

    def test_scale_with_trace(self, lidar):
        r = compute_permeability(lidar, aperture_model="tanh", scale_with="trace")
        tl = np.array([t.polyline_length for t in lidar.traces for _ in t.segments])
        np.testing.assert_allclose(r.apertures, 1e-3 * np.tanh(tl / 100.0))

    def test_bad_c2(self, lidar):
        with pytest.raises(ValueError):
            compute_permeability(lidar, aperture_model="tanh", aperture_tanh=(0, 1e-3, 0))


# ------------------------------------------------------------- connectivity
class TestLambdaFit:
    def test_eq8(self):
        assert lambda_fit(0.0) == pytest.approx(12 * 0.0162)
        assert lambda_fit(10.0) == pytest.approx(12 * (0.0162 + 0.021))
        assert lambda_fit(100.0) == 1.0

    def test_no_threshold_matches_reference(self, ref, lidar):
        th, L, A = _ref_inputs(ref, lidar)
        with pytest.warns(PermeabilityWarning, match="extrapolated"):
            r = compute_permeability(lidar, connectivity="fit",
                                     connectivity_threshold=None)
        _close(r, ref.oda2d_reference(th, L, area=A, apertures=1e-3))
        assert r.connectivity == pytest.approx(0.2006, abs=1e-4)

    def test_threshold_sets_lambda_zero(self, lidar):
        with pytest.warns(PermeabilityWarning):
            r = compute_permeability(lidar, connectivity="fit")
        assert r.intersections_per_line == pytest.approx(0.0826, abs=5e-4)
        assert r.intersections_per_line < 3.6
        assert r.connectivity == 0.0 and r.K_max == 0.0
        assert any("percolation" in w for w in r.warnings)

    def test_connections_per_line_reported(self, lidar):
        net = classify_nodes(lidar, snap_radius=1.0)
        with pytest.warns(PermeabilityWarning, match="more connected"):
            r = compute_permeability(net, connectivity="fit")
        assert r.connections_per_line == pytest.approx(4 * 142 / 428)  # N_Y + N_X = 142 + 0

    def test_above_threshold(self):
        # dense isotropic grid of long sticks: well above percolation
        segs = [(0, y, 100, y) for y in np.linspace(1, 99, 30)] + \
               [(x, 0, x, 100) for x in np.linspace(1, 99, 30)]
        net = _network(segs)
        r = compute_permeability(net, connectivity="fit")
        assert r.intersections_per_line > 3.6
        assert r.connectivity == pytest.approx(lambda_fit(r.F0))


class TestIntersectionsPerLine:
    def test_brute_force(self):
        rng = np.random.default_rng(1)
        L = rng.uniform(1, 5, 40)
        th = rng.uniform(0, 180, 40)
        brute = sum(L[i] * L[j] * abs(np.sin(np.deg2rad(th[i] - th[j])))
                    for i in range(40) for j in range(40)) / (40 * 250.0)
        assert intersections_per_line(L, th, 250.0, chunk=7) == pytest.approx(brute)

    def test_isotropic_equal_sticks(self):
        # <|sin|> = 2/pi for uniformly spread orientations
        n = 720
        th = np.arange(n) * 180.0 / n
        v = intersections_per_line(np.ones(n), th, 1.0)
        assert v == pytest.approx(n * 2 / np.pi, rel=1e-3)

    def test_parallel_set_is_zero(self):
        assert intersections_per_line(np.ones(10), np.full(10, 30.0), 1.0) == \
            pytest.approx(0.0, abs=1e-12)

    def test_connections_per_line_none_without_nodes(self, lidar):
        net = load_node_file(str(LIDAR))
        assert connections_per_line(net) is None


# -------------------------------------------------------------- matrix
class TestMatrixPermeability:
    def test_isotropic_matrix_only(self, lidar):
        r = compute_permeability(lidar, connectivity=0.0,
                                 matrix_permeability=(1e-15, 1e-15, 0.0))
        np.testing.assert_allclose(r.K, 1e-15 * np.eye(2), atol=1e-30)

    def test_anisotropic_azimuth(self, lidar):
        r = compute_permeability(lidar, connectivity=0.0,
                                 matrix_permeability=(1e-14, 1e-15, 30.0))
        assert r.K_max == pytest.approx(1e-14) and r.K_min == pytest.approx(1e-15)
        assert r.K_max_azimuth == pytest.approx(30.0)

    def test_matches_reference(self, ref, lidar):
        th, L, A = _ref_inputs(ref, lidar)
        r = compute_permeability(lidar, matrix_permeability=(1e-13, 1e-14, 60.0))
        # reference orientation is counter-clockwise from East
        _close(r, ref.oda2d_reference(th, L, area=A, apertures=1e-3, lam=1 / 12,
                                      kmatrix=(1e-13, 1e-14), k_orient=30.0))

    def test_rejects_bad_values(self, lidar):
        with pytest.raises(ValueError):
            compute_permeability(lidar, matrix_permeability=(1e-15, 1e-14, 0))


# ------------------------------------------------------------ stress
class TestStressDependentAperture:
    @pytest.mark.parametrize("sigma", [(10.0, 2.0), (5.0, 0.5), (20.0, 10.0)])
    @pytest.mark.parametrize("azimuth", [0.0, 90.0, 35.0])
    def test_closure_matches_reference(self, ref, lidar, sigma, azimuth):
        th, L, A = _ref_inputs(ref, lidar)
        r = compute_permeability(lidar, stress=(*sigma, azimuth), closure=True,
                                 metres_per_unit=1.0)
        _close(r, ref.oda2d_reference(th, L, area=A, apertures=1e-3, lam=1 / 12,
                                      stress=sigma, s_orient=90.0 - azimuth))

    @pytest.mark.parametrize("rule", ["variance", "table1"])
    @pytest.mark.parametrize("sigma,azimuth", [((10.0, 2.0), 90.0), ((10.0, 2.0), 0.0),
                                               ((5.0, 0.5), 90.0)])
    def test_slip_and_closure_match_reference(self, ref, lidar, rule, sigma, azimuth):
        th, L, A = _ref_inputs(ref, lidar)
        r = compute_permeability(lidar, stress=(*sigma, azimuth), closure=True,
                                 slip=SLIP, slip_rule=rule, metres_per_unit=1.0)
        expect = ref.oda2d_reference(th, L, area=A, apertures=1e-3, lam=1 / 12,
                                     stress=sigma, s_orient=90.0 - azimuth,
                                     slip=(8.3e-6, 2.41, 0.6, 0.001), slip_rule=rule)
        _close(r, expect)
        assert int(r.slipped.sum()) == expect["n_slip"]
        assert r.apertures.mean() == pytest.approx(expect["mean_aperture"], rel=1e-9)

    def test_stresses_match_geomechanics(self, lidar):
        r = compute_permeability(lidar, stress=(30.0, 10.0, 40.0), closure=True,
                                 metres_per_unit=1.0)
        g = compute_geomechanics(lidar, sigma1=30.0, sigma2=10.0, theta=40.0)
        np.testing.assert_array_equal(r.normal_stress, g.normal_stress)
        np.testing.assert_array_equal(r.shear_stress, g.shear_stress)

    def test_below_walsh_threshold_no_closure(self, lidar):
        r = compute_permeability(lidar, stress=(0.1, 0.1, 0.0), closure=True,
                                 metres_per_unit=1.0)
        np.testing.assert_array_equal(r.apertures, r.apertures_initial)

    def test_no_slip_without_shear(self, lidar):
        r = compute_permeability(lidar, stress=(5.0, 5.0, 0.0), slip=SLIP,
                                 metres_per_unit=1.0)
        assert not r.slipped.any()
        np.testing.assert_array_equal(r.apertures, r.apertures_initial)

    def test_aperture_floor(self):
        out = walsh_closure(np.array([1e-3]), np.array([1e6]))
        assert out[0] == 1e-6

    def test_units_note(self, lidar):
        r = compute_permeability(lidar, stress=(10.0, 2.0, 0.0), closure=True,
                                 metres_per_unit=1.0)
        assert any(w.startswith("Units: 1 map unit = 1 m") for w in r.warnings)

    @pytest.mark.parametrize("kwargs", [
        dict(stress=(-1.0, 2.0, 0.0), closure=True, metres_per_unit=1.0),
        dict(stress=(2.0, 0.0, 0.0), closure=True, metres_per_unit=1.0),
        dict(stress=(2.0, 5.0, 0.0), closure=True, metres_per_unit=1.0),
        dict(stress=(10.0, 2.0, 0.0), closure=True),                  # no metres_per_unit
        dict(closure=True, metres_per_unit=1.0),                      # no stress
        dict(stress=(10.0, 2.0, 0.0), slip=dict(D=3.2), metres_per_unit=1.0),
        dict(stress=(10.0, 2.0, 0.0), slip=dict(beta=0.0), metres_per_unit=1.0),
        dict(stress=(10.0, 2.0, 0.0), slip=dict(foo=1.0), metres_per_unit=1.0),
        dict(stress=(10.0, 2.0, 0.0), slip=SLIP, slip_rule="code", metres_per_unit=1.0),
    ])
    def test_rejected(self, lidar, kwargs):
        with pytest.raises(ValueError):
            compute_permeability(lidar, **kwargs)
