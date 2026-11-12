"""
Tests for fracpaqpy.analysis.geomechanics

Covers:
- Slip tendency physics (Morris et al. 1996)
- Dilation tendency physics
- Edge cases (hydrostatic stress, zero stress)
- Integration with real data
"""

import numpy as np
import pytest

from fracpaqpy.core.data_model import FractureNetwork, build_trace
from fracpaqpy.analysis.geomechanics import (
    GeomechanicsResult,
    _max_slip_tendency,
    compute_geomechanics,
    resolve_stress,
)


# =========================================================================
# Helper
# =========================================================================

def _make_network(segments_xy, bounds=(0, 100, 0, 100)):
    traces = []
    for i, (x1, y1, x2, y2) in enumerate(segments_xy):
        t = build_trace(np.array([[x1, y1], [x2, y2]]), trace_id=i)
        traces.append(t)
    return FractureNetwork(traces=traces, domain_bounds=bounds)


# =========================================================================
# Tests: _max_slip_tendency
# =========================================================================

class TestMaxSlipTendency:

    def test_positive_for_deviatoric_stress(self):
        assert _max_slip_tendency(100.0, 50.0) > 0

    def test_zero_for_hydrostatic(self):
        assert _max_slip_tendency(50.0, 50.0) == 0.0

    def test_increases_with_stress_ratio(self):
        ts1 = _max_slip_tendency(100.0, 90.0)
        ts2 = _max_slip_tendency(100.0, 50.0)
        assert ts2 > ts1

    def test_known_value(self):
        """For σ1=100, σ2=0, Ts_max should be very large (→ ∞ at 90°)."""
        # σ2=0 means σn→0 at pole=90°, so Ts→∞. With discrete 1° steps,
        # pole=89° gives a large but finite value.
        ts = _max_slip_tendency(100.0, 0.0)
        assert ts > 50.0  # very large


# =========================================================================
# Tests: slip tendency
# =========================================================================

class TestSlipTendency:

    def test_result_type(self):
        net = _make_network([(0, 0, 50, 50)])
        result = compute_geomechanics(net, sigma1=100, sigma2=50)
        assert isinstance(result, GeomechanicsResult)

    def test_n_segments_match(self):
        net = _make_network([(0, 0, 50, 50), (10, 0, 10, 50)])
        result = compute_geomechanics(net, sigma1=100, sigma2=50)
        assert len(result.slip_tendency) == 2
        assert len(result.slip_tendency_norm) == 2
        assert len(result.dilation_tendency) == 2

    def test_normalised_in_0_1(self):
        net = _make_network([
            (0, 0, 100, 0),    # E-W
            (0, 0, 0, 100),    # N-S
            (0, 0, 100, 100),  # NE-SW
            (0, 100, 100, 0),  # NW-SE
        ])
        result = compute_geomechanics(net, sigma1=100, sigma2=50, theta=30)
        assert np.all(result.slip_tendency_norm >= 0)
        assert np.all(result.slip_tendency_norm <= 1.0 + 1e-10)

    def test_ts_max_stored(self):
        net = _make_network([(0, 0, 50, 50)])
        result = compute_geomechanics(net, sigma1=100, sigma2=50)
        assert result.ts_max > 0

    @pytest.mark.parametrize("s1, s2", [(100, 0), (100, -10), (0, 0), (-5, -10)])
    def test_non_positive_stress_raises(self, s1, s2):
        net = _make_network([(0, 0, 10, 10)])
        with pytest.raises(ValueError, match="positive"):
            compute_geomechanics(net, sigma1=s1, sigma2=s2)

    def test_sigma1_lt_sigma2_raises(self):
        net = _make_network([(0, 0, 50, 50)])
        with pytest.raises(ValueError, match="sigma1"):
            compute_geomechanics(net, sigma1=30, sigma2=50)

    def test_hydrostatic_gives_zero(self):
        """Equal stresses → no shear → Ts = 0 everywhere."""
        net = _make_network([(0, 0, 50, 50), (0, 0, 0, 50)])
        result = compute_geomechanics(net, sigma1=50, sigma2=50)
        np.testing.assert_allclose(result.slip_tendency, 0.0)
        np.testing.assert_allclose(result.slip_tendency_norm, 0.0)

    def test_theta_rotates_result(self):
        """Rotating stress field should change tendency values."""
        net = _make_network([(0, 0, 100, 0)])  # E-W segment
        r1 = compute_geomechanics(net, sigma1=100, sigma2=50, theta=0)
        r2 = compute_geomechanics(net, sigma1=100, sigma2=50, theta=45)
        assert r1.slip_tendency_norm[0] != pytest.approx(
            r2.slip_tendency_norm[0], abs=1e-6
        )


# =========================================================================
# Tests: dilation tendency
# =========================================================================

class TestDilationTendency:

    def test_in_0_1(self):
        net = _make_network([
            (0, 0, 100, 0),
            (0, 0, 0, 100),
            (0, 0, 100, 100),
        ])
        result = compute_geomechanics(net, sigma1=100, sigma2=50, theta=15)
        assert np.all(result.dilation_tendency >= -1e-10)
        assert np.all(result.dilation_tendency <= 1.0 + 1e-10)

    def test_parallel_to_sigma1_gives_1(self):
        """A fracture parallel to σ1 (pole perpendicular to σ1) has Td=1."""
        # theta=0 → σ1 along N-S. A N-S fracture (angle≈0 or 180) has
        # pole at 90°. σn = σ2, so Td = (σ1-σ2)/(σ1-σ2) = 1.
        net = _make_network([(50, 0, 50, 100)])  # N-S trace, angle≈0
        result = compute_geomechanics(net, sigma1=100, sigma2=50, theta=0)
        assert result.dilation_tendency[0] == pytest.approx(1.0, abs=0.05)

    def test_perpendicular_to_sigma1_gives_0(self):
        """A fracture perpendicular to σ1 has Td=0."""
        # theta=0 → σ1 along N-S. An E-W fracture (angle=90) has
        # pole at 180°. σn = σ1, so Td = 0.
        net = _make_network([(0, 50, 100, 50)])  # E-W trace, angle=90
        result = compute_geomechanics(net, sigma1=100, sigma2=50, theta=0)
        assert result.dilation_tendency[0] == pytest.approx(0.0, abs=0.05)

    def test_hydrostatic_gives_zero(self):
        net = _make_network([(0, 0, 50, 50)])
        result = compute_geomechanics(net, sigma1=50, sigma2=50)
        np.testing.assert_allclose(result.dilation_tendency, 0.0)


# =========================================================================
# Tests: pole angle calculation
# =========================================================================

class TestPoleAngle:

    def test_pole_is_strike_plus_90_minus_theta(self):
        net = _make_network([(0, 0, 100, 100)])  # angle ≈ 45°
        theta = 15.0
        result = compute_geomechanics(net, sigma1=100, sigma2=50, theta=theta)
        expected_pole = result.segment_angles[0] + 90.0 - theta
        assert result.pole_angles[0] == pytest.approx(expected_pole)

    def test_stress_stored(self):
        net = _make_network([(0, 0, 50, 50)])
        result = compute_geomechanics(net, sigma1=100, sigma2=84.23, theta=15)
        assert result.sigma1 == 100
        assert result.sigma2 == 84.23
        assert result.theta == 15


# =========================================================================
# Tests: integration with real data
# =========================================================================

class TestFaultsLiDAR:

    def test_smoke(self):
        """Run on real data with legacy script's stress parameters."""
        from fracpaqpy.core.io import load_node_file
        net = load_node_file('tests/data/Faults_LiDAR.txt')
        result = compute_geomechanics(net, sigma1=44, sigma2=33, theta=0)

        assert len(result.slip_tendency) == net.n_segments
        assert np.all(result.slip_tendency_norm >= 0)
        assert np.all(result.slip_tendency_norm <= 1.0 + 1e-10)
        assert np.all(result.dilation_tendency >= -1e-10)
        assert np.all(result.dilation_tendency <= 1.0 + 1e-10)

    def test_legacy_params(self):
        """Match the legacy fpqSlipTendencyMap.py stress parameters."""
        from fracpaqpy.core.io import load_node_file
        net = load_node_file('tests/data/Faults_LiDAR.txt')
        result = compute_geomechanics(net, sigma1=100, sigma2=84.23, theta=15)

        # Should produce valid, non-trivial results
        assert result.ts_max > 0
        assert result.slip_tendency.max() > 0
        assert 0 < result.slip_tendency_norm.max() <= 1.0


class TestResolveStress:
    def test_matches_tensor_rotation(self):
        """sn = n.S.n and tau from the a S a^T rotation (2-D, x = N, y = E)."""
        rng = np.random.default_rng(0)
        strikes = rng.uniform(0, 180, 50)
        s1, s2, theta = 30.0, 10.0, 40.0
        sn, tau, _ = resolve_stress(strikes, s1, s2, theta)
        t = np.deg2rad(theta)
        R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        S = R @ np.diag([s1, s2]) @ R.T
        for a, sn_i, tau_i in zip(strikes, sn, tau):
            p = np.deg2rad(a + 90.0)
            n = np.array([np.cos(p), np.sin(p)])
            m = np.array([-np.sin(p), np.cos(p)])
            assert sn_i == pytest.approx(n @ S @ n)
            assert abs(tau_i) == pytest.approx(abs(m @ S @ n))

    def test_same_as_compute_geomechanics(self):
        net = _make_network([(0, 0, 10, 10), (0, 0, 10, 0), (0, 0, 3, 9)])
        g = compute_geomechanics(net, sigma1=20, sigma2=5, theta=30)
        sn, tau, pole = resolve_stress(g.segment_angles, 20, 5, 30)
        np.testing.assert_array_equal(sn, g.normal_stress)
        np.testing.assert_array_equal(tau, g.shear_stress)
        np.testing.assert_array_equal(pole, g.pole_angles)
