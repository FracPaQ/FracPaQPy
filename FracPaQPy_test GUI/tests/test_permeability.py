"""
Tests for fracpaqpy.analysis.permeability

Covers:
- Fabric tensor F2 (symmetry, known geometries)
- Crack tensor P
- Permeability tensor K (parallel plate, eigenvalues)
- Polar form
- Aperture modes (constant vs power-law)
- Integration with real data
"""

import numpy as np
import pytest

from fracpaqpy.core.data_model import FractureNetwork, build_trace
from fracpaqpy.analysis.permeability import (
    PermeabilityResult,
    _compute_fabric_tensor,
    _compute_crack_tensor,
    _polar_form,
    compute_permeability,
)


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


# =========================================================================
# Tests: fabric tensor F2
# =========================================================================

class TestFabricTensor:

    def test_symmetric(self):
        """F2 must be symmetric."""
        lengths = np.array([10.0, 20.0, 15.0])
        poles = np.array([30.0, 60.0, 120.0])
        F2 = _compute_fabric_tensor(lengths, poles, area=100.0)
        np.testing.assert_allclose(F2[0, 1], F2[1, 0])

    def test_positive_semidefinite(self):
        """Eigenvalues of F2 must be >= 0."""
        lengths = np.array([10.0, 20.0, 15.0, 5.0])
        poles = np.array([0.0, 45.0, 90.0, 135.0])
        F2 = _compute_fabric_tensor(lengths, poles, area=100.0)
        eigvals = np.linalg.eigvalsh(F2)
        assert np.all(eigvals >= -1e-12)

    def test_isotropic_segments(self):
        """Uniformly distributed poles → nearly isotropic F2."""
        n = 360
        lengths = np.ones(n) * 10.0
        poles = np.linspace(0, 360, n, endpoint=False)
        F2 = _compute_fabric_tensor(lengths, poles, area=1.0)
        # Off-diagonal should be near zero, diagonals should be equal
        assert abs(F2[0, 1]) < F2[0, 0] * 0.05
        assert F2[0, 0] == pytest.approx(F2[1, 1], rel=0.05)

    def test_single_segment_pole_at_0(self):
        """Pole at 0° → n = [1, 0]. F2 = (L²/A) * [[1,0],[0,0]]."""
        F2 = _compute_fabric_tensor(
            np.array([10.0]), np.array([0.0]), area=100.0
        )
        expected = np.array([[1.0, 0.0], [0.0, 0.0]])
        np.testing.assert_allclose(F2, expected, atol=1e-12)

    def test_single_segment_pole_at_90(self):
        """Pole at 90° → n = [0, 1]. F2 = (L²/A) * [[0,0],[0,1]]."""
        F2 = _compute_fabric_tensor(
            np.array([10.0]), np.array([90.0]), area=100.0
        )
        expected = np.array([[0.0, 0.0], [0.0, 1.0]])
        np.testing.assert_allclose(F2, expected, atol=1e-12)


# =========================================================================
# Tests: crack tensor P
# =========================================================================

class TestCrackTensor:

    def test_symmetric(self):
        lengths = np.array([10.0, 20.0])
        poles = np.array([30.0, 120.0])
        apertures = np.array([0.001, 0.002])
        P = _compute_crack_tensor(lengths, poles, apertures, area=100.0)
        np.testing.assert_allclose(P[0, 1], P[1, 0])

    def test_scales_with_aperture_cubed(self):
        """Doubling aperture → 8x the tensor values."""
        lengths = np.array([10.0])
        poles = np.array([45.0])
        P1 = _compute_crack_tensor(lengths, poles, np.array([1.0]), area=100.0)
        P2 = _compute_crack_tensor(lengths, poles, np.array([2.0]), area=100.0)
        np.testing.assert_allclose(P2, P1 * 8.0, rtol=1e-12)


# =========================================================================
# Tests: permeability tensor K
# =========================================================================

class TestPermeabilityTensor:

    def test_result_type(self):
        net = _make_network([(0, 0, 50, 50)])
        result = compute_permeability(net)
        assert isinstance(result, PermeabilityResult)

    def test_K_symmetric(self):
        net = _make_network([(0, 0, 50, 50), (0, 50, 50, 0)])
        result = compute_permeability(net)
        np.testing.assert_allclose(result.K[0, 1], result.K[1, 0], atol=1e-20)

    def test_K_eigenvalues_non_negative(self):
        """Permeability eigenvalues must be >= 0."""
        net = _make_network([
            (0, 0, 100, 0), (0, 0, 0, 100),
            (0, 0, 70, 70), (30, 0, 0, 30),
        ])
        result = compute_permeability(net)
        assert result.K_max >= 0
        assert result.K_min >= -1e-15  # allow tiny numerical noise

    def test_K_max_perpendicular_to_dominant_set(self):
        """Permeability maximum is perpendicular to the fracture set.

        A set of N-S fractures (strike ≈ 0°, pole ≈ 90°) should produce
        maximum permeability in the E-W direction (along strike), because
        fluid flows parallel to fractures.
        """
        # All fractures oriented N-S
        segs = [(50 + i, 0, 50 + i, 100) for i in range(10)]
        net = _make_network(segs)
        result = compute_permeability(net)
        # K should be larger in the direction along strike (N-S)
        # which means K_22 (sin²α component) should dominate
        # Actually: poles at 90°, so P is concentrated at [0,1] direction
        # K = (λ/12)(tr(P)*I - P). If P ≈ [[0,0],[0,p]], then
        # K ≈ (λ/12)[[p,0],[0,0]] → K_11 dominates → flow is E-W
        # which is perpendicular to strike. Wait, that's perpendicular to poles.
        # Poles at 90° means fractures strike at 0°.
        # Flow is along strike (N-S) → K should be max along N-S.
        # But K = tr(P)*I - P removes the pole direction, leaving flow
        # in the perpendicular (strike) direction.
        # Actually K_11 = (λ/12)(P_22) and K_22 = (λ/12)(P_11)
        # P has n=[cos90,sin90]=[0,1], so P_22 >> P_11
        # Therefore K_11 >> K_22, meaning permeability is max at α=0 (N-S)
        # Hmm, but α=0 with cos²(0)=1 picks up K_11. So max perm at North.
        # N-S fractures → flow along N-S → max perm at 0° → correct.
        assert result.K[0, 0] > result.K[1, 1] * 5  # strong anisotropy

    def test_isotropic_network(self):
        """Uniformly oriented fractures → nearly isotropic K."""
        n = 36
        segs = []
        for i in range(n):
            angle_rad = np.deg2rad(i * 180.0 / n)
            dx = 50 * np.sin(angle_rad)
            dy = 50 * np.cos(angle_rad)
            segs.append((50 - dx, 50 - dy, 50 + dx, 50 + dy))
        net = _make_network(segs, bounds=(0, 100, 0, 100))
        result = compute_permeability(net)
        ratio = result.K_max / result.K_min if result.K_min > 0 else np.inf
        assert ratio < 1.5  # nearly isotropic

    def test_requires_domain_area(self):
        net = FractureNetwork(
            traces=[build_trace(np.array([[0, 0], [10, 10]]), 0)],
            domain_bounds=(0, 100, 0, 100),
        )
        with pytest.raises(ValueError, match="domain_area"):
            compute_permeability(net)

    def test_empty_network_raises(self):
        net = FractureNetwork(domain_area=100.0, domain_bounds=(0, 10, 0, 10))
        with pytest.raises(ValueError, match="no segments"):
            compute_permeability(net)


# =========================================================================
# Tests: aperture modes
# =========================================================================

class TestAperture:

    def test_constant_aperture(self):
        net = _make_network([(0, 0, 50, 50)])
        result = compute_permeability(net, aperture=0.01)
        assert np.all(result.apertures == 0.01)

    def test_power_law_aperture(self):
        net = _make_network([(0, 0, 50, 0), (0, 0, 100, 0)])
        result = compute_permeability(
            net, aperture_factor=0.001, aperture_exponent=0.5
        )
        # Aperture should differ for different lengths
        assert result.apertures[0] != result.apertures[1]
        # t = 0.001 * L^0.5
        expected_0 = 0.001 * 50.0 ** 0.5
        assert result.apertures[0] == pytest.approx(expected_0)

    def test_power_law_requires_exponent(self):
        net = _make_network([(0, 0, 50, 50)])
        with pytest.raises(ValueError, match="aperture_exponent"):
            compute_permeability(net, aperture_factor=0.001)


# =========================================================================
# Tests: polar form
# =========================================================================

class TestPolarForm:

    def test_length_361(self):
        net = _make_network([(0, 0, 50, 50)])
        result = compute_permeability(net)
        assert len(result.K_polar) == 361
        assert len(result.F2_polar) == 361
        assert len(result.alpha) == 361

    def test_periodic(self):
        """K(0) == K(2π) since they're the same direction."""
        net = _make_network([(0, 0, 50, 50), (0, 50, 50, 0)])
        result = compute_permeability(net)
        assert result.K_polar[0] == pytest.approx(result.K_polar[-1])


# =========================================================================
# Tests: integration with real data
# =========================================================================

class TestFaultsLiDAR:

    def test_smoke(self):
        from fracpaqpy.core.io import load_node_file
        net = load_node_file('tests/data/Faults_LiDAR.txt')
        result = compute_permeability(net, aperture=1e-3)

        assert result.K_max > 0
        assert result.K_min >= -1e-15
        assert result.K.shape == (2, 2)
        assert result.F2.shape == (2, 2)
        assert len(result.pole_angles) == net.n_segments

    def test_anisotropy(self):
        """Faults_LiDAR has a dominant NE-SW trend → anisotropic K."""
        from fracpaqpy.core.io import load_node_file
        net = load_node_file('tests/data/Faults_LiDAR.txt')
        result = compute_permeability(net, aperture=1e-3)
        ratio = result.K_max / result.K_min if result.K_min > 0 else np.inf
        # Should show some anisotropy (ratio > 1)
        assert ratio > 1.5
