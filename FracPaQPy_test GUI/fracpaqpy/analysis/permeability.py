"""
Oda (1986) crack tensor and permeability estimation.

The crack tensor approach uses fracture segment orientations and lengths
(plus apertures) to derive a 2nd-rank permeability tensor for the
fractured rock mass under a parallel-plate flow assumption.

Pipeline
--------
1. Compute the **fabric tensor F2** (2nd-rank, Oda 1986):
       F2_{ij} = (1/A) Σ L_p² n_i n_j
   where n = [cos(pole), sin(pole)] is the unit pole to each segment
   (perpendicular to strike), L is segment length, and A is domain area.

2. Compute the **crack tensor P** (incorporating aperture t):
       P_{ij} = (1/A) Σ t_p³ L_p n_i n_j
   Aperture can be a constant or a power-law function of length:
       t = a · L^b

3. Derive the **permeability tensor K** (parallel plate):
       K = (λ/12) · (tr(P) · I − P)
   where λ is a dimensionless connectivity factor (default 1).

Reference
---------
Oda, M. (1986). An equivalent continuum model for coupled stress and
fluid flow analysis in jointed rock masses. Water Resour. Res. 22(13),
1845-1856.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..core.data_model import FractureNetwork


# ---------------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------------

@dataclass
class PermeabilityResult:
    """Result of the Oda crack-tensor permeability calculation."""

    F2: np.ndarray                # (2, 2) fabric tensor
    P: np.ndarray                 # (2, 2) crack tensor (with aperture)
    K: np.ndarray                 # (2, 2) permeability tensor
    K_max: float                  # maximum eigenvalue of K
    K_min: float                  # minimum eigenvalue of K
    K_eigvecs: np.ndarray         # (2, 2) eigenvectors
    K_polar: np.ndarray           # (361,) polar form of K
    F2_polar: np.ndarray          # (361,) polar form of F2
    alpha: np.ndarray             # (361,) angles in radians for polar plot
    pole_angles: np.ndarray       # per-segment pole angles (degrees)
    apertures: np.ndarray         # per-segment aperture values
    domain_area: float
    connectivity: float           # λ parameter


# ---------------------------------------------------------------------------
# Core computation
# ---------------------------------------------------------------------------

def _compute_fabric_tensor(
    lengths: np.ndarray,
    pole_deg: np.ndarray,
    area: float,
) -> np.ndarray:
    """Compute the 2nd-rank fabric tensor F2 (Oda 1986).

    F2_{ij} = (1/A) Σ L² n_i n_j

    where n = [cos(pole), sin(pole)].
    """
    pole_rad = np.deg2rad(pole_deg)
    n = np.column_stack([np.cos(pole_rad), np.sin(pole_rad)])  # (N, 2)
    weights = lengths ** 2 / area  # (N,)

    # F2 = Σ w_p * outer(n_p, n_p)  →  vectorised as n.T @ diag(w) @ n
    F2 = (n * weights[:, None]).T @ n
    return F2


def _compute_crack_tensor(
    lengths: np.ndarray,
    pole_deg: np.ndarray,
    apertures: np.ndarray,
    area: float,
) -> np.ndarray:
    """Compute the 2nd-rank crack tensor P (Oda 1986, with aperture).

    P_{ij} = (1/A) Σ t³ L n_i n_j
    """
    pole_rad = np.deg2rad(pole_deg)
    n = np.column_stack([np.cos(pole_rad), np.sin(pole_rad)])
    weights = apertures ** 3 * lengths / area

    P = (n * weights[:, None]).T @ n
    return P


def _polar_form(tensor: np.ndarray, alpha: np.ndarray) -> np.ndarray:
    """Evaluate a 2x2 symmetric tensor in polar form.

    T(α) = T₁₁ cos²α + 2 T₁₂ cosα sinα + T₂₂ sin²α
    """
    c = np.cos(alpha)
    s = np.sin(alpha)
    return tensor[0, 0] * c ** 2 + 2 * tensor[0, 1] * c * s + tensor[1, 1] * s ** 2


def compute_permeability(
    network: FractureNetwork,
    aperture: float = 1e-3,
    aperture_factor: float | None = None,
    aperture_exponent: float | None = None,
    connectivity: float = 1.0,
) -> PermeabilityResult:
    """Compute the Oda permeability tensor for a fracture network.

    Parameters
    ----------
    network : FractureNetwork
        Must have ``domain_area`` and ``domain_bounds`` set.
    aperture : float
        Constant aperture in map units (default 1e-3).
        Ignored if *aperture_factor* is provided.
    aperture_factor : float, optional
        If given, aperture is computed as ``factor * length ** exponent``
        (power-law aperture–length scaling).
    aperture_exponent : float, optional
        Exponent for power-law scaling (required if *aperture_factor* is set).
    connectivity : float
        Dimensionless connectivity parameter λ (default 1.0).

    Returns
    -------
    PermeabilityResult
    """
    if network.domain_area is None or network.domain_area <= 0:
        raise ValueError(
            "FractureNetwork.domain_area must be set and > 0."
        )

    # Collect segment lengths and angles
    lengths = np.array([
        seg.length for trace in network.traces for seg in trace.segments
    ])
    angles = np.array([
        seg.angle for trace in network.traces for seg in trace.segments
    ])

    if len(lengths) == 0:
        raise ValueError("Network has no segments.")

    # Pole angles: perpendicular to strike
    pole_deg = angles + 90.0

    # Apertures
    if aperture_factor is not None:
        if aperture_exponent is None:
            raise ValueError(
                "aperture_exponent is required when aperture_factor is set."
            )
        apertures = aperture_factor * lengths ** aperture_exponent
    else:
        apertures = np.full_like(lengths, aperture)

    area = network.domain_area

    # Fabric tensor
    F2 = _compute_fabric_tensor(lengths, pole_deg, area)

    # Crack tensor
    P = _compute_crack_tensor(lengths, pole_deg, apertures, area)

    # Permeability tensor: K = (λ/12) * (tr(P) * I - P)
    I2 = np.eye(2)
    K = (connectivity / 12.0) * (np.trace(P) * I2 - P)

    # Eigenvalues / eigenvectors
    eigvals, eigvecs = np.linalg.eigh(K)
    K_max = float(eigvals.max())
    K_min = float(eigvals.min())

    # Polar forms (0° to 360° in 1° increments, 361 points)
    alpha = np.linspace(0, 2 * np.pi, 361)
    K_polar = _polar_form(K, alpha)
    F2_polar = _polar_form(F2, alpha)

    return PermeabilityResult(
        F2=F2,
        P=P,
        K=K,
        K_max=K_max,
        K_min=K_min,
        K_eigvecs=eigvecs,
        K_polar=K_polar,
        F2_polar=F2_polar,
        alpha=alpha,
        pole_angles=pole_deg,
        apertures=apertures,
        domain_area=area,
        connectivity=connectivity,
    )
