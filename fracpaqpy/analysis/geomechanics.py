"""
Slip tendency and dilation tendency of fracture segments.

Given a 2-D stress state (σ1, σ2, θ), each segment is assigned a slip
tendency Ts and a dilation tendency Td based on its orientation relative
to the stress field.

Slip tendency
-------------
Morris, A., Ferrill, D.A. & Henderson, D.B. (1996).
Slip-tendency analysis and fault reactivation. Geology 24(3), 275-278.

    Ts = |τ / σn|

where σn and τ are the normal and shear tractions resolved on a plane
whose pole is perpendicular to the fracture strike:

    pole = segment_angle + 90° − θ
    σn   = σ1 cos²(pole) + σ2 sin²(pole)
    τ    = (σ1 − σ2) sin(pole) cos(pole)

Ts is normalised by the maximum possible Ts for the given stress ratio.

Dilation tendency
-----------------
    Td = (σ1 − σn) / (σ1 − σ2)

Td ranges from 0 (σn = σ1, plane perpendicular to σ1) to 1
(σn = σ2, plane parallel to σ1).

Parameters
----------
sigma1 : float
    Maximum principal stress (compressive positive).
sigma2 : float
    Minimum principal stress.
theta : float
    Orientation of σ1 measured from the Y-axis (North), in degrees.
    Same convention as fracture strike angles.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..core.data_model import FractureNetwork


# ---------------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------------

@dataclass
class GeomechanicsResult:
    """Per-segment slip and dilation tendency values."""

    slip_tendency: np.ndarray           # shape (n_segments,)
    slip_tendency_norm: np.ndarray      # normalised to [0, 1]
    dilation_tendency: np.ndarray       # shape (n_segments,), in [0, 1]
    ts_max: float                       # maximum possible Ts
    sigma1: float
    sigma2: float
    theta: float
    segment_angles: np.ndarray          # shape (n_segments,)
    pole_angles: np.ndarray             # shape (n_segments,), degrees
    normal_stress: np.ndarray           # σn per segment
    shear_stress: np.ndarray            # τ per segment


# ---------------------------------------------------------------------------
# Core computation
# ---------------------------------------------------------------------------

def _max_slip_tendency(sigma1: float, sigma2: float) -> float:
    """Maximum slip tendency over all orientations (analytical).

    For a 2-D stress state the maximum of |τ/σn| has a closed-form
    solution.  Let R = (σ1 − σ2) / (σ1 + σ2):

        Ts_max = R / √(1 − R²)

    This occurs at the angle α where cos(2α) = −R.  The formula avoids
    the discretisation error of the legacy 1°-scan approach.

    For σ1 = σ2 (hydrostatic) or σ1 + σ2 = 0, returns 0.
    """
    if sigma1 == sigma2:
        return 0.0
    s = sigma1 + sigma2
    if s == 0:
        return 0.0
    R = (sigma1 - sigma2) / s
    R2 = R ** 2
    if R2 >= 1.0:
        return np.inf
    return abs(R) / np.sqrt(1.0 - R2)


def resolve_stress(
    angles: np.ndarray,
    sigma1: float,
    sigma2: float,
    theta: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Resolve a 2-D principal stress state onto fracture planes.

    Parameters
    ----------
    angles : array_like
        Fracture strike angles (degrees from North).
    sigma1, sigma2 : float
        Principal stresses (compressive positive).  Not validated here.
    theta : float
        Orientation of σ1 from North, in degrees.

    Returns
    -------
    sn, tau, pole_deg : ndarray
        Normal stress, signed shear stress and pole angle (relative to σ1,
        degrees) for each plane.
    """
    angles = np.asarray(angles, dtype=float)
    pole_deg = angles + 90.0 - theta
    pole_rad = np.deg2rad(pole_deg)
    sn = sigma1 * np.cos(pole_rad) ** 2 + sigma2 * np.sin(pole_rad) ** 2
    tau = (sigma1 - sigma2) * np.sin(pole_rad) * np.cos(pole_rad)
    return sn, tau, pole_deg


def compute_geomechanics(
    network: FractureNetwork,
    sigma1: float,
    sigma2: float,
    theta: float = 0.0,
) -> GeomechanicsResult:
    """Compute slip and dilation tendency for every segment.

    Parameters
    ----------
    network : FractureNetwork
    sigma1 : float
        Maximum principal stress (compressive positive).  Must be > 0.
    sigma2 : float
        Minimum principal stress.  Must be > 0 and satisfy
        ``sigma1 >= sigma2``.  Tensile (negative) or zero stresses are
        rejected: in the geological convention all stresses are
        compressive and positive.
    theta : float
        Orientation of σ1 from Y-axis (North), in degrees (default 0 = N-S).

    Returns
    -------
    GeomechanicsResult
    """
    if sigma1 <= 0 or sigma2 <= 0:
        raise ValueError(
            f"Stresses must be positive (compressive): got sigma1={sigma1}, "
            f"sigma2={sigma2}."
        )
    if sigma1 < sigma2:
        raise ValueError(
            f"sigma1 ({sigma1}) must be >= sigma2 ({sigma2})."
        )

    # Collect all segment angles
    angles = np.array([
        seg.angle
        for trace in network.traces
        for seg in trace.segments
    ])

    # Normal and shear stress on each plane (pole perpendicular to strike,
    # rotated into the stress frame)
    sn, tau, pole_deg = resolve_stress(angles, sigma1, sigma2, theta)

    # Slip tendency
    ts_max = _max_slip_tendency(sigma1, sigma2)
    with np.errstate(divide="ignore", invalid="ignore"):
        ts = np.abs(tau / sn)
    ts = np.where(np.isfinite(ts), ts, 0.0)

    if ts_max > 0:
        ts_norm = ts / ts_max
    else:
        ts_norm = np.zeros_like(ts)

    # Dilation tendency
    if sigma1 != sigma2:
        td = (sigma1 - sn) / (sigma1 - sigma2)
    else:
        td = np.zeros_like(sn)

    return GeomechanicsResult(
        slip_tendency=ts,
        slip_tendency_norm=ts_norm,
        dilation_tendency=td,
        ts_max=ts_max,
        sigma1=sigma1,
        sigma2=sigma2,
        theta=theta,
        segment_angles=angles,
        pole_angles=pole_deg,
        normal_stress=sn,
        shear_stress=tau,
    )
