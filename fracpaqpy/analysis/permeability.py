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
       K = (λ/12) · (tr(P) · I − P) + K_matrix
   where λ is a dimensionless connectivity factor in [0, 1] (default 1).

Optional extensions after Brown & Bruhn (1998), all off by default:

* aperture t = c0 + c1 tanh(L / c2) (B&B98 Fig. 3);
* λ fitted from F0 = tr(F2) = Σ L²/A with B&B98 eq. 8 (×12, as the 1/12
  is kept separate here), set to 0 when the mean number of intersections
  per line of the equivalent random-stick network, N⟨A_ex⟩/A (Balberg et
  al. 1984, computed on whole traces), is below a threshold (default 3.6);
* an anisotropic matrix permeability added to the fracture tensor;
* stress-dependent aperture: shear dilation of slipping fractures
  (τ > μσn, slip = βL, aperture variance from B&B98 eq. 13) followed by
  Walsh closure δ = a + σe ln σn (B&B98 eq. 12) with σe = t/6, a = t/3
  (B&B98 Table 1) and a 1e-6 m aperture floor.  Stresses are in MPa
  (compressive positive) and lengths must be converted to metres with
  ``metres_per_unit``.

References
----------
Oda, M. (1986). An equivalent continuum model for coupled stress and
fluid flow analysis in jointed rock masses. Water Resour. Res. 22(13),
1845-1856.

Brown, S.R. & Bruhn, R.L. (1998). Fluid permeability of deformable
fracture networks. J. Geophys. Res. 103(B2), 2489-2500.

Balberg, I., Anderson, C.H., Alexander, S. & Wagner, N. (1984).
Excluded volume and its relation to the onset of percolation.
Phys. Rev. B 30(7), 3933-3943.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
from scipy.special import gamma

from ..core.data_model import FractureNetwork
from .geomechanics import resolve_stress


class PermeabilityWarning(UserWarning):
    """A permeability result that should be treated with caution."""


# Brown & Bruhn (1998) eq. 8, in the Oda2d convention (includes the 1/12).
LAMBDA_FIT_INTERCEPT = 0.0162
LAMBDA_FIT_SLOPE = 0.0021
LAMBDA_FIT_F0_RANGE = (7.0, 22.0)   # F0 range of the data behind eq. 8
# Critical mean number of intersections per line for 2-D sticks.
PERCOLATION_THRESHOLD = 3.6
# Aperture floor after Walsh closure (metres), as in Brown & Bruhn (1998).
MIN_APERTURE_M = 1.0e-6
DEFAULT_SLIP = dict(C=8.3e-6, D=2.41, mu=0.6, beta=0.001)   # B&B98 Table 1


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
    connectivity: float           # λ used (fixed value, or the fitted one)
    # --- additions (Brown & Bruhn 1998 options) ---------------------------
    K_fracture: np.ndarray = None           # (2, 2) fracture part of K
    K_matrix: np.ndarray = None             # (2, 2) matrix part of K
    K_max_azimuth: float = 0.0              # azimuth of K_max, degrees from N, [0, 180)
    apertures_initial: np.ndarray = None    # before slip and closure
    slipped: np.ndarray = None              # bool per segment
    normal_stress: np.ndarray = None        # σn per segment (MPa), if stress given
    shear_stress: np.ndarray = None         # τ per segment (MPa), if stress given
    connectivity_mode: str = "fixed"        # "fixed" | "fit"
    F0: float = 0.0                         # tr(F2) = Σ L²/A
    intersections_per_line: float | None = None   # N<A_ex>/A on whole traces (fit)
    connections_per_line: float | None = None     # observed C_L from I-Y-X nodes (fit)
    connectivity_threshold: float | None = None
    metres_per_unit: float | None = None
    warnings: list = field(default_factory=list)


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


def intersections_per_line(lengths, strikes, area, chunk=2000) -> float:
    """Mean number of intersections per line of a random-stick network.

    N⟨A_ex⟩/A with the excluded area ⟨A_ex⟩ = ⟨L_i L_j |sin(θ_i − θ_j)|⟩
    (Balberg et al. 1984), i.e. Σ_ij L_i L_j |sin Δθ| / (N A).  It
    percolates above about 3.6 (``PERCOLATION_THRESHOLD``).
    """
    L = np.asarray(lengths, dtype=float)
    th = np.deg2rad(np.asarray(strikes, dtype=float))
    n = len(L)
    if n == 0 or area <= 0:
        return 0.0
    total = 0.0
    for start in range(0, n, chunk):
        sl = slice(start, start + chunk)
        s = np.abs(np.sin(th[sl, None] - th[None, :]))
        total += float(L[sl] @ s @ L)
    return total / (n * area)


def connections_per_line(network: FractureNetwork) -> float | None:
    """C_L = 4 (N_Y + N_X) / (N_I + N_Y) from classified nodes, or None."""
    nI, nY, nX = (len(network.nodes_I), len(network.nodes_Y), len(network.nodes_X))
    if nI + nY + nX == 0 or nI + nY == 0:
        return None
    return 4.0 * (nY + nX) / (nI + nY)


def lambda_fit(F0: float) -> float:
    """λ in [0, 1] (1/12 separate) from Brown & Bruhn (1998) eq. 8."""
    return float(min(12.0 * (LAMBDA_FIT_INTERCEPT + LAMBDA_FIT_SLOPE * F0), 1.0))


def slip_aperture_variance(slip, C, D):
    """Aperture variance created by shear offset ``slip`` (metres).

    Brown & Bruhn (1998) eq. 13 (Brown 1995):
    σ² = −C π s^(α−1) sec(απ/2) / (2^(α−1) Γ((α+1)/2)²),  α = 7 − 2D.
    """
    alpha = 7.0 - 2.0 * D
    denom = 2.0 ** (alpha - 1.0) * gamma((alpha + 1.0) / 2.0) ** 2
    return -C * np.pi * np.asarray(slip, float) ** (alpha - 1.0) \
        / np.cos(alpha * np.pi / 2.0) / denom


def walsh_closure(aperture, sn):
    """Aperture after Walsh closure, δ = a + σe ln σn (σn in MPa).

    σe = t/6 and a = t/3 (Brown & Bruhn 1998, Table 1); no closure below
    σn = exp(−a/σe) = e⁻²; when δ > t the aperture is set to 1e-6 m.
    """
    t = np.asarray(aperture, float)
    sn = np.asarray(sn, float)
    sigma_e = t / 6.0
    a = 2.0 * sigma_e
    with np.errstate(divide="ignore", invalid="ignore"):
        delta = np.where(sn < np.exp(-2.0), 0.0, a + sigma_e * np.log(np.maximum(sn, 1e-300)))
    return np.where(delta > t, MIN_APERTURE_M, t - delta)


def _matrix_tensor(kmax, kmin, azimuth):
    """Matrix permeability in the (x1 = North, x2 = East) frame."""
    a = np.deg2rad(azimuth)
    d = np.array([np.cos(a), np.sin(a)])
    m = np.array([-np.sin(a), np.cos(a)])
    return kmax * np.outer(d, d) + kmin * np.outer(m, m)


def compute_permeability(
    network: FractureNetwork,
    aperture: float = 1e-3,
    aperture_factor: float | None = None,
    aperture_exponent: float | None = None,
    connectivity: float | str = 1.0,
    *,
    aperture_model: str | None = None,
    aperture_tanh: tuple = (0.0, 1e-3, 100.0),
    scale_with: str = "segment",
    connectivity_threshold: float | None = PERCOLATION_THRESHOLD,
    matrix_permeability: tuple | None = None,
    stress: tuple | None = None,
    closure: bool = False,
    slip: dict | None = None,
    slip_rule: str = "variance",
    metres_per_unit: float | None = None,
) -> PermeabilityResult:
    """Compute the Oda permeability tensor for a fracture network.

    Parameters
    ----------
    network : FractureNetwork
        Must have ``domain_area`` set.
    aperture : float
        Constant aperture (default 1e-3), in map units, or in metres when
        *metres_per_unit* is given.
    aperture_factor, aperture_exponent : float, optional
        Power-law aperture ``factor * length ** exponent``.  Giving
        *aperture_factor* selects this law (as before).
    connectivity : float or "fit"
        λ in [0, 1] (1/12 kept separate; default 1), or ``"fit"`` to use
        Brown & Bruhn (1998) eq. 8 with F0 = tr(F2), capped at 1.
    aperture_model : {"constant", "power_law", "tanh"}, optional
        Explicit choice of aperture law.  Default: "power_law" if
        *aperture_factor* is given, else "constant".
    aperture_tanh : (c0, c1, c2)
        ``t = c0 + c1 tanh(L / c2)``; default (0, 1e-3, 100), the Brown &
        Bruhn (1998) example (about 1 mm for long fractures).
    scale_with : {"segment", "trace"}
        Length used by the aperture laws and for the amount of slip: the
        segment's own length (default, as the power law has always done) or
        the length of the whole trace it belongs to.
    connectivity_threshold : float or None
        With ``connectivity="fit"``: λ = 0 when the mean number of
        intersections per line (whole traces) is below this value
        (default 3.6).  None switches the threshold off.
    matrix_permeability : (k_max, k_min, azimuth), optional
        Matrix (host rock) permeability, same units as K, added to the
        fracture tensor.  None (default): impermeable host rock.
    stress : (sigma1, sigma2, azimuth), optional
        Principal stresses in MPa, compressive positive, sigma1 >= sigma2 > 0,
        sigma1 azimuth in degrees from North (as ``compute_geomechanics``).
        Required by *closure* and *slip*.
    closure : bool
        Apply Walsh closure under the normal stress.
    slip : dict, optional
        Shear dilation of fractures with τ > μ σn: keys C, D, mu, beta
        (defaults from Brown & Bruhn 1998 Table 1, ``DEFAULT_SLIP``).
    slip_rule : {"variance", "table1"}
        Aperture of a slipped fracture: ``"variance"`` (default)
        t = sqrt(t0² + 9σ²), or ``"table1"`` t = t0 + 3σ as in Brown & Bruhn.
    metres_per_unit : float, optional
        Metres per map unit.  Required with *closure* or *slip*.  When given,
        lengths are converted to metres, apertures are in metres and K in m².

    Returns
    -------
    PermeabilityResult
    """
    if network.domain_area is None or network.domain_area <= 0:
        raise ValueError(
            "FractureNetwork.domain_area must be set and > 0."
        )

    segs = [(seg, ti) for ti, trace in enumerate(network.traces) for seg in trace.segments]
    lengths = np.array([seg.length for seg, _ in segs])
    angles = np.array([seg.angle for seg, _ in segs])
    trace_index = np.array([ti for _, ti in segs], dtype=int)

    if len(lengths) == 0:
        raise ValueError("Network has no segments.")

    notes: list[str] = []

    # ---- units ------------------------------------------------------------
    stress_dependent = closure or slip is not None
    if stress_dependent and stress is None:
        raise ValueError("closure and slip need a stress state (sigma1, sigma2, azimuth).")
    if metres_per_unit is not None:
        if not np.isfinite(metres_per_unit) or metres_per_unit <= 0:
            raise ValueError("metres_per_unit must be > 0.")
    elif stress_dependent:
        raise ValueError(
            "metres_per_unit is required with closure or slip: slip lengths, the "
            "aperture floor and the slip constant C are in metres."
        )
    to_m = 1.0 if metres_per_unit is None else float(metres_per_unit)

    # Pole angles: perpendicular to strike
    pole_deg = angles + 90.0
    area = network.domain_area

    # ---- apertures --------------------------------------------------------
    if aperture_model is None:
        aperture_model = "power_law" if aperture_factor is not None else "constant"
    if scale_with not in ("segment", "trace"):
        raise ValueError("scale_with must be 'segment' or 'trace'.")
    trace_lengths = np.array([t.polyline_length for t in network.traces])
    law_lengths = (lengths if scale_with == "segment" else trace_lengths[trace_index]) * to_m

    if aperture_model == "power_law":
        if aperture_factor is None or aperture_exponent is None:
            raise ValueError(
                "aperture_exponent is required when aperture_factor is set."
            )
        apertures = aperture_factor * law_lengths ** aperture_exponent
    elif aperture_model == "tanh":
        c0, c1, c2 = (float(v) for v in aperture_tanh)
        if c2 <= 0:
            raise ValueError("aperture_tanh: c2 must be > 0.")
        apertures = c0 + c1 * np.tanh(law_lengths / c2)
        if np.any(apertures <= 0):
            raise ValueError("aperture_tanh gives non-positive apertures.")
    elif aperture_model == "constant":
        apertures = np.full_like(lengths, aperture, dtype=float)
    else:
        raise ValueError(f"Unknown aperture_model {aperture_model!r}.")
    apertures_initial = np.array(apertures, dtype=float)

    # ---- stress-dependent aperture -----------------------------------------
    slipped = np.zeros(len(lengths), dtype=bool)
    sn = tau = None
    if stress is not None:
        s1, s2, theta = (float(v) for v in stress)
        if s1 <= 0 or s2 <= 0:
            raise ValueError(
                f"Stresses must be positive (compressive): got sigma1={s1}, sigma2={s2}."
            )
        if s1 < s2:
            raise ValueError(f"sigma1 ({s1}) must be >= sigma2 ({s2}).")
        sn, tau, _ = resolve_stress(angles, s1, s2, theta)
    if slip is not None:
        prm = {**DEFAULT_SLIP, **slip}
        unknown = set(prm) - set(DEFAULT_SLIP)
        if unknown:
            raise ValueError(f"Unknown slip parameters: {sorted(unknown)}.")
        C, D, mu, beta = (float(prm[k]) for k in ("C", "D", "mu", "beta"))
        if C <= 0:
            raise ValueError("slip: C must be > 0.")
        if not 2.0 < D < 3.0:
            raise ValueError("slip: D must be between 2 and 3.")
        if mu < 0:
            raise ValueError("slip: mu must be >= 0.")
        if not 0.0 < beta <= 1.0:
            raise ValueError("slip: beta must be in (0, 1].")
        if slip_rule not in ("variance", "table1"):
            raise ValueError("slip_rule must be 'variance' or 'table1'.")
        slipped = np.abs(tau) > mu * sn
        var = slip_aperture_variance(beta * law_lengths[slipped], C, D)
        t0s = apertures[slipped]
        if slip_rule == "variance":
            apertures[slipped] = np.sqrt(t0s ** 2 + 9.0 * var)
        else:
            apertures[slipped] = t0s + 3.0 * np.sqrt(var)
    if closure:
        apertures = walsh_closure(apertures, sn)
    if stress_dependent:
        notes.append(
            f"Units: 1 map unit = {to_m:g} m, stresses in MPa, apertures in m, "
            "K in m^2."
        )

    # Fabric tensor
    F2 = _compute_fabric_tensor(lengths, pole_deg, area)
    F0 = float(np.trace(F2))

    # Crack tensor (in metres if metres_per_unit is given)
    P = _compute_crack_tensor(lengths * to_m, pole_deg, apertures, area * to_m ** 2)

    # ---- connectivity -----------------------------------------------------
    n_ex = c_l = None
    threshold = None
    if isinstance(connectivity, str):
        if connectivity != "fit":
            raise ValueError("connectivity must be a number in [0, 1] or 'fit'.")
        mode = "fit"
        lam = lambda_fit(F0)
        lo, hi = LAMBDA_FIT_F0_RANGE
        if not lo <= F0 <= hi:
            notes.append(
                f"F0 = {F0:.3g} is outside {lo:g}-{hi:g}, the range of the data behind "
                "the lambda fit (Brown & Bruhn 1998 eq. 8): the fit is extrapolated."
            )
        n_ex = intersections_per_line(
            trace_lengths, [t.mean_angle for t in network.traces], area)
        c_l = connections_per_line(network)
        threshold = connectivity_threshold
        if threshold is not None and n_ex < threshold:
            lam = 0.0
            notes.append(
                f"Intersections per line {n_ex:.3g} < threshold {threshold:g}: "
                "lambda = 0 (network below the percolation threshold)."
            )
        if c_l is not None and n_ex > 0 and c_l > 0 and max(c_l / n_ex, n_ex / c_l) > 3.0:
            more = "more" if c_l > n_ex else "less"
            notes.append(
                f"Observed connections per line C_L = {c_l:.3g} vs {n_ex:.3g} expected for "
                f"randomly placed fractures: the network is {more} connected than Oda's "
                "random-position model assumes; treat K with caution."
            )
    else:
        mode = "fixed"
        lam = float(connectivity)
        if not 0.0 <= lam <= 1.0:
            raise ValueError("connectivity must be between 0 and 1.")

    # Permeability tensor: K = (λ/12) * (tr(P) * I - P) + K_matrix
    I2 = np.eye(2)
    K_fracture = (lam / 12.0) * (np.trace(P) * I2 - P)
    if matrix_permeability is not None:
        kmax, kmin, kaz = (float(v) for v in matrix_permeability)
        if kmin < 0 or kmax < kmin:
            raise ValueError("matrix_permeability: need k_max >= k_min >= 0.")
        K_matrix = _matrix_tensor(kmax, kmin, kaz)
    else:
        K_matrix = np.zeros((2, 2))
    K = K_fracture + K_matrix

    # Eigenvalues / eigenvectors
    eigvals, eigvecs = np.linalg.eigh(K)
    K_max = float(eigvals.max())
    K_min = float(eigvals.min())
    e = eigvecs[:, int(np.argmax(eigvals))]
    K_max_azimuth = float(np.mod(np.degrees(np.arctan2(e[1], e[0])), 180.0))

    # Polar forms (0° to 360° in 1° increments, 361 points)
    alpha = np.linspace(0, 2 * np.pi, 361)
    K_polar = _polar_form(K, alpha)
    F2_polar = _polar_form(F2, alpha)

    for msg in notes:
        if not msg.startswith("Units:"):
            warnings.warn(msg, PermeabilityWarning, stacklevel=2)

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
        connectivity=lam,
        K_fracture=K_fracture,
        K_matrix=K_matrix,
        K_max_azimuth=K_max_azimuth,
        apertures_initial=apertures_initial,
        slipped=slipped,
        normal_stress=sn,
        shear_stress=tau,
        connectivity_mode=mode,
        F0=F0,
        intersections_per_line=n_ex,
        connections_per_line=c_l,
        connectivity_threshold=threshold,
        metres_per_unit=metres_per_unit,
        warnings=notes,
    )
