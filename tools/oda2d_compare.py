"""Compare the Oda2d code (Brown & Bruhn 1998) with FracPaQPy's
``compute_permeability`` (Oda 1986).

This is a stage-one testing script: it does not modify either code base.

It runs three things on the same inputs:

1. ``port``      -- the Python port in ``legacy/Oda2d/`` (bugs fixed in place, see
                    ``docs/oda2d_comparison.md``), driven by scripted answers
                    to its ``input()`` prompts (path shim, no restructuring of
                    the folder).
2. ``reference`` -- an independent vectorised re-implementation of the
                    formulas of ``oda2d.m`` with the same fixes (one pole per
                    fracture, ``a S a^T`` stress rotation in ``slipopen``, no
                    crash when a fracture does not slip, strict slip test
                    tau > mu sigma_n, Gamma((alpha+1)/2) in the slip
                    variance and Walsh a = t0/3, sigma_e = t0/6 as in
                    Brown & Bruhn 1998, eq. 13 and Table 1).
3. ``fracpaqpy`` -- ``fracpaqpy.analysis.permeability.compute_permeability``.

Conventions used for the conversion
-----------------------------------
* Oda2d: x1 = East (right), x2 = North (up); trace angle ``theta`` measured
  counter-clockwise from +x1, in [0, 180].
* FracPaQPy: segment ``angle`` = geological strike, clockwise from North, in
  [0, 180).  Tensors are expressed in an (x1 = North, x2 = East) frame.
* strike = (90 - theta) mod 180, and the same relation converts a principal
  direction measured CCW from East into an azimuth from North.
* Oda2d's ``lambda`` already contains the 1/12 of the cubic law (lambfit caps
  it at 0.0833); FracPaQPy keeps the 1/12 separate, so
  lambda_FracPaQPy = 12 * lambda_Oda2d.

Run from the repository root::

    python tools/oda2d_compare.py            # prints markdown tables
"""

from __future__ import annotations

import builtins
import contextlib
import importlib
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ODA_DIR = ROOT / "legacy" / "Oda2d"
LIDAR = ROOT / "tests" / "data" / "Faults_LiDAR.txt"

sys.path.insert(0, str(ROOT))
from fracpaqpy.analysis.permeability import compute_permeability  # noqa: E402
from fracpaqpy.core.data_model import FractureNetwork, build_trace  # noqa: E402
from fracpaqpy.core.io import load_node_file  # noqa: E402


# ---------------------------------------------------------------------------
# Angle conversions
# ---------------------------------------------------------------------------

def theta_to_strike(theta):
    """Oda2d trace angle (CCW from East) -> geological strike (CW from North)."""
    return np.mod(90.0 - np.asarray(theta, float), 180.0)


strike_to_theta = theta_to_strike  # the map is its own inverse (mod 180)


def ccw_east_to_azimuth(phi):
    """Direction CCW from East (Oda2d getangle) -> azimuth from North in [0, 180)."""
    return float(np.mod(90.0 - phi, 180.0))


# ---------------------------------------------------------------------------
# 1. The unmodified Python port
# ---------------------------------------------------------------------------

def run_oda2d_port(datafile, area="", c0="", stress="", s_orient="",
                   kmatrix="", k_orient="", slip="n", slip_params=""):
    """Run ``legacy/Oda2d/oda2d.py`` unchanged, answering its prompts.

    The port returns nothing, so the fabric and permeability tensors are
    captured by wrapping ``dperm`` (called once with the fabric tensor and
    once with KP), ``getangle`` (principal directions) and ``lambfit`` (F0).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    answers = [str(datafile), area, c0, "n", stress, s_orient, kmatrix,
               k_orient, "", slip]
    if slip == "y":
        answers.append(slip_params)
    answers.append("")
    it = iter(answers)

    sys.path.insert(0, str(ODA_DIR))
    try:
        mod = importlib.import_module("oda2d")
        cap = {"dperm": [], "phi": []}
        orig_dperm, orig_getangle, orig_lambfit = mod.dperm, mod.getangle, mod.lambfit

        def dperm(T, T1):
            cap["dperm"].append((np.array(T, float), float(T1)))
            return orig_dperm(T, T1)

        def getangle(n1, n2):
            phi = orig_getangle(n1, n2)
            cap["phi"].append(float(phi))
            return phi

        def lambfit(F0):
            cap["F0"] = float(F0)
            cap["lambda"] = float(orig_lambfit(F0))
            return cap["lambda"]

        mod.dperm, mod.getangle, mod.lambfit = dperm, getangle, lambfit
        old_input, old_show = builtins.input, plt.show
        builtins.input = lambda prompt="": next(it)
        plt.show = lambda *a, **k: None
        try:
            with contextlib.redirect_stdout(None):
                mod.oda2d()
        finally:
            builtins.input, plt.show = old_input, old_show
            mod.dperm, mod.getangle, mod.lambfit = orig_dperm, orig_getangle, orig_lambfit
            plt.close("all")
    finally:
        sys.path.remove(str(ODA_DIR))

    (F, _), (K, _) = cap["dperm"]
    return _summary(F, K, cap["lambda"], fabric_phi=cap["phi"][0],
                    perm_phi=cap["phi"][1], F0=cap["F0"])


# ---------------------------------------------------------------------------
# 2. Corrected reference implementation of oda2d.m
# ---------------------------------------------------------------------------

def _rot(deg):
    """The rotation used in oda2d.m for S and Kmatrix (orient = -deg)."""
    o = -np.deg2rad(deg)
    return np.array([[np.cos(o), np.sin(o)], [-np.sin(o), np.cos(o)]])


def polvect(theta):
    """Vectorised polvect.m: unit pole (x1 = East, x2 = North) to a trace."""
    a = np.deg2rad(np.asarray(theta, float))
    if np.any(np.asarray(theta) > 180):
        raise ValueError("angle greater than 180 degrees")
    return np.column_stack([-np.sin(a), np.cos(a)])


def lambfit(F0, threshold=None):
    """Brown & Bruhn (1998) eq. 8, as in the port (Oda2d convention, includes
    the 1/12).  ``threshold``: lambda = 0 when F0 is below it (Roberto, Q2b)."""
    if threshold is not None and F0 < threshold:
        return 0.0
    return min(0.0162 + 0.0021 * F0, 1.0 / 12.0)


def lambfit_code(F0):
    """Coefficients of the original lambfit.m (not the published eq. 8)."""
    return min(0.0210 + 0.0017 * F0, 0.0833)


def percolation_parameter(lengths, strikes, area):
    """Mean number of intersections per line for randomly placed sticks,
    N <A_ex> / A with <A_ex> = <L_i L_j |sin(theta_i - theta_j)|>
    (Balberg et al. 1984).  Critical value about 3.6 in 2D."""
    L = np.asarray(lengths, float)
    th = np.deg2rad(strikes)
    s = np.abs(np.sin(th[:, None] - th[None, :]))
    return float(len(L) * (L[:, None] * L[None, :] * s).mean() / area)


def slipopen(t0, diam, n, S, C, D, mu, F):
    """slipopen.m with the stress rotation fixed to a S a^T.

    Returns (t, m0); m0 is None when the fracture does not slip.
    """
    alpha = 7 - 2 * D
    a = np.array([[n[0], n[1]], [-n[1], n[0]]])
    s = a @ S @ a.T
    sn, ss = s[0, 0], abs(s[0, 1])
    if ss > mu * sn:
        from scipy.special import gamma
        slip = F * diam
        denom = 2 ** (alpha - 1) * gamma((alpha + 1) / 2) ** 2
        m0 = -C * (np.pi * slip ** (alpha - 1) / np.cos(alpha * np.pi / 2)) / denom
        return t0 + 3 * np.sqrt(m0), m0
    return t0, None


def walsh(t0, n, S, A, B):
    """walsh.m unchanged: closure = A + B ln(sn), clamped to t0 - 1e-6."""
    sn = n @ S @ n
    closure = 0.0 if sn < np.exp(-A / B) else A + B * np.log(sn)
    if closure > t0:
        closure = t0 - 1.0e-6
    return t0 - closure


def oda2d_reference(theta, diam, area=1.0, c0=(0.0, 0.001, 100.0),
                    apertures=None, stress=(0.0, 0.0), s_orient=0.0,
                    kmatrix=(0.0, 0.0), k_orient=0.0, slip=None, lam=None,
                    slip_rule="code"):
    """What oda2d.m computes once its bugs are fixed.

    ``apertures`` overrides the tanh law ``t0 = c0[0] + c0[1] tanh(L / c0[2])``.
    ``slip`` = (C, D, mu, F) switches on slipopen.  ``lam`` overrides lambfit
    (Oda2d convention: includes the 1/12); ``"code"`` uses the original
    lambfit.m coefficients.

    ``slip_rule`` (open question Q9) sets the aperture and Walsh sigma_e of a
    fracture that slips, with s_slip = sqrt(m0):

    * ``"code"``     t = t0 + 3 s_slip, sigma_e = s_slip   (original code, port)
    * ``"table1"``   t = t0 + 3 s_slip, sigma_e = t / 6     (Table 1 on the new t)
    * ``"variance"`` t = 3 sqrt((t0/3)^2 + s_slip^2), sigma_e = t / 6
                     (independent variances add; mean aperture = 3 sigma)

    In every case a = 2 sigma_e (B&B98 Table 1).
    """
    theta = np.asarray(theta, float)
    diam = np.asarray(diam, float)
    S = _rot(s_orient) @ np.diag(stress) @ _rot(s_orient).T
    Km = _rot(k_orient) @ np.diag(kmatrix) @ _rot(k_orient).T
    if apertures is None:
        t0 = c0[0] + c0[1] * np.tanh(diam / c0[2])
    else:
        t0 = np.broadcast_to(np.asarray(apertures, float), diam.shape).copy()

    n = polvect(theta)
    c = (n * (diam ** 2 / area)[:, None]).T @ n
    F0 = float(np.trace(c))

    t = np.empty_like(t0)
    nslip = 0
    for i in range(len(t0)):
        if slip is not None:
            t1, m0 = slipopen(t0[i], diam[i], n[i], S, *slip)
            if m0 is None:
                wB = t0[i] / 6
            else:
                nslip += 1
                if slip_rule == "code":
                    wB = np.sqrt(m0)
                elif slip_rule == "table1":
                    wB = t1 / 6
                elif slip_rule == "variance":
                    t1 = 3 * np.sqrt((t0[i] / 3) ** 2 + m0)
                    wB = t1 / 6
                else:
                    raise ValueError(slip_rule)
        else:
            t1, wB = t0[i], t0[i] / 6
        t[i] = walsh(t1, n[i], S, 2 * wB, wB)

    P = (n * (t ** 3 * diam / area)[:, None]).T @ n
    if lam is None:
        lam_used = lambfit(F0)
    elif lam == "code":
        lam_used = lambfit_code(F0)
    else:
        lam_used = lam
    KP = lam_used * (np.trace(P) * np.eye(2) - P) + Km
    out = _summary(c, KP, lam_used, F0=F0)
    out.update(mean_aperture=float(t.mean()), n_slip=nslip,
               fvol=float(np.sum(t * diam)))
    return out


def _principal_azimuth_xy(T):
    """Azimuth (from North) of the max eigenvector of a tensor in the (E, N) frame."""
    w, v = np.linalg.eigh(T)
    e = v[:, np.argmax(w)]
    return ccw_east_to_azimuth(np.degrees(np.arctan2(e[1], e[0])))


def _summary(F, K, lam, fabric_phi=None, perm_phi=None, F0=None):
    """Common summary for tensors in the Oda2d (x1 = E, x2 = N) frame."""
    kw = np.linalg.eigvalsh(K)
    fw = np.linalg.eigvalsh(F)
    return dict(
        K_max=float(kw[1]), K_min=float(kw[0]),
        K_az=(ccw_east_to_azimuth(perm_phi) if perm_phi is not None
              else _principal_azimuth_xy(K)),
        anis=float(kw[1] / kw[0]) if kw[0] > 0 else np.inf,
        F_max=float(fw[1]), F_min=float(fw[0]), trF=float(np.trace(F)),
        F_az=(ccw_east_to_azimuth(fabric_phi) if fabric_phi is not None
              else _principal_azimuth_xy(F)),
        lam_oda=float(lam), lam_fpq=12.0 * float(lam),
        F0=F0 if F0 is not None else float(np.trace(F)),
    )


# ---------------------------------------------------------------------------
# 3. FracPaQPy
# ---------------------------------------------------------------------------

def network_from_strikes(strike, length, area):
    """One straight two-node trace per fracture, Y = North, given area."""
    s = np.deg2rad(strike)
    traces = []
    for i, (si, Li) in enumerate(zip(s, length)):
        p1 = np.array([10.0 * i, 0.0])
        p2 = p1 + Li * np.array([np.sin(si), np.cos(si)])
        traces.append(build_trace(np.vstack([p1, p2]), trace_id=i, y_is_north=True))
    return FractureNetwork(traces=traces, domain_area=float(area), y_is_north=True)


def segments_of(network):
    segs = [s for t in network.traces for s in t.segments]
    return (np.array([s.angle for s in segs]), np.array([s.length for s in segs]))


def run_fracpaqpy(network, **kw):
    r = compute_permeability(network, **kw)
    # FracPaQPy tensors are in the (x1 = North, x2 = East) frame.
    w, v = np.linalg.eigh(r.K)
    e = v[:, np.argmax(w)]
    K_az = float(np.mod(np.degrees(np.arctan2(e[1], e[0])), 180.0))
    fw, fv = np.linalg.eigh(r.F2)
    f = fv[:, np.argmax(fw)]
    F_az = float(np.mod(np.degrees(np.arctan2(f[1], f[0])), 180.0))
    return dict(K_max=r.K_max, K_min=r.K_min, K_az=K_az,
                anis=r.K_max / r.K_min if r.K_min > 0 else np.inf,
                F_max=float(fw[1]), F_min=float(fw[0]), trF=float(np.trace(r.F2)),
                F_az=F_az, lam_oda=r.connectivity / 12.0, lam_fpq=r.connectivity,
                F0=float(np.trace(r.F2)))


# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------

def _write_oda_file(theta, length):
    f = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    for a, L in zip(theta, length):
        f.write(f"{a:.10g}\t{L:.10g}\n")
    f.close()
    return f.name


def cases():
    rows = []
    lam1 = 1.0 / 12.0

    # Utah_OA-Sills.txt holds dip / azimuth pairs, not trace angle / length
    # (Roberto, 2026-11-12), so it is not a valid oda2d input and is not used.

    # ---- Faults_LiDAR: FracPaQPy test data (segment level) ----
    net_l = load_node_file(str(LIDAR))
    strike, segL = segments_of(net_l)
    th_l = strike_to_theta(strike)
    A = net_l.domain_area
    lid_file = _write_oda_file(th_l, segL)
    try:
        rows.append(("LiDAR", "FracPaQPy defaults (t=1e-3, lambda=1)",
                     run_fracpaqpy(net_l)))
        rows.append(("LiDAR", "Oda2d reference, segments, t=1e-3, lambda_oda=1/12",
                     oda2d_reference(th_l, segL, area=A, apertures=1e-3, lam=lam1)))
        rows.append(("LiDAR", "Oda2d port (fixed), segments, t=1e-3, lambfit (eq. 8)",
                     run_oda2d_port(lid_file, area=str(A), c0="0.001 0 1")))
        rows.append(("LiDAR", "Oda2d reference, segments, t=1e-3, lambfit (eq. 8)",
                     oda2d_reference(th_l, segL, area=A, apertures=1e-3)))
        rows.append(("LiDAR", "Oda2d reference, segments, Oda2d defaults (tanh, lambfit)",
                     oda2d_reference(th_l, segL, area=A)))
        rows.append(("LiDAR", "Oda2d reference, segments, t=1e-3, original lambfit.m coefficients",
                     oda2d_reference(th_l, segL, area=A, apertures=1e-3, lam="code")))
        ref_lf = oda2d_reference(th_l, segL, area=A, apertures=1e-3)
        rows.append(("LiDAR", f"FracPaQPy, lambda=12*lambfit = {ref_lf['lam_fpq']:.4f}",
                     run_fracpaqpy(net_l, connectivity=ref_lf["lam_fpq"])))
        # trace level: one length and one (length-weighted mean) angle per trace
        tL = np.array([t.polyline_length for t in net_l.traces])
        tA = np.array([t.mean_angle for t in net_l.traces])
        rows.append(("LiDAR", "Oda2d reference, whole traces, t=1e-3, lambda_oda=1/12",
                     oda2d_reference(strike_to_theta(tA), tL, area=A,
                                     apertures=1e-3, lam=lam1)))
    finally:
        Path(lid_file).unlink()
    return rows


def stress_cases():
    """Sensitivity of the reference model to stress (units as in walsh.m)."""
    net_l = load_node_file(str(LIDAR))
    strike, segL = segments_of(net_l)
    th = strike_to_theta(strike)
    A = net_l.domain_area
    out = []
    for s, label in [((0, 0), "S = 0"), ((0.5, 0.5), "S = 0.5, 0.5"),
                     ((2, 1), "S = 2, 1"), ((5, 2), "S = 5, 2"),
                     ((10, 2), "S = 10, 2"), ((20, 10), "S = 20, 10"),
                     ]:
        for orient in (0.0, 90.0):
            r = oda2d_reference(th, segL, area=A, apertures=1e-3, lam=1 / 12,
                                stress=s, s_orient=orient)
            out.append((f"{label}, S1 at {orient:.0f} deg CCW from E", "none", r))
            r = oda2d_reference(th, segL, area=A, apertures=1e-3, lam=1 / 12,
                                stress=s, s_orient=orient,
                                slip=(8.3e-6, 2.41, 0.6, 0.001))
            out.append((f"{label}, S1 at {orient:.0f} deg CCW from E",
                        "slip (C D mu F = 8.3e-6 2.41 0.6 0.001)", r))
    r = oda2d_reference(th, segL, area=A, apertures=1e-3, lam=1 / 12,
                        kmatrix=(1e-13, 1e-14), k_orient=0.0)
    out.append(("S = 0, Kmatrix = 1e-13, 1e-14 (max along E)", "none", r))
    return out


def port_vs_reference_stress():
    """Fixed port vs reference with stress, slip and matrix permeability on."""
    net_l = load_node_file(str(LIDAR))
    strike, segL = segments_of(net_l)
    th = strike_to_theta(strike)
    A = net_l.domain_area
    f = _write_oda_file(th, segL)
    try:
        p = run_oda2d_port(f, area=str(A), c0="0.001 0 1", stress="10 2",
                           s_orient="0", kmatrix="1e-13 1e-14", k_orient="30",
                           slip="y", slip_params="8.3e-6 2.41 0.6 0.001")
    finally:
        Path(f).unlink()
    r = oda2d_reference(th, segL, area=A, apertures=1e-3, stress=(10, 2),
                        kmatrix=(1e-13, 1e-14), k_orient=30.0,
                        slip=(8.3e-6, 2.41, 0.6, 0.001))
    keys = ("K_max", "K_min", "K_az", "F_max", "F_min", "lam_oda", "mean_aperture")
    from fracpaqpy.analysis.geomechanics import resolve_stress
    # the reference's slipopen rotation against the package helper
    Sx = np.diag([10.0, 2.0])   # sigma1 along East = azimuth 90
    sn_ref, tau_ref = [], []
    for ni in polvect(th):
        a = np.array([[ni[0], ni[1]], [-ni[1], ni[0]]])
        x = a @ Sx @ a.T
        sn_ref.append(x[0, 0])
        tau_ref.append(abs(x[0, 1]))
    sn, tau, _ = resolve_stress(strike, 10.0, 2.0, 90.0)
    p["mean_aperture"] = float("nan")
    out = {k: (p[k], r[k], abs(p[k] - r[k]) / max(abs(r[k]), 1e-300)) for k in keys[:-1]}
    out["max |sn - resolve_stress|"] = (float(np.max(np.abs(np.array(sn_ref) - sn))), 0.0, 0.0)
    out["max |tau - resolve_stress|"] = (float(np.max(np.abs(np.array(tau_ref) - np.abs(tau)))), 0.0, 0.0)
    return out



def slip_rule_cases():
    """Q9: the three candidate rules for a slipped fracture."""
    net_l = load_node_file(str(LIDAR))
    strike, segL = segments_of(net_l)
    th = strike_to_theta(strike)
    out = []
    for s, orient in [((10, 2), 0.0), ((10, 2), 90.0), ((5, 0.5), 0.0)]:
        for rule in ("code", "table1", "variance"):
            r = oda2d_reference(th, segL, area=net_l.domain_area, apertures=1e-3,
                                lam=1 / 12, stress=s, s_orient=orient,
                                slip=(8.3e-6, 2.41, 0.6, 0.001), slip_rule=rule)
            out.append((f"{s[0]}, {s[1]} MPa, S1 {orient:.0f} deg CCW from E", rule, r))
    return out


def connectivity_numbers():
    """Q2b/Q2c: F0 and percolation numbers for Faults_LiDAR."""
    net_l = load_node_file(str(LIDAR))
    strike, segL = segments_of(net_l)
    A = net_l.domain_area
    tL = np.array([t.chord_length for t in net_l.traces])
    tP = np.array([t.polyline_length for t in net_l.traces])
    tA = np.array([t.mean_angle for t in net_l.traces])
    from fracpaqpy.analysis.network import classify_nodes, connectivity_fractions
    classify_nodes(net_l)
    c = connectivity_fractions(net_l)
    # Sanderson & Nixon (2015): connections per line C_L = 4 (Y + X) / (I + Y)
    C_L = 4 * (c["nY"] + c["nX"]) / (c["nI"] + c["nY"])
    return dict(C_L=float(C_L),F0_segments=float(np.sum(segL ** 2) / A),
                F0_traces=float(np.sum(tP ** 2) / A),
                F0_segments_pi4=float(np.pi / 4 * np.sum(segL ** 2) / A),
                nex_segments=percolation_parameter(segL, strike, A),
                nex_traces=percolation_parameter(tL, tA, A))


def _fmt(r):
    return (f"{r['K_max']:.3e} | {r['K_min']:.3e} | {r['K_az']:.1f} | "
            f"{r['anis']:.2f} | {r['F_max']:.4g} | {r['F_min']:.4g} | "
            f"{r['trF']:.4g} | {r['F_az']:.1f} | {r['lam_fpq']:.4f}")


def main():
    print("| Data | Run | K_max | K_min | K_max azimuth | K_max/K_min | "
          "F_max | F_min | tr(F) | F_max azimuth | lambda (FPQ conv.) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for data, label, r in cases():
        print(f"| {data} | {label} | {_fmt(r)} |")
    print()
    print("Stress sensitivity (Oda2d reference, Faults_LiDAR segments, t0 = 1e-3, "
          "lambda = 1):")
    print()
    print("| Stress | Slip | mean t | fractures slipping | K_max | K_min | "
          "K_max azimuth | K_max/K_min |")
    print("|---|---|---|---|---|---|---|---|")
    for label, slip, r in stress_cases():
        print(f"| {label} | {slip} | {r['mean_aperture']:.3e} | {r['n_slip']} | "
              f"{r['K_max']:.3e} | {r['K_min']:.3e} | {r['K_az']:.1f} | "
              f"{r['anis']:.2f} |")
    print()
    print("Slip rule variants (Q9; reference, t0 = 1e-3, lambda = 1):")
    print()
    print("| Stress | rule | slipping | mean t | K_max | K_min | K_max azimuth | K_max/K_min |")
    print("|---|---|---|---|---|---|---|---|")
    for label, rule, r in slip_rule_cases():
        print(f"| {label} | {rule} | {r['n_slip']} | {r['mean_aperture']:.3e} | "
              f"{r['K_max']:.3e} | {r['K_min']:.3e} | {r['K_az']:.1f} | {r['anis']:.2f} |")
    print()
    print("Connectivity numbers (Faults_LiDAR):", connectivity_numbers())
    print()
    print("Fixed port vs reference (Faults_LiDAR, S = 10, 2, slip on, Kmatrix on):")
    print()
    print("| Quantity | port | reference | relative difference |")
    print("|---|---|---|---|")
    for k, (a, b, d) in port_vs_reference_stress().items():
        print(f"| {k} | {a:.6g} | {b:.6g} | {d:.1e} |")


if __name__ == "__main__":
    main()
