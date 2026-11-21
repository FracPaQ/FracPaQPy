# Oda2d vs FracPaQPy permeability: comparison and integration proposal

Stage one: testing and comparison. Changes so far:

- The Python port in `Oda2d/` (now `legacy/Oda2d/`) was fixed in place, as Roberto asked (§3.4).
  The MATLAB files were left as they are.
- One shared helper, `resolve_stress`, was extracted in
  `fracpaqpy/analysis/geomechanics.py`. It changes no behaviour (§4.1).
- No other package code was changed.

All numbers below come from `python tools/oda2d_compare.py`.

**Source.** Brown, S.R. & Bruhn, R.L. (1998), "Fluid permeability of
deformable fracture networks", *J. Geophys. Res.* 103(B2), 2489–2500,
doi:10.1029/97JB03113. This is cited below as **B&B98**. The paper was read in
full; Roberto supplied the PDF. The code comments said "1996" and have been
corrected. The Sandia preprint SAND97-0159 (1997) contains the original
MATLAB.

## 1. What was compared

| | Oda2d (B&B98) | FracPaQPy (`fracpaqpy/analysis/permeability.py`) |
|---|---|---|
| Input | one line per fracture: trace angle θ, trace length ("diam") | traces from a node/SVG file, split into segments |
| Unit of computation | whole fracture | **each segment** (F2 and P sum over `trace.segments`); kept (Roberto) |
| Angle | θ counter-clockwise from +x (East), [0, 180] | strike clockwise from North, [0, 180) |
| Tensor frame | x1 = East, x2 = North | x1 = North, x2 = East (n = [cos(strike+90), sin(strike+90)]) |
| Fabric tensor | c = (1/A) Σ L² n n | F2 = (1/A) Σ L² n n (identical) |
| Crack tensor | P = (1/A) Σ t³ L n n | P = (1/A) Σ t³ L n n (identical) |
| Aperture | t0 = c0 + c1 tanh(L / c2), default c = [0, 1e-3, 100] (≈1 mm max, B&B98 Fig. 3) | constant (default 1e-3) or a·L^b |
| Stress closure | B&B98 eq. 12, δ = a + σe ln S, t = t0 − δ; a = t0/3, σe = t0/6 (Table 1) | none |
| Shear dilation | B&B98 eq. 13 (Brown 1995), if τ > μσn | none |
| λ | lambfit, **includes the 1/12**: B&B98 eq. 8, λ = 0.0162 + 0.0021 F0, capped at 1/12 (the original code had 0.0210 + 0.0017 F0) | user value in [0, 1], with the 1/12 separate |
| K | KP = λ (tr P I − P) + Kmatrix | K = (λ/12)(tr P I − P) |
| Matrix permeability | anisotropic, independent of stress, linear superposition (B&B98 step 10) | none (host rock impermeable) |
| Area | prompted, default 1.0 | bounding box of the traces |
| Units | stresses in MPa, aperture and length in m, K in m² (B&B98 figures) | "map units" throughout; K in map units² |

Conversions used in the script: strike = (90 − θ) mod 180 (the same map turns
a direction measured CCW from East into an azimuth), and
λ_FracPaQPy = 12 λ_Oda2d.

**Utah_OA-Sills.txt** holds dip / azimuth pairs (Roberto), not trace angle and
length, so it is not a valid oda2d input and is not used. All runs below use
`tests/data/Faults_LiDAR.txt`.

## 2. Results (Faults_LiDAR, 582 segments, A = 3.74e5 map units²)

`port` = `legacy/Oda2d/oda2d.py` after the fixes in §3.4, driven by scripted prompts.
`reference` = an independent vectorised implementation of the same formulas
(`oda2d_reference` in the script). Azimuths are from North. F_max azimuth is
the direction of the dominant **pole** concentration, roughly perpendicular to
K_max.

| Run | K_max | K_min | K_max az. | K_max/K_min | F_max | F_min | tr(F) | F_max az. | λ (FracPaQPy conv.) |
|---|---|---|---|---|---|---|---|---|---|
| **FracPaQPy defaults** (t = 1e-3, λ = 1) | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| reference, segments, t = 1e-3, λ_Oda2d = 1/12 | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| port, segments, t = 1e-3, lambfit (eq. 8) | 2.151e-13 | 1.925e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2006 |
| reference, segments, t = 1e-3, lambfit (eq. 8) | 2.151e-13 | 1.925e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2006 |
| FracPaQPy, λ = 12·lambfit = 0.2006 | 2.151e-13 | 1.925e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2006 |
| reference, segments, t = 1e-3, original lambfit.m coefficients | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, segments, Oda2d defaults (tanh t, lambfit eq. 8) | 3.215e-15 | 1.068e-16 | 24.6 | 30.11 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2006 |
| reference, **whole traces**, t = 1e-3, λ_Oda2d = 1/12 | 1.095e-12 | 7.313e-14 | 22.3 | 14.97 | 0.7738 | 0.03496 | 0.8088 | 114.2 | 1 |

FracPaQPy's reference values (K_max 1.07e-12, K_min 9.60e-14, anisotropy 11.2,
tr(F2) 0.247) are reproduced. The **unfixed** port gave rank-1 tensors
(K_min ≈ 0, anisotropy ∞) because of bug B1.

**Fixed port against the reference**, with every option on (σ = 10, 2 MPa,
slip on, Kmatrix = 1e-13, 1e-14 at 30°):

- K_max 1.14174e-13, K_min 1.50361e-14, K_max azimuth 58.24°.
- They agree to ≤ 2e-10 (relative), a residual left by writing the input file
  with 10 significant digits.
- The reference's σn and τ equal `geomechanics.resolve_stress` to 7e-15 MPa.

**Stress sensitivity** (reference, t0 = 1e-3, λ = 1, stresses in MPa, B&B98
Table 1 parameters: C = 8.3e-6, D = 2.41, μ = 0.6, β = 0.001, a = t0/3,
σe = t0/6, slip if τ > μσn). With these Walsh values there is no closure below
S = e^(−a/σe) = e^(−2) = 0.14 MPa.

| σ1, σ2 (MPa) | σ1 direction | Slip | mean t | segments slipping (of 582) | K_max | K_min | K_max az. | K_max/K_min |
|---|---|---|---|---|---|---|---|---|
| 0, 0 | – | off/on | 1.000e-03 | 0 | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 |
| 0.5, 0.5 | – | off/on | 7.822e-04 | 0 | 5.131e-13 | 4.593e-14 | 22.4 | 11.17 |
| 2, 1 | E | off/on | 5.714e-04 | 0 | 1.971e-13 | 1.965e-14 | 23.4 | 10.03 |
| 2, 1 | N | off/on | 6.359e-04 | 0 | 2.805e-13 | 2.278e-14 | 21.3 | 12.31 |
| 5, 2 | E | off/on | 4.234e-04 | 0 | 7.951e-14 | 8.621e-15 | 24.1 | 9.22 |
| 5, 2 | N | off/on | 5.078e-04 | 0 | 1.449e-13 | 1.107e-14 | 20.6 | 13.09 |
| 10, 2 | E | off | 3.186e-04 | – | 3.332e-14 | 4.572e-15 | 25.9 | 7.29 |
| 10, 2 | E | on | 3.839e-04 | 78 | 7.485e-14 | 2.090e-14 | 42.9 | 3.58 |
| 10, 2 | N | off | 4.597e-04 | – | 1.124e-13 | 7.510e-15 | 18.5 | 14.97 |
| 10, 2 | N | on | 8.460e-04 | 464 | 7.606e-13 | 4.254e-14 | 21.4 | 17.88 |
| 20, 10 | E | off/on | 1.876e-04 | 0 | 6.864e-15 | 8.630e-16 | 25.5 | 7.95 |
| 20, 10 | N | off/on | 2.522e-04 | 0 | 1.814e-14 | 1.282e-15 | 19.8 | 14.15 |
| 0, 0, Kmatrix = 1e-13 (E), 1e-14 (N) | – | off | 1.000e-03 | – | 1.096e-12 | 1.818e-13 | 24.4 | 6.03 |

The pattern matches B&B98 §5.1 qualitatively:
- a 2:1 stress ratio causes little or no slip (B&B98 Figs. 5 and 6);
- a 5:1 ratio makes slip change both the magnitude and the direction of K
  (B&B98 Figs. 7–10).

The outcrop data of the B&B98 examples are not available, so their figures
cannot be reproduced number for number.

## 3. Every difference, classified

### 3.1 Same model

The fabric tensor, crack tensor and K = λ(tr P I − P) are the same Oda (1986)
construction in both codes. With constant aperture, λ_FracPaQPy = 12 λ_Oda2d
and the same area, Oda2d and FracPaQPy give identical K_max, K_min, principal
direction and fabric tensor.

### 3.2 Conventions

1. **Angle.** strike = (90 − θ) mod 180. Principal directions and the σ1 and
   Kmatrix orientations convert the same way. Oda2d's σ1 angle is CCW from
   East; FracPaQPy's geomechanics `theta` is an azimuth from North.
2. **Where the 1/12 sits.** Oda2d's λ includes it (B&B98: "λ ranging between
   0 and 1/12"); FracPaQPy keeps it separate.
3. **Segments vs whole traces.** FracPaQPy sums over segments, and stays that
   way (Roberto).
   - P is linear in L, so K changes little: K_max is 1.072e-12 on segments and
     1.095e-12 on whole traces.
   - F is quadratic in L: tr(F) is 0.247 on segments and 0.809 on whole traces.
     This matters when F0 drives λ.
4. **Area.** Oda2d prompts for it; FracPaQPy uses the bounding box.
5. **Stress sign.** Both are compressive positive. The fixed port rejects
   σ < 0, as `compute_geomechanics` does.
6. **Units.** B&B98 works in m, MPa and m². Two FracPaQPy inputs are then not
   unit-free: the Walsh law takes ln of S in MPa, and C has units of
   m^(3−α) (eq. 11). FracPaQPy's map units must therefore be metres when
   closure or slip is used.

### 3.3 Different models (features FracPaQPy does not have)

7. **Aperture–length law.** t = c0 + c1 tanh(L/c2). On Faults_LiDAR (segments
   0.06–66 m, mean 9 m) the B&B98 default gives a mean aperture ≈ 90 µm. With
   the same λ, K_max is then 67× lower than with a 1 mm constant aperture.
8. **λ from F0.** B&B98 eq. 8 is a least-squares fit to Oda et al. (1987)
   Fig. 12, whose data span F0 ≈ 7–22 with λ ≈ 0.02–0.065. Problems:
   - F0 there is the 3D form, ρ(π/4)∫r³p(r)dr (eq. 6).
   - On Faults_LiDAR (F0 = 0.247) the fit is extrapolated far outside its data.
   - The fit does not go to 0 with no fractures: in FracPaQPy's convention
     λ(0) = 0.194 (eq. 8) or 0.252 (code).
   - The original code's coefficients (0.0210, 0.0017) differ from eq. 8
     (0.0162, 0.0021). The port now uses eq. 8 (Roberto, Q2a).
9. **Matrix permeability.** Added as an anisotropic tensor, independent of
   stress (B&B98 step 10).
10. **Closure (`walsh`).** δ = a + σe ln S (B&B98 eq. 12, Walsh & Grosenbaugh
    1979), with a = t0/3 and σe = t0/6 (Table 1). When δ > t0 the aperture is
    set to 1e-6 m. This floor is kept (Roberto).
11. **Shear dilation (`slipopen`).**
    - Slip if τ > μσn (B&B98 step 7: "greater than"). The slip is the maximum
      allowed, s = βL (§3.5).
    - The aperture variance is σ² = −C π s^(α−1) sec(απ/2) / (2^(α−1) Γ((α+1)/2)²)
      (eq. 13), and the dilated aperture is t0 + 3σ.
    - Slip is applied before closure (steps 7–8).
    - After slip the code sets σe = √m0. The paper does not state this (Q9, §3.5).

### 3.4 Bugs, and what was fixed in the port

| # | Problem (in the port and the MATLAB unless noted) | Effect | Fixed in `legacy/Oda2d/*.py` |
|---|---|---|---|
| B1 | pole loop overwrites scalars `np1, np2` | every fracture gets the last fracture's pole; F, P rank 1 | yes: one pole per fracture |
| B2 | `sqrt(None)` when a fracture does not slip | crash with slip on | yes |
| B3 | `slipopen` rotates with `a S a` instead of `a S aᵀ` | wrong σn, τ (−22 to +18 MPa instead of 10–30 for σ = 30, 10) | yes |
| B4 | eigen-sort `elif` mislabels the minor axis; equal eigenvalues leave K1 undefined | plot / crash | yes (`eigh`, sorted) |
| B5 | "Mean aperture × 6 microns" | wrong printout | yes (× 1e6) |
| B6 | `oda2d()` returns nothing | not scriptable | yes: returns `Fdata, Kdata` |
| B7 | subplot prompts: string index, wrong defaults | crash when answered | yes |
| B8 | slip variance uses (Γ(α+1)/2)², not Γ((α+1)/2)² (B&B98 eq. 13) | m0 1.77× too small, dilation 1.33× too small (D = 2.41) | yes |
| B9 | Walsh parameters swapped: code σe = t0/3, a = σe/2; B&B98 Table 1 a = t0/3, σe = t0/6 | closure threshold 0.61 MPa instead of 0.14 MPa; closure too large at high S | yes: σe = t0/6, a = 2σe |
| – | slip test `>=` | slip at zero stress | `>` (Roberto; also B&B98 step 7) |
| – | tensile stresses and negative Kmatrix accepted | silent | `ValueError` |
| – | "Brown & Bruhn 1996" | wrong citation | → 1998, JGR 103(B2) (Roberto) |
| – | unused `pandas` import | extra dependency | removed |
| B10 | lambfit coefficients ≠ B&B98 eq. 8 | λ 28% too high at F0 = 0.247 | yes: eq. 8 (Roberto, Q2a) |

B3 evidence: with `a S aᵀ`, the σn and τ from `slipopen` match
`geomechanics.resolve_stress` and `walsh`'s own `l S lᵀ` to 1e-14 on every
segment. That is the standard rule for rotating a 2nd-rank tensor, whose rows
of a are the new axes.

B9 follows Table 1 and the text ("a ≈ σs, σe ≈ σs/2", so a = 2σe). In the
port, a = 2σe is also applied after slip, where σe = √m0 (Q9, §3.5).

Not fixed: the rose diagram is still a TODO. The MATLAB files keep their
syntax errors, `c(2,2)` is never set, and `getangle` has `*180*pi`.

### 3.5 Answers to Q2c (2D F0) and Q9 (slip rules)

**Q2c – F0 for 2D trace maps. Recommendation: F0 = Σ L² / A, without π/4.**

- **The π/4 belongs to 3D discs.** In Oda's 3D F0 = ρ(π/4)⟨r³⟩ (B&B98 eq. 6),
  the factor comes from penny-shaped cracks: disc area πr²/4 times diameter r.
  A crack in a 2D map is a line, and the same construction gives
  L (length) × L = L², with no π/4.
- **Consistency.** Both codes already build P = (1/A) Σ t³ L n n and
  F2 = (1/A) Σ L² n n without π/4, and F0 = tr(F2). Putting π/4 into F0 alone
  would make F0 ≠ tr(F2).
- **It has a known 2D meaning.** Σ L²/A = ρ⟨L²⟩ is the standard 2D
  density for random sticks. Percolation occurs at ρL² ≈ 5.64 for isotropic
  sticks of equal length (Pike & Seager 1974, Phys. Rev. B 10, 1421; Mertens &
  Moore 2012, Phys. Rev. E 86, 061109). The λ threshold can then be a
  physically defined number.
- **Caveat.** Eq. 8 was fitted to F0 values in Oda et al. (1987, Fig. 12),
  and whether those were computed in 2D or 3D has not been verified. Using
  the fit with a 2D F0 is an assumption whichever way F0 is normalised.
  On Faults_LiDAR, π/4 changes F0 from 0.247 to 0.194.

**Q2b – a threshold below which λ = 0.** There are three candidate measures.
All three put Faults_LiDAR (582 segments, 214 traces, 590 × 634 m box) far
below its threshold, so λ = 0 for this sample:

| Measure | Critical value | Faults_LiDAR |
|---|---|---|
| F0 = Σ L²/A (isotropic, equal-length sticks) | ≈ 5.64 | 0.247 (segments), 0.809 (traces) |
| N⟨A_ex⟩/A = mean intersections per line, ⟨A_ex⟩ = ⟨LᵢLⱼ\|sin Δθ\|⟩ (anisotropy-aware; Balberg et al. 1984, Phys. Rev. B 30, 3933) | ≈ 3.6 | 0.038 (segments), 0.080 (traces) |
| C_L = 4(N_Y + N_X)/(N_I + N_Y), connections per line from FracPaQPy's own I-Y-X topology (Sanderson & Nixon 2015, J. Struct. Geol. 72, 55–66) | ≈ 3.6 (to verify) | 1.09 |

- **The stick model ignores topology.** The first two measures assume randomly
  placed sticks. A real map with many Y-nodes (95 here) is better connected
  than random sticks of the same density. C_L is measured from the map, so it
  takes that into account.
- **Thresholds are per fracture.** Splitting a trace into segments lowers
  F0 and N⟨A_ex⟩/A (×3 and ×2 here). So the threshold should probably be
  tested on whole traces, even though the tensors stay on segments (Q2d).
- **A threshold is a cut-off, not a curve.** Above the threshold, eq. 8 gives
  λ_FracPaQPy ≥ 0.194 + 0.0252 × 5.64 = 0.34. The jump is from 0 to about
  0.34; λ does not rise smoothly from 0.

**Q9 – slipped fractures.** B&B98 gives the slip variance (eq. 13) and
"mean aperture ≈ 3σ". It does not say how this combines with t0, or what
Walsh σe to use afterwards. Three rules, with s = √m0 and a = 2σe in all of
them:

| Rule | aperture after slip | σe after slip | Basis |
|---|---|---|---|
| `code` | t0 + 3s | s | original code (the port keeps it) |
| `table1` | t0 + 3s | t/6 | authors' additive dilation; Table 1 (σe = t/6, a = t/3) applied to the new aperture |
| `variance` | 3√((t0/3)² + s²) | t/6 | initial and slip apertures treated as independent, so variances add; mean = 3σ; Table 1 on the new aperture |

| Stress (MPa), σ1 direction | Segments slipping | K_max code / table1 / variance | K_max/K_min code / table1 / variance |
|---|---|---|---|
| 10, 2, E | 78 | 7.49e-14 / 6.54e-14 / 4.17e-14 | 3.58 / 4.07 / 5.25 |
| 10, 2, N | 464 | 7.61e-13 / 9.44e-13 / 3.72e-13 | 17.9 / 23.0 / 21.5 |
| 5, 0.5, E | 127 | 2.20e-13 / 2.03e-13 / 1.18e-13 | 4.29 / 4.60 / 5.61 |

The rules differ by up to 2.5× in K_max and shift the K_max azimuth by up to
11°.

- **σe after slip: `table1` or `variance`.** The `code` rule sets σe = s,
  which drops the factor ½ in Table 1 (σe = σ/2) and ignores t0. Both
  alternatives apply Table 1 to the new aperture.
- **Dilated aperture: `variance` is more consistent.** Brown (1995) derives
  the slip variance for initially mated surfaces. For a fracture that already
  has an aperture t0, the slip-generated aperture adds to an uncorrelated
  existing field, so the variances, not the means, should add. The authors
  instead used t0 + 3s; the text calls it an "aperture increase".
- **Decided (Roberto, Q9):** `variance` is the default and `table1` is the
  "as in B&B98" option. The port keeps the original `code` rule.

## 4. Integration design (implemented)

Implemented on 2026-11-12 as described below.

- **Library:** `fracpaqpy/analysis/permeability.py` holds
  `compute_permeability` plus `lambda_fit`, `intersections_per_line`,
  `connections_per_line`, `walsh_closure` and `slip_aperture_variance`.
- **GUI:** `gui/controller.py` and the Fluid flow page in `gui/qt_app.py`.
- **Tests:** `tests/test_permeability_bb98.py` checks every option against
  `tools/oda2d_compare.oda2d_reference`; there are also GUI tests in
  `tests/gui_qt/test_qt_window.py`.
- **Differences from the plan:**
  - `scale_with="segment"|"trace"` was added to choose the length used by the
    aperture laws and the amount of slip. The default is segment, as the power
    law has always used.
  - With a fitted λ, the threshold is tested on whole traces with polyline
    length, which gives 0.083 intersections per line on Faults_LiDAR.
  - The tkinter fallback GUI is unchanged and offers the original options only.

Keep one function, `compute_permeability`. All new options default to "off",
so today's numbers, the GUI and the tests are unchanged.

### 4.1 New options on `compute_permeability`

```python
compute_permeability(
    network,
    aperture=1e-3, aperture_factor=None, aperture_exponent=None,
    aperture_model="constant",          # "constant" | "power_law" | "tanh"
    aperture_tanh=(0.0, 1e-3, 100.0),   # (c0, c1, c2): t = c0 + c1 tanh(L / c2)
    connectivity=1.0,                   # float in [0, 1] (as today) or "fit" (Q2)
    connectivity_threshold=None,        # fit only: lambda = 0 below it (Q2b)
    matrix_permeability=None,           # None = impermeable host rock (default)
                                        # | (k_max, k_min, azimuth_deg), m^2
    stress=None,                        # None | (sigma1, sigma2, azimuth_deg), MPa, > 0
    closure=False,                      # Walsh closure, a = t0/3, sigma_e = t0/6
    slip=None,                          # None | dict(C=8.3e-6, D=2.41, mu=0.6, beta=0.001)
    slip_rule="variance",               # "variance" | "table1" (Q9)
    metres_per_unit=None,               # required with closure / slip (Q14)
)
```

- **λ, both options (Roberto).** `connectivity` is either a number in [0, 1],
  as today, or `"fit"`.
  - With `"fit"`, λ = 12 × (0.0162 + 0.0021 F0), capped at 1 (B&B98 eq. 8),
    with F0 = Σ L²/A (Q2c).
  - λ = 0 below the threshold (Q2b). Proposed: mean intersections per line
    N⟨A_ex⟩/A, computed on whole traces, default 3.6, user-editable or off.
    The observed C_L is reported alongside (decided, §5).
  - The result records `connectivity_used`, F0 and the threshold measure.
  - A warning flags a fit extrapolated outside F0 = 7–22.
- **Units (Q14, Roberto).** When closure or slip is on, `metres_per_unit` is
  required (`ValueError` otherwise).
  - Lengths are converted to metres for slip (s = βL, C in m^(3−α)) and for
    the closure floor.
  - The apertures and K are then in metres and m².
  - A warning always states the unit assumption ("1 map unit = x m; stresses
    in MPa").
- **Stress.** σ1 and σ2 use the same `theta` convention as
  `compute_geomechanics`, and σ ≤ 0 raises `ValueError`.
  - **Done:** σn and τ come from the new
    `geomechanics.resolve_stress(angles, sigma1, sigma2, theta)`, now also
    used by `compute_geomechanics`. Two tests were added, including a check
    against the a S aᵀ rotation.
- **Closure and slip** go in `analysis/permeability.py` (Roberto), with the
  1e-6 m aperture floor.
- **`PermeabilityResult` gains:**
  - `K_fracture`, `K_matrix` (`K` remains the total);
  - `apertures_initial`, `apertures`, `slipped`;
  - `connectivity_used`, `F0`, `K_max_azimuth`.

### 4.2 Tests

- The default call is bit-identical to today (Faults_LiDAR reference values).
- Each feature is checked against `tools/oda2d_compare.oda2d_reference`.
- Other cases:
  - an isotropic matrix-only case;
  - tensile stress rejected;
  - S below 0.14 MPa gives no closure;
  - no slip at σ = 0;
  - λ fit equals 12 × eq. 8.

### 4.3 GUI Fluid flow group

- **Aperture mode combo:** add "tanh (Brown & Bruhn)" with c0, c1, c2 fields.
- **Connectivity:** a "fixed λ" field, or "fit from F0". The fitted λ is
  shown in the results table, with a warning when it is extrapolated.
- **"Matrix permeability" box:** unchecked = impermeable host rock. When
  checked, it shows k_max, k_min (m²) and azimuth.
- **"Stress-dependent aperture" box:** unchecked by default. When checked:
  - σ1, σ2 and the σ1 azimuth are **taken from the Geomechanics group**, in MPa;
  - a "closure (Walsh)" checkbox;
  - an "allow slip" checkbox with C, D, μ and β (B&B98 Table 1 defaults);
  - validation: σ > 0, 2 < D < 3, μ ≥ 0, 0 < β ≤ 1;
  - a **required "metres per map unit" field**, pre-filled from the load
    scale. A warning appears when it is still 1 for data that look like
    pixels.
- **Results table:** add K_max azimuth, λ used, mean aperture and the
  fraction of fractures slipping.
- **Optional plot:** aperture vs length (B&B98 Fig. 3).

## 5. Decisions and open questions

### Decided by Roberto (2026-11-12)

| Q | Decision |
|---|---|
| 1 | Utah_OA-Sills.txt is dip / azimuth pairs, not a valid oda2d input. |
| 2 | Offer both: a user-set λ and a fitted λ. |
| 2a | Use B&B98 eq. 8 coefficients; port's `lambfit` changed (done). |
| 2b | λ = 0 below a threshold. |
| 3 | Keep segments. |
| 4 | Add tanh as an extra aperture option. |
| 5 | Default: impermeable host rock; optional user matrix permeability. |
| 6 | Stresses in MPa, shared with the geomechanics σ1, σ2 and azimuth. |
| 7 | Keep the 1e-6 m aperture floor; Walsh parameters from B&B98 Table 1 (a = t0/3, σe = t0/6). |
| 8 | Slip test τ > μσn. |
| 9 | Slip dilation as in B&B98 eq. 13 (Γ((α+1)/2)), Table 1 defaults. |
| 10 | a S aᵀ rotation (B3). |
| 11 | Stress closure in `permeability.py`; σn, τ helper shared with geomechanics (done). |
| 12 | Fix the port (done), then move it to `legacy/Oda2d/` (done). |
| 13 | Citations corrected to 1998 (done). |
| 14 | Warn about units and require a "metres per map unit" input with closure / slip. |
| 2c | F0 = Σ L²/A, without π/4. |
| 9 | Slipped fractures: `variance` rule by default, `table1` as an option. |
| 2b, 2d | λ threshold: mean intersections per line N⟨A_ex⟩/A on whole traces, default N_c = 3.6, user-editable or off; observed C_L reported, with a warning when the two disagree by more than 3× (see below). |

### Q2b / Q2d (threshold): reasoning behind the decision

Adopted by Roberto (2026-11-12). Roberto leaned towards mean intersections
per line, N⟨A_ex⟩/A, and asked for an independent view; it is the threshold,
with one safeguard.

**Why N⟨A_ex⟩/A fits best:**

1. **It rests on the same assumptions as Oda's model.** Oda's tensor assumes
   that fractures sit at random positions (B&B98 §2.1: only length,
   orientation, aperture and stiffness matter). The excluded-area number is
   the percolation parameter for exactly that random-position network.
   So the λ threshold and K use the same assumptions.
2. **It accounts for orientation.** Oda (1986, quoted in B&B98) notes that
   nearly parallel fractures are poorly connected however dense they are, and
   that is why λ depends on both F0 and anisotropy (eq. 5). The |sin Δθ|
   term captures this, whereas F0 ≥ 5.64 holds only for isotropic sticks.
3. **It is unit-free and has a well-established critical value, ≈ 3.6**
   (Balberg et al. 1984). This holds for polydisperse lengths, because
   ⟨A_ex⟩ uses ⟨LᵢLⱼ⟩.

**The safeguard.** On Faults_LiDAR the map itself shows C_L = 1.09
connections per line (1.00 since 2026-11-20, when overshoots within the snap
radius stopped counting as X-nodes, and 1.33 since 2026-11-21, when Y-nodes
are counted once per trace end; the conclusion is unchanged), but random sticks of the same lengths and orientations
would give only 0.080 intersections per line. That is 14× fewer. Real fault
maps are clustered, and many fractures abut others at Y-nodes, so they
are far better connected than the random-position model predicts. Here the
Oda assumption itself is doubtful, not just the threshold. So:

- **λ = 0 when N⟨A_ex⟩/A < N_c.** Default N_c = 3.6, user-editable, or "off"
  to use the fit with no threshold.
- **Always report the observed C_L next to it.** Warn when the two disagree
  strongly, say by more than 3×: "this network is more (or less) connected
  than Oda's random-position model assumes; treat K with caution".
- **Do not use C_L as the threshold.** It depends on the snapping radius, and
  it measures the real topology, which Oda's K does not model. Its critical
  value (≈ 3.6) would also need checking in Sanderson & Nixon (2015).

**Q2d: test the threshold on whole traces.** Percolation counts
intersections between distinct fractures. Consecutive segments of one trace
share an end node and are not separate fractures, so treating them as
independent sticks is wrong: on Faults_LiDAR it halves N⟨A_ex⟩/A. Use each
trace's polyline length and length-weighted mean strike. The tensors stay on
segments.

**Two further caveats, to state in the docs:**

- **Finite maps.** 3.6 is the critical value for infinite networks. For a map
  whose traces are not much shorter than the map itself, the transition is
  gradual and the threshold is only indicative.
- **λ jumps at the threshold.** Above it, eq. 8 gives λ_FracPaQPy ≥ 0.34
  (F0 ≥ 3.6 × π/2 ≈ 5.65 in the isotropic case). λ then steps from 0 to about
  0.34 rather than rising smoothly; this is a property of eq. 8, not of the
  threshold.

### Still open for Roberto

None.

Q15 was decided by Roberto on 2026-11-12: the aperture laws and slip both
keep using the segment length by default (`scale_with="segment"`), and
`"trace"` remains available as an option.
