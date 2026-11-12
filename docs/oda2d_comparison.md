# Oda2d vs FracPaQPy permeability: comparison and integration proposal

Stage one: testing and comparison only. No package code (`fracpaqpy/core`,
`analysis`, `plotting`, `gui`) and nothing in `Oda2d/` was changed.
All numbers below come from `python tools/oda2d_compare.py`.

## 1. What was compared

| | Oda2d (`Oda2d/`, after Brown & Bruhn 1996) | FracPaQPy (`fracpaqpy/analysis/permeability.py`) |
|---|---|---|
| Input | one line per fracture: trace angle θ, trace length ("diam") | traces from a node/SVG file, split into segments |
| Unit of computation | whole fracture | each segment |
| Angle | θ counter-clockwise from +x (East), [0, 180] | strike clockwise from North, [0, 180) |
| Tensor frame | x1 = East, x2 = North | x1 = North, x2 = East (n = [cos(strike+90), sin(strike+90)]) |
| Fabric tensor | c = (1/A) Σ L² n n | F2 = (1/A) Σ L² n n (identical) |
| Crack tensor | P = (1/A) Σ t³ L n n | P = (1/A) Σ t³ L n n (identical) |
| Aperture | t0 = c0 + c1 tanh(L / c2), default c = [0, 1e-3, 100] (≈1 mm max) | constant (default 1e-3) or a·L^b |
| Stress closure | Walsh: t = t0 − (A + B ln σn), A = B/2, B = t0/3 (or √m0 after slip) | none |
| Shear dilation | `slipopen`: Brown (1995) eq. 10 if τ ≥ μ σn | none |
| λ | `lambfit`: λ = 0.021 + 0.0017 F0, capped at 0.0833; **includes the 1/12** | user value in [0, 1]; the 1/12 is separate |
| K | KP = λ (tr P I − P) + Kmatrix | K = (λ/12)(tr P I − P) |
| Matrix permeability | anisotropic Kmatrix (two values + orientation) added | none |
| Area | prompted, default 1.0 | bounding box of the traces |
| Units | not stated; aperture defaults are in metres, stress units implied by ln(σn) | "map units" throughout; K in map units² |

Conversions used in the script: strike = (90 − θ) mod 180 (the same map turns
a direction measured CCW from East into an azimuth), and
λ_FracPaQPy = 12 λ_Oda2d.

## 2. Results

`port` = `Oda2d/oda2d.py` run unchanged (scripted prompts, path shim).
`reference` = the formulas of `oda2d.m` with the bugs in §3 fixed
(`oda2d_reference` in the script). Azimuths are from North, in degrees.
F_max azimuth is the direction of the dominant **pole** concentration, so it is
roughly perpendicular to the dominant strike and to K_max.

| Data | Run | K_max | K_min | K_max az. | K_max/K_min | F_max | F_min | tr(F) | F_max az. | λ (FracPaQPy conv.) |
|---|---|---|---|---|---|---|---|---|---|---|
| Utah | port, Oda2d defaults (tanh t, lambfit, A = 1) | 2.755e-07 | ≈0 | 87.0 | ∞ | 9.437e+05 | ≈0 | 9.437e+05 | 177.0 | 0.9996 |
| Utah | reference, Oda2d defaults | 2.209e-07 | 5.462e-08 | 27.2 | 4.04 | 7.716e+05 | 1.722e+05 | 9.437e+05 | 116.8 | 0.9996 |
| Utah | port, t = 1e-3, lambfit | 3.027e-07 | ≈0 | 87.0 | ∞ | 9.437e+05 | ≈0 | 9.437e+05 | 177.0 | 0.9996 |
| Utah | reference, t = 1e-3, λ_Oda2d = 1/12 | 2.422e-07 | 6.063e-08 | 27.7 | 3.99 | 7.716e+05 | 1.722e+05 | 9.437e+05 | 116.8 | 1 |
| Utah | **FracPaQPy**, t = 1e-3, λ = 1, A = 1 | 2.422e-07 | 6.063e-08 | 27.7 | 3.99 | 7.716e+05 | 1.722e+05 | 9.437e+05 | 116.8 | 1 |
| LiDAR | **FracPaQPy defaults** (t = 1e-3, λ = 1) | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| LiDAR | reference, segments, t = 1e-3, λ_Oda2d = 1/12 | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| LiDAR | port, segments, t = 1e-3, lambfit | 3.003e-13 | ≈0 | 22.5 | ∞ | 0.247 | ≈0 | 0.247 | 112.5 | 0.2570 |
| LiDAR | reference, segments, t = 1e-3, lambfit | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| LiDAR | FracPaQPy, λ = 12·lambfit = 0.257 | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| LiDAR | reference, segments, Oda2d defaults (tanh t, lambfit) | 4.118e-15 | 1.368e-16 | 24.6 | 30.11 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| LiDAR | reference, **whole traces**, t = 1e-3, λ_Oda2d = 1/12 | 1.095e-12 | 7.313e-14 | 22.3 | 14.97 | 0.7738 | 0.03496 | 0.8088 | 114.2 | 1 |

FracPaQPy's reference values for Faults_LiDAR (K_max 1.07e-12, K_min 9.60e-14,
anisotropy 11.2, tr(F2) 0.247) are reproduced.

Stress sensitivity of the reference model (Faults_LiDAR segments, t0 = 1e-3,
λ = 1, stresses in whatever unit ln(σn) assumes; slip parameters
C D μ F = 8.3e-6 2.41 0.6 0.001, the Oda2d defaults):

| σ1, σ2 | σ1 direction | Slip | mean t | segments slipping (of 582) | K_max | K_min | K_max az. | K_max/K_min |
|---|---|---|---|---|---|---|---|---|
| 0, 0 | – | off | 1.000e-03 | – | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 |
| 0, 0 | – | on | 1.493e-03 | 582 | 6.585e-12 | 4.671e-13 | 23.2 | 14.10 |
| 0.5, 0.5 | – | off/on | 1.000e-03 | 0 | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 |
| 2, 1 | E | off/on | 6.428e-04 | 0 | 2.782e-13 | 3.026e-14 | 24.1 | 9.19 |
| 2, 1 | N | off/on | 7.719e-04 | 0 | 5.087e-13 | 3.887e-14 | 20.6 | 13.09 |
| 10, 2 | E | off | 1.372e-04 | – | 3.845e-15 | 1.503e-15 | 50.8 | 2.56 |
| 10, 2 | E | on | 2.476e-04 | 78 | 1.615e-13 | 3.473e-14 | 53.3 | 4.65 |
| 10, 2 | N | off | 4.194e-04 | – | 1.014e-13 | 5.074e-15 | 15.1 | 19.98 |
| 10, 2 | N | on | 1.059e-03 | 464 | 2.334e-12 | 1.181e-13 | 23.0 | 19.77 |
| 20, 10 | E | off/on | 1.575e-06 | 0 | 2.490e-19 | 2.335e-20 | 99.1 | 10.66 |
| 20, 10 | N | off/on | 2.264e-05 | 0 | 5.687e-17 | 1.084e-18 | 7.1 | 52.48 |
| 0, 0, Kmatrix = 1e-13 (E), 1e-14 (N) | – | off | 1.000e-03 | – | 1.096e-12 | 1.818e-13 | 24.4 | 6.03 |

## 3. Every difference, classified

### Same model (agree to all printed digits once inputs are matched)

The fabric tensor, crack tensor and K = λ(tr P I − P) are the same Oda (1986)
construction in both codes. With constant aperture, λ_FracPaQPy = 12 λ_Oda2d
and the same area, the bug-fixed Oda2d and FracPaQPy give identical
K_max, K_min, principal direction and fabric tensor on both data sets.

### Conventions

1. **Angle.** θ CCW from East vs strike CW from North: strike = (90 − θ) mod 180.
   Principal directions convert the same way. The tensor frames also differ
   (E,N vs N,E); eigenvalues are frame-independent.
2. **Where the 1/12 sits.** Oda2d's λ includes it (cap 0.0833 = 1/12);
   FracPaQPy's λ is in [0, 1] with the 1/12 separate (Roberto's decision).
   `lambfit` in FracPaQPy's convention is λ = 12(0.021 + 0.0017 F0) =
   0.252 + 0.0204 F0, capped at 1.
3. **Segments vs whole traces.** FracPaQPy sums over segments; Oda2d over
   fractures. P is linear in L, so K changes little (K_max 1.072e-12 vs
   1.095e-12 on Faults_LiDAR), but F is quadratic in L: tr(F) is 0.247 on
   segments and 0.809 on whole traces. This matters as soon as F0 drives λ.
4. **Area.** Oda2d asks for it (default 1.0); FracPaQPy uses the bounding box.
   For Utah the area is not known, so A = 1 was used on both sides; this gives
   F0 ≈ 9.4e5 and lambfit saturates at its cap.
5. **Stress sign.** Oda2d is compressive-positive (ln σn); a tensile σn is
   silently treated as "no closure" (it falls below exp(−A/B)). Roberto's
   decision is to reject tensile stresses instead.

### Different models (features FracPaQPy does not have)

6. **Aperture–length law.** Oda2d's default t = 1e-3 tanh(L/100) saturates at
   1 mm for L ≫ 100 and is ≈ 1e-5 L for short traces. FracPaQPy offers
   constant or a·L^b. On Faults_LiDAR (segments 0.06–66 m, mean 9 m) the tanh
   default gives a mean aperture of ≈ 90 µm; with the same λ (lambfit) K_max is
   67× lower than with a 1 mm constant aperture (4.1e-15 vs 2.8e-13).
7. **λ from F0 (`lambfit`).** A linear fit to Oda & Hatsuyama (1987) graphs.
   It gives λ_FracPaQPy = 0.257 on Faults_LiDAR (K drops by the same factor) and
   saturates at 1 for Utah with A = 1. Note λ = 0.252 at F0 = 0, i.e. not 0 for
   a disconnected network.
8. **Matrix permeability.** Added as a rotated diagonal tensor. Simple and
   unit-consistent if K is in the same unit (map units²).
9. **Stress-dependent closure (`walsh`).** closure = A + B ln σn with
   A = t0/6, B = t0/3; zero closure below σn = e^(−1/2) ≈ 0.61; aperture
   clamped at 1e-6 when closure exceeds t0. Because ln σn has no reference
   stress, the result depends on the stress unit: at σ = 20, 10 most apertures
   are already at the clamp (mean 1.6 µm) and K falls by nearly 7 orders of magnitude.
10. **Shear dilation (`slipopen`).** Slip if τ ≥ μ σn, then
    t = t0 + 3√m0 and the Walsh B becomes √m0 (independent of t0). With σ = 0
    the test 0 ≥ 0 is true, so every fracture "slips" at zero stress
    (K rises 6×). The fixed amount of slip (F·L) and the dimensional constant C
    make the dilation depend on the length unit.

### Bugs in the Oda2d code

Python port (`Oda2d/*.py`):

- **B1 (severe) – one pole for all fractures.** The `for` loop over `polvect`
  overwrites scalars `np1, np2`, so every fracture gets the pole of the
  *last* line. F and P become rank 1 (K_min ≈ 0, anisotropy ∞) and K_max lies
  along the last fracture (87° for Utah). Same bug in `oda2d.m` (where it then
  errors at `np1(i)`).
- **B2 – crash with slip on.** `slipopen` returns `m0 = None` when a fracture
  does not slip and `np.sqrt(None)` raises `TypeError` (reproduced on
  Faults_LiDAR, σ = 10, 2). The `if wB is None` test comes after the crash.
- **B3 – wrong stress rotation in `slipopen`.** `aij @ S @ aij` instead of
  `aij @ S @ aij.T`: σn and τ are wrong for any non-isotropic stress (for
  diagonal S, σn = σ1 l1² − σ2 l2²). `walsh` computes σn correctly.
- **B4 – mislabelled minor axis.** In the K eigen-sort `elif` branch
  `m1, m2 = Eigenvectors[0,1], Eigenvectors[1,0]` (should be column 0). Plot
  only. Equal eigenvalues leave K1 undefined (`UnboundLocalError`).
- **B5 – "Mean aperture × 6 microns"** should be × 1e6 (copied from the
  MATLAB typo `1*6mean`).
- **B6 – no return value.** `oda2d()` returns nothing (MATLAB returns
  `[Fdata, Kdata]`); everything is behind `input()` prompts.
- **B7 – plot prompts.** `ax[Q]` with a typed answer fails (string index); the
  F-tensor default is subplot 0 but the prompt says 1.
- Rose diagram not ported (TODO).

MATLAB originals (`Oda2d/oda2d_MATLAB/*.m`) – the files as given do not run:

- Syntax errors: `D = slipstuff(2):`, `num2str(1*6mean(t))`,
  `aij = [l(1) l(2; -l(2) l(1)]`, `linspace(0:0.001:(2*pi))`.
- `c(2,1)` assigned twice and `c(2,2)` never set (the port fixed this).
- `getangle`: `acos(n1)*180*pi` instead of `*180/pi` (the port fixed this).
- `polvect` prints a message but returns nothing for θ > 180.
- `slipopen` leaves `t`, `m0` unassigned when there is no slip (MATLAB
  error, the source of B2).
- B1, B3, B4 also exist in the MATLAB.

The Utah file has angles 3–85° and lengths 28–360 (unit unknown). Both columns
could also be read as dip / dip direction; see Q1.

## 4. Proposed integration design

Keep one function, `compute_permeability`, so the GUI and existing tests are
untouched when the new options are off. All new options default to "off" and
reproduce today's numbers exactly.

### 4.1 New options on `compute_permeability`

```python
compute_permeability(
    network,
    aperture=1e-3, aperture_factor=None, aperture_exponent=None,
    aperture_model="constant",          # "constant" | "power_law" | "tanh"
    aperture_tanh=(0.0, 1e-3, 100.0),   # (c0, c1, c2): t = c0 + c1 tanh(L / c2)
    connectivity=1.0,                   # lambda in [0, 1], 1/12 kept separate
    connectivity_fit=None,              # None | "oda_hatsuyama" (lambfit, x12)
    matrix_permeability=None,           # None | (k_max, k_min, azimuth_deg)
    stress=None,                        # None | (sigma1, sigma2, azimuth_deg), compressive > 0
    closure="none",                     # "none" | "walsh"
    walsh_params=None,                  # (A, B) or rule, see Q7
    slip=None,                          # None | dict(C=, D=, mu=, F=)
    unit="trace" | "segment",           # see Q3; default "segment" (today)
)
```

- Angles in and out stay as strike/azimuth from North, [0, 180). The σ1 and
  Kmatrix orientations are azimuths, not Oda2d's CCW-from-East angles.
- Tensile stresses (σ < 0) raise `ValueError`.
- `PermeabilityResult` gains `K_fracture`, `K_matrix`, `apertures_initial`,
  `apertures` (after closure/slip), `slipped` (bool array), `F0`,
  `connectivity_used` and `K_max_azimuth`. `K` remains the total.
- Small private helpers in `analysis/permeability.py` (or a new
  `analysis/aperture.py`): `_aperture_tanh`, `_lambda_oda_hatsuyama`,
  `_walsh_closure`, `_slip_dilation`, all vectorised, written from the
  formulas (not from the port).

### 4.2 Tests

- Default call is bit-identical to today (Faults_LiDAR reference values).
- Each feature against `tools/oda2d_compare.oda2d_reference` on Utah and
  Faults_LiDAR; isotropic matrix-only case; λ fit = 12 × lambfit; tensile
  stress rejected; σ = 0 with closure on equals no closure.

### 4.3 GUI Fluid flow group

- Aperture mode combo gains "tanh (Brown & Bruhn)" with c0, c1, c2 fields.
- Connectivity: "fixed λ" field or "fit from F0 (Oda & Hatsuyama)" checkbox;
  the fitted λ is shown in the results table.
- "Matrix permeability" box: k_max, k_min, azimuth (blank = none).
- "Stress closure" box: σ1, σ2, σ1 azimuth, closure law combo, optional
  "allow slip" with C, D, μ, F. Validation: σ ≥ 0, 2 < D < 3, μ ≥ 0, 0 < F ≤ 1.
  The stress unit must be shown next to the fields (see Q6).
- Results table: K_max, K_min, K_max azimuth (new), anisotropy, tr(F2),
  λ used, mean aperture, fraction slipping. Optional plot: aperture vs length.
- `controller.permeability` passes the new keys; the cache key already uses
  all kwargs.

## 5. Questions for Roberto (judgement calls not made here)

1. **Utah data.** Are the columns trace angle (CCW from East) and trace length,
   as `oda2d` reads them? Lengths in what unit, and what is the outcrop area?
   (With A = 1, F0 ≈ 9.4e5 and lambfit saturates.)
2. **lambfit.** Should the Oda & Hatsuyama (1987) fit be offered at all? It was
   read from 3D graphs; is it valid for a 2D F0 from trace lengths? Keep the
   cap at λ = 1 (FracPaQPy convention)? It gives λ = 0.25 at F0 = 0, which
   conflicts with "0 = disconnected" – acceptable, or clamp?
3. **Segments or traces.** F (and so a fitted λ) changes ×3 between segment
   and whole-trace sums on Faults_LiDAR. Which should Oda2d-style options use,
   and should the default stay "segment"?
4. **Aperture law.** Add the tanh law as a third option, or replace the
   power law? Should the default stay constant 1 mm?
5. **Matrix permeability.** Accept K in map units² (same as K) with an
   azimuth, or ask for an isotropic value only?
6. **Stress units for Walsh.** ln σn needs a reference stress. Fix a unit
   (MPa?), add an explicit σ_ref, or leave it as in Oda2d?
7. **Walsh constants.** Keep A = t0/6, B = t0/3 (B as the aperture standard
   deviation), or expose A and B? Keep the clamp at t0 − 1e-6 m (a metre
   value inside a "map units" code)?
8. **Slip criterion.** Use τ > μ σn (strict) so nothing slips at σ = 0, or keep
   τ ≥ μ σn? Add cohesion?
9. **Slip dilation.** Keep Brown (1995) eq. 10 with slip = F·L and the default
   C = 8.3e-6, D = 2.41? In which units is C? After slip, should Walsh's B
   become √m0 (Oda2d) or stay t0/3?
10. **Correct rotation.** Confirm that `slipopen` should use a S aᵀ (bug B3),
    i.e. that the reference numbers above, not the port's, are the target.
11. **Scope.** Should stress-dependent aperture live in `permeability.py`, or
    reuse `analysis/geomechanics.py` (which already resolves σn and τ on
    segments)?
12. **Oda2d folder.** Keep `Oda2d/` as legacy reference, move it to
    `legacy/`, or fix the port's bugs in place?
