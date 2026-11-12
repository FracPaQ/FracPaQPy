# Oda2d vs FracPaQPy permeability: comparison and integration proposal

Stage one: testing and comparison. Changes so far:

- The Python port in `Oda2d/` was fixed in place, as Roberto asked (§3.4).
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
| λ | lambfit, **includes the 1/12**: code λ = 0.0210 + 0.0017 F0, but B&B98 eq. 8 gives λ = 0.0162 + 0.0021 F0; both capped at 1/12 | user value in [0, 1], with the 1/12 separate |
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

`port` = `Oda2d/oda2d.py` after the fixes in §3.4, driven by scripted prompts.
`reference` = an independent vectorised implementation of the same formulas
(`oda2d_reference` in the script). Azimuths are from North. F_max azimuth is
the direction of the dominant **pole** concentration, roughly perpendicular to
K_max.

| Run | K_max | K_min | K_max az. | K_max/K_min | F_max | F_min | tr(F) | F_max az. | λ (FracPaQPy conv.) |
|---|---|---|---|---|---|---|---|---|---|
| **FracPaQPy defaults** (t = 1e-3, λ = 1) | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| reference, segments, t = 1e-3, λ_Oda2d = 1/12 | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| port, segments, t = 1e-3, lambfit (code) | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, segments, t = 1e-3, lambfit (code) | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, segments, t = 1e-3, λ from B&B98 eq. 8 | 2.151e-13 | 1.925e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2006 |
| FracPaQPy, λ = 12·lambfit = 0.257 | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, segments, Oda2d defaults (tanh t, lambfit) | 4.118e-15 | 1.368e-16 | 24.6 | 30.11 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, **whole traces**, t = 1e-3, λ_Oda2d = 1/12 | 1.095e-12 | 7.313e-14 | 22.3 | 14.97 | 0.7738 | 0.03496 | 0.8088 | 114.2 | 1 |

FracPaQPy's reference values (K_max 1.07e-12, K_min 9.60e-14, anisotropy 11.2,
tr(F2) 0.247) are reproduced. The **unfixed** port gave rank-1 tensors
(K_min ≈ 0, anisotropy ∞) because of bug B1.

**Fixed port against the reference**, with every option on (σ = 10, 2 MPa,
slip on, Kmatrix = 1e-13, 1e-14 at 30°):

- K_max 1.18189e-13, K_min 1.64224e-14, K_max azimuth 57.80°.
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
   - The code's coefficients (0.0210, 0.0017) differ from eq. 8
     (0.0162, 0.0021). The port keeps the code's values, with a comment.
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
    - After slip the code sets σe = √m0. The paper does not state this (Q9b).

### 3.4 Bugs, and what was fixed in the port

| # | Problem (in the port and the MATLAB unless noted) | Effect | Fixed in `Oda2d/*.py` |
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
| – | lambfit coefficients ≠ B&B98 eq. 8 | λ 28% higher at F0 = 0.247 | **not changed**: comment added, see Q2b |

B3 evidence: with `a S aᵀ`, the σn and τ from `slipopen` match
`geomechanics.resolve_stress` and `walsh`'s own `l S lᵀ` to 1e-14 on every
segment. That is the standard rule for rotating a 2nd-rank tensor, whose rows
of a are the new axes.

B9 follows Table 1 and the text ("a ≈ σs, σe ≈ σs/2", so a = 2σe). In the
port, a = 2σe is also applied after slip, where σe = √m0 (Q9b).

Not fixed: the rose diagram is still a TODO. The MATLAB files keep their
syntax errors, `c(2,2)` is never set, and `getangle` has `*180*pi`.

## 4. Proposed integration design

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
    matrix_permeability=None,           # None = impermeable host rock (default)
                                        # | (k_max, k_min, azimuth_deg), m^2
    stress=None,                        # None | (sigma1, sigma2, azimuth_deg), MPa, > 0
    closure=False,                      # Walsh closure, a = t0/3, sigma_e = t0/6
    slip=None,                          # None | dict(C=8.3e-6, D=2.41, mu=0.6, beta=0.001)
)
```

- **λ, both options (Roberto).** `connectivity` is either a number in [0, 1],
  as today, or `"fit"`. With `"fit"`, λ = 12 × λ_B&B98(F0), capped at 1, and
  the result records `connectivity_used` and F0. When F0 is outside 7–22, a
  warning flags that the fit is extrapolated. Which coefficients, and the
  behaviour at F0 → 0, are Q2a/b.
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
  - a note that map units must be metres.
- **Results table:** add K_max azimuth, λ used, mean aperture and the
  fraction of fractures slipping.
- **Optional plot:** aperture vs length (B&B98 Fig. 3).

## 5. Decisions and open questions

### Decided by Roberto (2026-11-12)

| Q | Decision |
|---|---|
| 1 | Utah_OA-Sills.txt is dip / azimuth pairs, not a valid oda2d input. |
| 2 | Offer both: a user-set λ and a fitted λ. |
| 3 | Keep segments. |
| 4 | Add tanh as an extra aperture option. |
| 5 | Default: impermeable host rock; optional user matrix permeability. |
| 6 | Stresses in MPa, shared with the geomechanics σ1, σ2 and azimuth. |
| 7 | Keep the 1e-6 m aperture floor; Walsh parameters from B&B98 Table 1 (a = t0/3, σe = t0/6). |
| 8 | Slip test τ > μσn. |
| 9 | Slip dilation as in B&B98 eq. 13 (Γ((α+1)/2)), Table 1 defaults. |
| 10 | a S aᵀ rotation (B3). |
| 11 | Stress closure in `permeability.py`; σn, τ helper shared with geomechanics (done). |
| 12 | Fix the port (done), move `Oda2d/` to `legacy/` later. |
| 13 | Citations corrected to 1998 (done). |

### Still open for Roberto

- **Q2a – fit coefficients.** Use B&B98 eq. 8 (λ = 0.0162 + 0.0021 F0, as
  published), or the code's 0.0210 + 0.0017 F0? I suggest the published eq. 8.
  Should the port's `lambfit` then be changed to match it?
- **Q2b – λ → 0.** The fit gives λ_FracPaQPy = 0.19 at F0 = 0, but you want 0.
  Options:
  - (a) λ = 0 only when there are no fractures, and the fit otherwise;
  - (b) a threshold below which λ = 0 (e.g. F0 ≈ 3–6, Panda & Kulatilake
    1999, not yet read in full);
  - (c) a fit forced through the origin.
- **Q2c – 2D F0.** The fit was built on a 3D F0 (eq. 6, with π/4). Use
  Σ L²/A as Oda2d does, or include a π/4 factor?
- **Q9a – dilated aperture.** The code uses t0 + 3σ; B&B98 says "the mean
  aperture to be used … is approximately t = 3σ". Is it additive to t0, as in
  the code?
- **Q9b – σe after slip.** The code sets σe = √m0 for a slipped fracture,
  which the paper does not state, and the port now uses a = 2σe there. Keep
  this, or use σe = t/6 with the dilated aperture t?
- **Q14 – units.** Should the stress options require map units in metres?
  Options: (i) a warning, (ii) a required "metres per map unit" input,
  (iii) nothing.
