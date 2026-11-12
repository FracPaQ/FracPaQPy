# Oda2d vs FracPaQPy permeability: comparison and integration proposal

Stage one: testing and comparison. No package code (`fracpaqpy/core`,
`analysis`, `plotting`, `gui`) was changed. The Python port in `Oda2d/` was
fixed in place, as Roberto asked (§3.4); the MATLAB files were left as they are.
All numbers below come from `python tools/oda2d_compare.py`.

**Source.** The code follows Brown, S.R. & Bruhn, R.L. (1998), "Fluid
permeability of deformable fracture networks", *J. Geophys. Res.* 103(B2),
2489–2500, doi:10.1029/97JB03113. The code comments say "1996". The preprint,
Sandia report SAND97-0159 (Jan 1997, <https://www.osti.gov/servlets/purl/468522>),
contains the original MATLAB and was the source for the literature check in
§3.5. The JGR version itself was not read (paywalled).

## 1. What was compared

| | Oda2d (Brown & Bruhn 1998) | FracPaQPy (`fracpaqpy/analysis/permeability.py`) |
|---|---|---|
| Input | one line per fracture: trace angle θ, trace length ("diam") | traces from a node/SVG file, split into segments |
| Unit of computation | whole fracture | **each segment** (F2 and P sum over `trace.segments`) |
| Angle | θ counter-clockwise from +x (East), [0, 180] | strike clockwise from North, [0, 180) |
| Tensor frame | x1 = East, x2 = North | x1 = North, x2 = East (n = [cos(strike+90), sin(strike+90)]) |
| Fabric tensor | c = (1/A) Σ L² n n | F2 = (1/A) Σ L² n n (identical) |
| Crack tensor | P = (1/A) Σ t³ L n n | P = (1/A) Σ t³ L n n (identical) |
| Aperture | t0 = c0 + c1 tanh(L / c2), default c = [0, 1e-3, 100] (≈1 mm max) | constant (default 1e-3) or a·L^b |
| Stress closure | Walsh & Grosenbaugh (1979): δ = A + B ln σn, t = t0 − δ | none |
| Shear dilation | Brown (1995) eq. 10, if τ ≥ μ σn (port now: τ > μ σn) | none |
| λ | `lambfit`: λ = 0.021 + 0.0017 F0, capped at 0.0833; **includes the 1/12** | user value in [0, 1]; the 1/12 is separate |
| K | KP = λ (tr P I − P) + Kmatrix | K = (λ/12)(tr P I − P) |
| Matrix permeability | anisotropic Kmatrix (two values + orientation) added | none (host rock impermeable) |
| Area | prompted, default 1.0 | bounding box of the traces |
| Units | stresses in MPa (paper's figure captions); aperture in m | "map units" throughout; K in map units² |

Conversions used in the script: strike = (90 − θ) mod 180 (the same map turns
a direction measured CCW from East into an azimuth), and
λ_FracPaQPy = 12 λ_Oda2d.

**Utah_OA-Sills.txt** holds dip / azimuth pairs (Roberto), not trace angle and
length. As given, `oda2d` reads it as angle and length, which is meaningless,
so it is no longer used in the comparison. All runs below use
`tests/data/Faults_LiDAR.txt`.

## 2. Results (Faults_LiDAR, 582 segments, A = 3.74e5 map units²)

`port` = `Oda2d/oda2d.py` after the fixes in §3.4, driven by scripted prompts.
`reference` = an independent vectorised implementation of the same formulas
(`oda2d_reference` in the script). Azimuths are from North. F_max azimuth is
the direction of the dominant **pole** concentration, so it is roughly
perpendicular to the dominant strike and to K_max.

| Run | K_max | K_min | K_max az. | K_max/K_min | F_max | F_min | tr(F) | F_max az. | λ (FracPaQPy conv.) |
|---|---|---|---|---|---|---|---|---|---|
| **FracPaQPy defaults** (t = 1e-3, λ = 1) | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| reference, segments, t = 1e-3, λ_Oda2d = 1/12 | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 1 |
| port, segments, t = 1e-3, lambfit | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, segments, t = 1e-3, lambfit | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| FracPaQPy, λ = 12·lambfit = 0.257 | 2.756e-13 | 2.467e-14 | 22.4 | 11.17 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, segments, Oda2d defaults (tanh t, lambfit) | 4.118e-15 | 1.368e-16 | 24.6 | 30.11 | 0.2315 | 0.01553 | 0.247 | 113.4 | 0.2570 |
| reference, **whole traces**, t = 1e-3, λ_Oda2d = 1/12 | 1.095e-12 | 7.313e-14 | 22.3 | 14.97 | 0.7738 | 0.03496 | 0.8088 | 114.2 | 1 |

FracPaQPy's reference values (K_max 1.07e-12, K_min 9.60e-14, anisotropy 11.2,
tr(F2) 0.247) are reproduced. The **unfixed** port gave rank-1 tensors here
(K_min ≈ 0, anisotropy ∞) because of bug B1.

Fixed port against the reference with every option on (σ = 10, 2 MPa, slip on,
Kmatrix = 1e-13, 1e-14 at 30°): K_max 1.41184e-13, K_min 1.92513e-14,
K_max azimuth 58.23°. Port and reference agree to ≤ 2e-10 (relative). The
residual comes from writing the input file with 10 significant digits.

Stress sensitivity (reference, t0 = 1e-3, λ = 1, stresses in MPa, slip
parameters C D μ F = 8.3e-6 2.41 0.6 0.001, slip test τ > μ σn):

| σ1, σ2 (MPa) | σ1 direction | Slip | mean t | segments slipping | K_max | K_min | K_max az. | K_max/K_min |
|---|---|---|---|---|---|---|---|---|
| 0, 0 | – | off/on | 1.000e-03 | 0 | 1.072e-12 | 9.597e-14 | 22.4 | 11.17 |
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

With the original slip test τ ≥ μ σn, every segment "slipped" at σ = 0 and K_max
rose 6× (6.6e-12). Under the strict test it now does not slip.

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
2. **Where the 1/12 sits.** Oda2d's λ includes it; FracPaQPy keeps it separate.
3. **Segments vs whole traces.** FracPaQPy currently sums over **segments**.
   P is linear in L, so K changes little (K_max 1.072e-12 vs 1.095e-12), but F is
   quadratic in L: tr(F) is 0.247 on segments and 0.809 on whole traces. This
   matters as soon as F0 drives λ.
4. **Area.** Oda2d prompts for it; FracPaQPy uses the bounding box.
5. **Stress sign.** Both are compressive positive. Oda2d silently gave "no
   closure" for tensile σn; the fixed port now rejects σ < 0, as
   `compute_geomechanics` does.

### 3.3 Different models (features FracPaQPy does not have)

6. **Aperture–length law.** t = c0 + c1 tanh(L/c2) saturates at c0 + c1. On
   Faults_LiDAR (segments 0.06–66 m, mean 9 m) the default gives a mean
   aperture ≈ 90 µm. With the same λ (lambfit), K_max is then 67× lower than
   with a 1 mm constant aperture (4.1e-15 vs 2.8e-13).
7. **λ from F0 (`lambfit`).** A linear fit to Fig. 12 of Oda, Hatsuyama &
   Ohnishi (1987, JGR 92(B8), 8037–8048), whose data span F0 ≈ 7–22 only.
   - The fit gives λ_FracPaQPy = 0.257 on Faults_LiDAR (tr F = 0.247), which is
     well outside that range.
   - It gives λ = 0.252, not 0, at F0 = 0, so it has no percolation threshold.
   - The F0 behind the fit is the 3D penny-crack form, ρ(π/4)∫r³f(r)dr.
8. **Matrix permeability.** Added as a rotated diagonal tensor.
9. **Stress-dependent closure (`walsh`).**
   - The law is δ = A + B ln σn, with σn in MPa and no reference stress.
   - The code uses B = t0/3 and A = B/2 = t0/6. There is no closure below
     σn = e^(−A/B) = 0.61 MPa.
   - When δ > t0, the aperture is set to 1e-6 m: the clamp subtracts 1e-6 from
     the closure, not from the aperture.
   - At 20, 10 MPa most apertures reach that floor and K falls by nearly 7
     orders of magnitude.
10. **Shear dilation (`slipopen`).**
    - A fracture slips if τ > μ σn. Slip = F·L, and the aperture becomes
      t0 + 3√m0 (mean aperture ≈ 3σ).
    - The Walsh B of a slipped fracture becomes √m0, independent of t0. This
      step is in the code only, not in the paper's text.

### 3.4 Bugs, and what was fixed in the port

| # | Bug (port and MATLAB unless noted) | Effect | Fixed in `Oda2d/*.py` |
|---|---|---|---|
| B1 | pole loop overwrites scalars `np1, np2` | every fracture gets the last fracture's pole; F, P rank 1 | yes: one pole per fracture |
| B2 | `sqrt(None)` when a fracture does not slip | crash with slip on (reproduced on Faults_LiDAR, 10, 2 MPa) | yes |
| B3 | `slipopen` rotates with `a S a` instead of `a S aᵀ` | wrong σn, τ: for σ = 30, 10 MPa at 40°, σn ranged from −22 to +18 instead of 10–30 | yes (see Q10 below) |
| B4 | eigen-sort `elif` mislabels the minor axis; equal eigenvalues leave K1 undefined | plot only / crash | yes (`eigh`, sorted) |
| B5 | "Mean aperture × 6 microns" | wrong printout | yes (× 1e6) |
| B6 | `oda2d()` returns nothing | not scriptable | yes: returns `Fdata, Kdata` as `oda2d.m` |
| B7 | subplot prompts: string index, wrong defaults | crash when answered | yes (1-based answers, defaults 1 and 2) |
| – | tensile stresses accepted; negative Kmatrix accepted | silent | yes: `ValueError` |
| – | slip test `>=` | slip at zero stress | changed to `>` (Roberto) |
| – | unused `pandas` import | extra dependency | removed |

B3 evidence: with `a S aᵀ`, `slipopen`'s σn and τ match
`fracpaqpy.analysis.geomechanics.compute_geomechanics` and `walsh`'s own
`l S lᵀ` to 1e-14 on all 582 segments. With `a S a` they differ by up to
45 MPa. This is the standard rule for rotating a 2nd-rank tensor (rows of a
are the new axes), so it is a transcription bug, not a modelling choice.

Not fixed: the rose diagram is still a TODO. The MATLAB files have syntax
errors (`D = slipstuff(2):`, `num2str(1*6mean(t))`, `aij = [l(1) l(2; ...]`,
`linspace(0:0.001:(2*pi))`) and also `c(2,2)` never set and
`acos(n1)*180*pi` in `getangle`. They were left as they are.

### 3.5 Points found by the literature check (not yet acted on)

- **L1 – possible Γ transcription error.** SAND97-0159 eq. 13 (Brown 1995 eq. 10)
  and its `slipopen.m` use [Γ((α+1)/2)]². Both copies in this repo use
  (Γ(α+1)/2)². For D = 2.41 the repo version makes m0 1.77× smaller and the
  dilation 3√m0 1.33× smaller. Read from a scanned report by the literature
  search; needs confirming against the JGR paper before changing.
- **L2 – A and B swapped?** SAND97-0159 Table 1 gives A = t0/3 and σe (= B) =
  t0/6, labelled "rough estimates based on Brown & Scholz (1985a)". The text
  gives A ≈ σs and σe ≈ σs/2, i.e. A ≈ 2B. The original `oda2d.m` sets
  B = t0/3, A = t0/6, the reverse. The no-closure threshold moves from
  0.61 MPa (code) to 0.14 MPa (Table 1).
- **L3 – where C and D come from.** C = 8.3e-6 and D = 2.41 are for the Austin
  Chalk sample "ORYX" in Brown (1995). C = (α−1)σs²(2π/λ0)^(α−1) has units of
  m^(3−α), so it depends on D and on the length unit. Table 1 ranges:
  C 4e-6 to 7e-3, D 2.1–2.6, F 0.001–0.01 (Cowie & Scholz 1992).
  μ = 0.6 is a personal communication.
- **L4 – reference stress.** Walsh (1981) writes the law relative to a
  reference stress σ*. Brown & Bruhn drop it, so σn is effectively in MPa
  with σ* = 1 MPa.
- **L5 – λ near threshold.** Panda & Kulatilake (1999, J. Eng. Mech. 125(1),
  41–50) report zero permeability below F0 ≈ 3–6 and continuum behaviour above
  F0 ≈ 10–30. Seen at abstract level only.

## 4. Proposed integration design

Keep one function, `compute_permeability`. All new options default to "off",
so today's numbers, the GUI and the tests are unchanged.

### 4.1 New options on `compute_permeability`

```python
compute_permeability(
    network,
    aperture=1e-3, aperture_factor=None, aperture_exponent=None,
    aperture_model="constant",          # "constant" | "power_law" | "tanh" (new, Roberto)
    aperture_tanh=(0.0, 1e-3, 100.0),   # (c0, c1, c2): t = c0 + c1 tanh(L / c2)
    connectivity=1.0,                   # lambda in [0, 1], 1/12 kept separate
    matrix_permeability=None,           # None = impermeable host rock (default)
                                        # | (k_max, k_min, azimuth_deg)
    stress=None,                        # None | (sigma1, sigma2, azimuth_deg), MPa, > 0
    closure="none",                     # "none" | "walsh"
    walsh_params=None,                  # see Q7 / L2
    slip=None,                          # None | dict(C=, D=, mu=, F=), test tau > mu sigma_n
)
```

- Angles in and out are azimuths from North. σ1 uses the same `theta`
  convention as `compute_geomechanics`.
- σ ≤ 0 raises `ValueError`, as in `compute_geomechanics`.
- A λ fit from F0 is **not** proposed until Q2 is settled.
- `PermeabilityResult` gains:
  - `K_fracture`, `K_matrix` (`K` remains the total);
  - `apertures_initial`, `apertures`, `slipped`;
  - `K_max_azimuth`.
- **Where the code goes (Q11).** Closure and slip go in
  `analysis/permeability.py`, as Roberto prefers. The resolved σn and τ come
  from one small shared helper in `analysis/geomechanics.py`, e.g.
  `resolve_stress(angles, sigma1, sigma2, theta) -> (sn, tau)`. That code
  already exists there (lines 144–149), and the B3 check shows it is the
  correct formula, so it is not written twice.
- This means a small refactor of `geomechanics.py`: extract the helper, no
  behaviour change. It needs Roberto's OK because that file is analysis code.

### 4.2 Tests

- The default call is bit-identical to today (Faults_LiDAR reference values).
- Each feature is checked against `tools/oda2d_compare.oda2d_reference`.
- Other cases:
  - an isotropic matrix-only case;
  - tensile stress rejected;
  - σ below the Walsh threshold equals no closure;
  - no slip at σ = 0;
  - σn and τ identical to `compute_geomechanics`.

### 4.3 GUI Fluid flow group

- **Aperture mode combo:** add "tanh (Brown & Bruhn)" with c0, c1, c2 fields.
- **"Matrix permeability" box:** unchecked by default, meaning impermeable host
  rock. When checked, it shows k_max, k_min and azimuth.
- **"Stress-dependent aperture" box:** unchecked by default. When checked:
  - σ1, σ2 and the σ1 azimuth are **taken from the Geomechanics group**
    (Roberto, Q6), labelled MPa;
  - a closure law combo;
  - optional "allow slip" with C, D, μ and F;
  - validation: σ > 0, 2 < D < 3, μ ≥ 0, 0 < F ≤ 1.
- **Results table:** add K_max azimuth, mean aperture and the fraction of
  fractures slipping.
- **Optional plot:** aperture vs length.
- **Controller:** `controller.permeability` reads the geomechanics stresses
  and passes the new keys. The cache key already includes all kwargs.

## 5. Decisions and open questions

### Decided by Roberto (2026-11-12)

| Q | Decision |
|---|---|
| 1 | Utah_OA-Sills.txt is dip / azimuth pairs, not a valid oda2d input. |
| 3 | (Answer) FracPaQPy builds F2, P and K on **segments**. |
| 4 | Add tanh as an extra aperture option. |
| 5 | Default: impermeable host rock; optional user matrix permeability. |
| 6 | Stresses in MPa, shared with the geomechanics σ1, σ2 (and azimuth). |
| 8 | Slip test τ > μ σn: no slip at zero stress. |
| 11 | Stress closure in `permeability.py` (σn, τ helper shared with geomechanics, see §4.1). |
| 12 | Fix the port now (done), move `Oda2d/` to `legacy/` later. |

### Still open for Roberto

2. **λ.** λ should go to 0 with no fractures, and `lambfit` does not (0.252
   at F0 = 0). It is also fitted to a 3D F0 over 7–22 only. Choose one:
   - (a) keep λ user-set only, as today;
   - (b) a λ(F0) with a threshold (e.g. Panda & Kulatilake 1999), after reading
     Oda et al. (1987) Fig. 12 and the 2D normalisation of F0;
   - (c) something else.
3. **Segments or traces.** Should the Oda2d-style options keep segments (as
   today), or should a "whole traces" option be added? tr(F) differs 3× on
   Faults_LiDAR.
7. **Walsh constants (L2, L4).** Choose between:
   - the code's B = t0/3, A = t0/6;
   - the paper's Table 1, A = t0/3, B = t0/6;
   - exposing A and B (with an explicit σ_ref = 1 MPa).

   Also: keep the 1e-6 m aperture floor?
9. **Slip dilation (L1, L3).**
   - Confirm the Γ((α+1)/2) form against the JGR paper before changing.
   - Keep slip = F·L, C = 8.3e-6 and D = 2.41 as defaults (C depends on D and on
     the length unit)?
   - Keep the code-only rule that a slipped fracture's Walsh B becomes √m0?
10. **Rotation (B3).** Now fixed. The evidence is in §3.4: a S aᵀ is the only
    version consistent with `walsh` and `compute_geomechanics`. Please confirm
    you are happy with it.
11. **Refactor.** OK to extract the σn, τ helper from
    `analysis/geomechanics.py` (no behaviour change)?
13. **Citations.** OK to correct "Brown & Bruhn 1996" to 1998 in the port's
    comments when it moves to `legacy/`?
