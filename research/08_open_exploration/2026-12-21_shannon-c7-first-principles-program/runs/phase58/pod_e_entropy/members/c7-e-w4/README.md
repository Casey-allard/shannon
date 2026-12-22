# c7-e-w4 — Phase 58: C1 ray curvature / interior sparse Hessian; negative d² found but no dip below vertex

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 58; same roster) |
| Target | all342 coset-ray first/second derivatives at C1 q=δ0; Hessian-vector/random directions at δ0 and sparse mixtures; negative curvature; local search within simplex; exact Rφ; seek lower/interior dip |
| Status | **All342 rays from δ0:** first derivative positive (min6.4475, max9.4424); raw finite-difference second derivative negative for all342 at h=1e−3 (most negative g=7/42 ~−1459), **but |d²| grows as h→0 (−679 at2e−3,−1351 at1e−3,−2686 at5e−4) → boundary cusp/φ-grid artifact, not a reliable negative Hessian**. Ray profiles t=.01…1 have min at t=1 (translated vertex, same Rφ) for all342; **zero interior t has Rφ below baseline .429687 (grid; exact .429682791149)**. **Interior sparse mixtures** q=(1−ε)δ0+ε e_g (bases .992–1.291) show genuine negative directional d² for several (g1 ε.2 −10.27; g1 ε.5 −5.76; g200 ε.5 −11.60; g100 ε.3 +5.18); random-direction line searches best `.840141` still far above vertex `.429687`. No lower/interior dip below C1 vertex found. EOH out of scope; corridor unchanged. |

## 1. Evaluator/accuracy

Correct X-syndrome-averaged 343-coset evaluator for C1 (rows from Phase48);
φ grid10001 interpolation. Baseline q=δ0 gives Rφ `.429687033907`
(grid; exact baseline `.429682791149`, error ~4.2e−6), R2
`.261451487651`, E 2.901287858253. Finite differences use one-sided
three-point at t=0 with h∈{5e−4,1e−3,2e−3}; profiles t∈{.01,.02,.05,.1,
.2,.35,.5,.75,1}. `scripts/01_c1_curvature.py`, `outputs/c1_curvature.json`.

## 2. All342 rays q(t)=(1−t)δ0+t e_g

- First derivative at 0+ (h=1e−3): **all positive**, range `.6.447522–9.442375`;
  so every single-coset direction initially increases Rφ (matches Phase48).
- Second finite-diff derivative h=1e−3: **negative for all342**; most negative
  g=7 and g=42 (`−1459.1365`), then g=189 (`−1443.6665`). But values scale
  as h decreases: for g=7 d² = −679.33 (h=2e−3), −1459.14 (h=1e−3),
  −2846.96 (h=5e−4) — |d²| roughly doubles as h halves → cusp/nonsmooth
  boundary (φ near C=1, grid interpolation), **not trustworthy true negative
  curvature**. At boundary q=δ0 feasible tangent directions only rays, so
  difference directions aren't feasible negative directions.
- Profile minimum: for every g, min over t∈(.01..1) is at **t=1**
  (`min_profile=.429687033907`, same as vertex); **0/342 rays have any
  interior grid t with Rφ below baseline**; Rφ rises then returns to
  baseline at t=1. No interior dip along rays.

## 3. Interior sparse mixtures / random Hessian directions

At q=(1−ε)δ0+ε e_g (positive on both cosets; feasible v=e0−eg small±t):
| g,ε | base Rφ | min directional d² (v=e0−eg) |
|---|---:|---:|
| g1,ε.2 | .991708 | **−10.27** |
| g1,ε.5 | 1.233801 | **−5.76** |
| g100,ε.3 | 1.290908 | +5.18 |
| g200,ε.5 | 1.273654 | **−11.60** |

Negative curvature exists at interior sparse mixtures for some directions,
confirming nonconvexity (d² values of order ~5–12, robust h=1e−3; no h-scaling
artifact). However bases are already ~.99–1.29, far above vertex .4297.
Random zero-sum directions in 6-coset mixtures (ε=.1/.3, 5 each; bases
.929–1.291): estimated d²/d¹ and line searches over t∈±{.01,.02,.05,.1,.2}
gave best Rφ `.840141` (all > vertex baseline). No random-direction step
produced value below .429687/.429682791.

## 4. Status / missing

No interior dip below C1 vertex; vertex baseline remains best tested
`.429682791149`. Negative curvature at sparse mixtures is real but lives in
high-Rφ region; no path to a below-baseline point constructed. Boundary ray
D² requires analytic differentiation/nonsmooth treatment; current raw
finite-diff negative values are not certified Hessian eigenvalues. No
unconditional Θ claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_c1_curvature.py` → `outputs/c1_curvature.json`, `.log`
Read-only inputs: C1 K rows, Phase48 coset setup. Only this member dir
written; no pycache; no git.
