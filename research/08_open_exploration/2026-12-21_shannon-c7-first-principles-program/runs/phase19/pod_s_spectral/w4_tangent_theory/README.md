# Phase 19 / W4 — tangent reduction of R_full≥0 to cubic Q_{C0}

**Worker:** `c7-pod-s/c7-s-w4` (task-127, tree-6be26c8968d658d3)
**Write scope:** `runs/phase19/pod_s_spectral/w4_tangent_theory/` only.

## 0. Bottom line

- Derived the exact tangent reduction and recorded a normalization discrepancy
  in the assigned formula (details §1).
- Optimized a **single C0** over five known face points
  (H, uniform, p1³, H×H, p_outer): the tangent lower bound is positive at all
  five iff `C0∈[0.4029088457, 0.4058243663]`, with maximin
  `C0*=.4048817487`, `min L=.0022247375>0`. H sets the lower endpoint,
  p_outer sets the upper endpoint; H×H gives `.04337` at C0_H.
- At H the threshold interval for `L_H(C0)≥0` is
  `C0∈[.4029088457,.9055896380]`; equality at `C0=C_H=.5878471828`.
- No proof for all `P_n`; no SOS/convexity found. The tangent lower bound is a
  cubic in p (quadratic C_full times 1/C0 plus energy term) and can be negative
  for C0 outside the intersection at known points. No counterexample to
  R_full≥0; no finite-only Θ claim.

## 1. Exact tangent condition and normalization

`R_full(p)=−ln C_full(p)−T(p)`, where
`C_full=m^{-2}Σ_{x,y}p_xp_y²W_xy²`,
`T=E_q[a]ln(1/u1)=(ln(1/u1)/m)Σ_{x,y}p_xp_yW_xy a(x,y)`.

Since `ln C ≤ ln C0 + C/C0 −1` for all C>0, with equality at C=C0:

`R_full(p) ≥ 1−lnC0−C_full(p)/C0−T(p) =: L_{C0}(p)`.

Multiplying by `m²`:

`Q_correct(C0;p)=m²(1−lnC0) − (m²/C0)C_full − m² T`
`= m²(1−lnC0) − (1/C0)Σ p_xp_y²W_xy² − m ln(1/u1) Σ p_xp_yW_xy a`.

**Note:** the formula in the assignment,
`m²(1−lnC0)−(m²/C0)Σ p_xp_y²W_xy²−ln(1/u1)Σ p_xp_yW_xy a`,
after substituting `Σ=m²C_full` equals
`m²[1−lnC0−(m²/C0)C_full−T/m]`, not the tangent RHS above (extra `m²` on C
and `T/m`). The exact tangent polynomial is `Q_correct`; we use `L_C0`/Q_correct
below. (m=m3=θ^-3=.0273842934; m²=.0007498995262.)

## 2. Range of C_full and C0 optimization

Known `C_full` values (all positive):
H n3 `.5878471828`; uniform n3 `.0478297518`; p1³ `.3575138405`;
H×H n6 `.3455643103`; p_outer n6 `.0175382888`; uniform n6 is even smaller
`(.04782975)^2=.00228768`. Known range `.00229.. .58785` (no proven extrema).
`R_full` values: H `.0812512111`, uniform3 `2.1107982324`, p1³ `.6149997102`,
H×H `.1625024222`, p_outer `2.1847504978`.

For each point, `L_{C0}=1−lnC0−C/C0−T` is a lower bound on R_full with
equality at `C0=C`; `L_{C0}≥0` holds on an interval around C:

| point | C | T | R_full | C0 interval for L≥0 |
|---|---:|---:|---:|---|
| H n3 | .587847 | .450037 | .081251 | [.402909, .905590] |
| uniform n3 | .047830 | .929309 | 2.110798 | [.010293, 1.024285] |
| p1³ | .357514 | .413581 | .614999 | [.140103, 1.389833] |
| H×H n6 | .345564 | .900074 | .162502 | [.205302, .648711] |
| p_outer n6 | .017538 | 1.858618 | 2.184750 | [.003699, .405824] |

Intersection over these five: `[.4029088457,.4058243663]`; maximin at
`C0*=.4048817487`, `min L=.0022247375>0` (H lower bound is the active lower
end, p_outer upper). At H alone, Q_correct>0 iff `C0` in the H interval;
at `C0=C_H` L=R_full=.0812512111.

## 3. Cubic structure / proof fragments

- `Q_correct` is cubic in p via `Σ p_xp_y²W_xy²` plus quadratic energy and
  constant; not convex/concave globally. The tangent inequality is exact only
  at `C_full=C0`; away from it, the gap is
  `ln(C/C0)+1−C/C0 ≥0` (R_full−L=|lnx+1−x|). A fixed C0 cannot be tight at all
  points; hence narrow intersection.
- Proving `R_full≥0` by one fixed C0 requires showing
  `C_full(p)/C0+lnC0−1+T(p)≤0` for all p∈P_n — a cubic inequality on the face,
  unproved. No SOS decomposition found; C0 can be chosen only to balance known
  points (~.4049), where H and p_outer nearly saturate the tangent bound.
- H×H/p_outer show known points do not refute the tangent approach; local
  slopes of R_full at H are finite positive (`R_full` H→uniform slope1.18632;
  R_J slope2.19117; product H×H doubles).

## 4. n=6 block reduction

`C_full(p⊗q)=C_full(p)C_full(q)`, `T(p⊗q)=T(p)+T(q)`,
`R_full(p⊗q)=R_full(p)+R_full(q)` (additive). Therefore if `R_full≥0` is
proved on `P_3` (or via L_{C0} for all p), it extends by additivity to all
tensor products `P_3^{⊗m}`, including H×H and uniform n6. However:
- `P_6` has non-product points (e.g. p_outer support16807), so tensor additivity
  does not prove n6 face.
- The tangent lower bound `L_{C0}` is not multiplicative: at C0*=`.40488`,
  `L(H×H)=1−lnC0*−(.345564/C0*)−.900074=.1504>0` (positive), but one must check
  products separately; generally `L_{C0}(p⊗q)` is not implied by
  `L_{C0}(p),L_{C0}(q)`.
- A proof of R_full≥0 on P_n via tangent reduction still needs the universal
  cubic inequality; the known-point intersection gives only a finite test
  certificate (positive margins), not an all-n proof.

## 5. Status

No counterexample to R_full≥0; no universal proof/SOS; single C0 can certify
known five points with margin `.00222474`; H×H and p_outer active. No
finite-only Θ(C7) claim.

## 6. Files

- [scripts/01_C0_tangent.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase19/pod_s_spectral/w4_tangent_theory/scripts/01_C0_tangent.py>)
- [outputs/01_C0_tangent.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase19/pod_s_spectral/w4_tangent_theory/outputs/01_C0_tangent.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase19/pod_s_spectral/w4_tangent_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
