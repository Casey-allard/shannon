# Phase 16 / W4 — derivatives/Hessian of R_phi/R2 at u1 face point H

**Worker:** `c7-pod-s/c7-s-w4` (task-118, tree-6be26c8968d658d3)
**Write scope:** `runs/phase16/pod_s_spectral/w4_theory_deriv/` only.

## 0. Bottom line

- Reproduced the exact Phase-14/15 values at `H`: n=3, u1,
  `Rφ(H)=0.152490663`, `R2(H)=0.081251211`, target `0.450037047`.
- `H` is a **boundary vertex** of `P_3`, not an interior point. Its tangent
  cone is `{z∈ker W^{⊗3}: z_x≥0 for x∉H}` (kernel dim218). At `H`, sequential
  levels `i=1,2` have `C_i=1`; `φ(C)` is **not C² at C=1** (`φ(1−ε)≈ε|log ε|`,
  derivative diverges), so an ordinary Hessian at `H` does not exist. Finite
  difference “Hessian at H” is not meaningful.
- Along the feasible ray `p_t=(1−t)H+t·uniform`, `Rφ` and `R2` both increase
  from `H`: slopes at t=0 approx `9.808` (`Rφ`) and `2.561` (`R2`); values
  `t=.001: Rφ=.160325, R2=.083812`; `t=.01: .211106,.106894`;
  `t=1: 2.219799,2.110798`. No feasible decreasing direction found; H remains
  the smallest known `Rφ/R2` point.
- Hessian on the full tangent space was computed at the **interior mixture**
  `pδ=.99 H+.01 uniform` (not H, not near minimizer; `Rφ=.211106>H`). All
  218 `Rφ` eigenvalues are negative (min −54638.9, max −3261.3); `R2` has
  217 negative, one positive (+98.61). This reflects strong **nonconvexity /
  singular boundary curvature** near `C_i→1`, not a counterexample and not
  the Hessian at H. There is no second-order convexity proof available.

No proof of uniform `Rφ≥c n` or `R2≥c n`; no counterexample; no finite-only
Θ(C7) claim.

## 1. Exact evaluator and values

`scripts/01_core_R.py` builds `W=W_{u1}^{⊗3}`, `p_H=uniform on
H={x0+2x1+3x2=0}` (49 support, 343 states), and vectorized sequential
conditional rows `q_i`, `C_i=Σq_i²`, `φ(C)` (two-valued m≤7, k enumeration),
`Rφ=Σ Eφ(C_i)−nΛln(1/u1)`, `R2=ΣE[−ln C_i]−nΛln(1/u1)`.

At H:
- `Eφ=.602527710` (only level0; levels1,2 deterministic `C=1`, `φ=0`),
- `E[-ln C]=.531288258`, `EH=.744071682`, `E_q[a]=.764247963`,
- target `.450037047`, `Rφ=.152490663`, `R2=.081251211`.
At uniform: `Rφ=2.219798673`, `R2=2.110798232`, target `.929309179`.
Matches Phase-14/15 outputs; output [01_core_values.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_s_spectral/w4_theory_deriv/outputs/01_core_values.json>).

## 2. Tangent structure and boundary non-smoothness

- `P_3={p≥0, sum1, W^{⊗3}p=θ^-3 1}`; affine dim `7³−5³=218`; tangent space
  `ker W^{⊗3}` (dim218). `H` has support49 and is positive there, zero on294
  states. Directions preserving feasibility to first order at H satisfy
  `z∈ker W^{⊗3}` and `z_x≥0` for `x∉H` (tangent cone); no nonzero tangent
  supported only on H (W_SS invertible), so H is a pointed vertex.
- At H, conditional levels i=1,2 are deterministic (`C_i=1`). `φ(C)` is
  concave near1 with `φ'(C)→−∞` as `C→1−`; `Rφ` is not C² at H. `R2` is
  smooth in C away from C=1 but `C→1` causes large second derivatives.
- Feasible uniform ray: monotone increasing `Rφ,R2`; one-sided slopes positive.
  Thus local first-order evidence at H is consistent with H being a local
  minimum on the tangent cone, but not a proof (need all feasible directions).

Output [02_tangent_hessian.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_s_spectral/w4_theory_deriv/outputs/02_tangent_hessian.json>).

## 3. Interior-mixture Hessian (not at H) and interpretation

Using H-translation symmetry the 218-dim tangent space decomposes into 25 real
isotypic blocks (dims 6,10,8,10,10,8,8,10,12,10,10,8,6,8,10,10,8,8,10,8,8,8,8,8,8;
sum218). Central finite differences at `pδ=.99 H+.01 uniform`,
`h=2e-4`, 3897 evaluations:
- `Rφ(pδ)=.211105846`, `R2(pδ)=.106893914` (both above H);
- `Rφ` eigenvalues all negative: min `−54638.91`, max `−3261.34`;
- `R2` eigenvalues: min `−54619.77`, max `+98.61` (1 positive, 217 negative;
  positive in trivial block).

Interpretation: computing at an interior convex mixture, not at the boundary
vertex H and not at a near-minimizer; the huge negative curvature is driven by
`C_i` near1 and the `φ`/`−lnC` singularity, so it is **not** evidence against
H being a local/global minimum and **not** a counterexample. It shows the
functions are highly nonconvex in the interior and no naive positive-Hessian
convexity argument can work. A proof would need a stratified/tangent-cone
analysis at deterministic boundaries, or a different global inequality.

## 4. H×H and proof fragments

- Rφ and R2 are additive on tensor products (Phase14 verified):
  `H×H n6: Rφ=.304981326=2*.152490663`, `R2` likewise additive; product
  directions inherit factor behavior. No n6 Hessian was computed (117649
  states) and no new n6 curvature result is claimed.
- No uniform lower bound `Rφ≥c n`, `R2≥c n`, or `Λ_n≥Λ0` proved. Obstructions:
  `φ(1−C)` per-coordinate fails; deterministic levels `C_i=1`; boundary
  non-C²; no convexity. H remains best known minimum of Rφ/R2.

## 5. Files

- [scripts/01_core_R.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_s_spectral/w4_theory_deriv/scripts/01_core_R.py>)
- [scripts/02_tangent_hessian.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_s_spectral/w4_theory_deriv/scripts/02_tangent_hessian.py>)
- [outputs/01_core_values.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_s_spectral/w4_theory_deriv/outputs/01_core_values.json>)
- [outputs/02_tangent_hessian.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_s_spectral/w4_theory_deriv/outputs/02_tangent_hessian.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase16/pod_s_spectral/w4_theory_deriv/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
