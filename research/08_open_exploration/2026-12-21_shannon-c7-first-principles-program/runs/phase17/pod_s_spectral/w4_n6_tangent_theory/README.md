# Phase 17 / W4 — n=6 face structure around H×H: tangent, nonproduct directions, slopes

**Worker:** `c7-pod-s/c7-s-w4` (task-121, tree-6be26c8968d658d3)
**Write scope:** `runs/phase17/pod_s_spectral/w4_n6_tangent_theory/` only.

## 0. Bottom line

- Characterized the n=6 face at `p0=p_H⊗p_H`: affine/tangent dimension
  `7^6−5^6=102024`; `W6` rank `15625`; support size `2401`; outside states
  `115248`; feasible tangent cone `{z∈ker W6: z_x≥0 outside support}`.
  `H×H` is a vertex (W restricted to support invertible).
- Product tangent subspace `{v⊗p_H+p_H⊗w: v,w∈ker W3}` has dimension **436**;
  non-product complement dimension **101588**. Constructed explicit non-product
  feasible direction `z=p_outer−p0`, where `p_outer` is uniform on
  `H6=ker(1,2,3,1,2,3)` (support16807). Verified `p_outer∈P6` via coset weight
  sums: all seven cosets have equal `W6 p_outer=θ^-6=.0007498995262`.
- **Rφ first variation along generic non-product feasible directions is
  +∞ (positive barrier), not negative:** at H×H levels i=1,2,4,5 are
  deterministic `C_i=1`; outside mass makes them non-deterministic with
  `1−C_i=a_i t+O(t²)`, and `φ(1−ε)~(ε/2)ln(2/ε)` (plus derivative
  `~(a_i/2)ln(1/t)→+∞`). Thus Rφ is not differentiable at H×H and has no
  finite Hessian; no descending first-order nonproduct direction. Product
  uniform-ray slopes are positive (`~19.616` Rφ, `~5.122` R2, twice Phase16
  n3 slopes) by tensor additivity.
- **R2:** at deterministic levels `d/dt[−ln C_i]=−C_i'(0)≥0`; non-deterministic
  levels i=0,3 could in principle have negative derivative but no negative
  direction found. Full n6 R2 slope along `p_outer−p0` was not computed (would
  require sparse 117649-state evaluation); open. No counterexample, no proof of
  uniform Rφ/R2 lower bound, no finite-only Θ(C7) claim.

## 1. Tangent/normal structure

- `P6={p≥0, sum1, W^{⊗6}p=θ^{-6}1}`; rank `W^{⊗6}=5^6=15625`, so face dimension
  `117649−15625=102024`; tangent space `ker W^{⊗6}` (same dimension). Normal
  space is spanned by the `15625` positive-mode constraints (W rank per coord5).
- Support `H×H=2401`. For `z∈ker W6`, feasibility at `p0` to first order is
  `z_x≥0` for the `115248` outside states; `H×H` is a vertex because
  `W^{⊗6}|_{H×H}` is invertible (no nonzero tangent supported only on H×H).
- Product tangent: `z=v⊗p_H+p_H⊗w`, `v,w∈ker W3` (dim218 each). Injective:
  outside support `v_out=w_out=0`; on support constant `v,w` must vanish since
  `1_H∉ker W3`. Dimension **436**; complement non-product dimension
  **102024−436=101588**.
- Product feasible directions from feasible paths `(p_H+t v)⊗(p_H+t w)` have
  positive first variation in tested cases; tensor additivity gives
  `Rφ(p⊗q)=Rφ(p)+Rφ(q)`.

## 2. Explicit non-product feasible direction

Take `K=span(1,2,3,1,2,3)` (direct sum of two n=3 lines hitting zero modes),
`H6=K^⊥` (dim5, size16807), `p_outer=uniform on H6`. Enumerating
`D6={0,±1}^6` (729 vectors) gives coset weight sums
`[12.6035613368 ×7]` and counts `[105,104,...,104]`; hence
`W6 p_outer = θ^{-6}·1` on all cosets (verified to 1e-16) ⇒ `p_outer∈P6`.
`z=p_outer−p0` is feasible for `t∈[0,1]` and non-product since support sizes
16807 vs 2401. `p_outer` is the natural nonproduct test point; no alpha<1
descent observed/expected for Rφ because of the +∞ barrier.

## 3. First variation / non-smoothness

At `H×H`, conditional collision sequence is concatenated:
`C=[.587847,1,1,.587847,1,1]`; levels `1,2,4,5` deterministic. Near `C=1`,
`φ(C)` is concave with `φ'(C)→−∞`; for `C=1−ε`,
`φ(1−ε)= (ε/2)(1+\ln(2/ε))+O(ε²\lnε)`. If `ε_i(t)=a_i t+O(t²)` with
`a_i>0`, then `d/dt φ(C_i)|_{0+}=+∞`. A feasible direction that keeps all four
deterministic levels deterministic to first order would be exceptional
(product-like within support); generic nonproduct outside mass gives `a_i>0`
and +∞ Rφ slope. Thus **no first-order negative Rφ direction**; Rφ not C² at
p0. For R2, `−ln(1−ε)=ε+O(ε²)` has finite slope; deterministic levels give
nonnegative `−C_i'(0)`; non-deterministic levels open.

## 4. What a proof would need / status

- Stratified tangent-cone analysis of `Rφ` at deterministic boundaries
  (`C_i=1`), exact rates `a_i(z)` for feasible directions.
- For `R2`: bound negative derivatives from non-deterministic levels (i=0,3)
  against positive deterministic-level terms; compute n6 R2 directional
  derivatives or prove sign directly.
- Full n6 Hessian not computed (117649 states, non-C² boundary); no finite
  Hessian at H×H. `H×H` remains best known Rφ/R2 point (Rφ=.304981326,
  R2=.162502422 by additivity). No counterexample; no uniform lower bound;
  no finite-only Θ(C7) claim.

## 5. Files

- [scripts/01_n6_structure.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase17/pod_s_spectral/w4_n6_tangent_theory/scripts/01_n6_structure.py>)
- [outputs/01_n6_structure.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase17/pod_s_spectral/w4_n6_tangent_theory/outputs/01_n6_structure.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase17/pod_s_spectral/w4_n6_tangent_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
