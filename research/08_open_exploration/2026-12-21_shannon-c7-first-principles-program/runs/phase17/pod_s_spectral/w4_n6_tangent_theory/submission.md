# Submission — c7-pod-s/c7-s-w4, Phase 17 (task-121)

**Scope:** `runs/phase17/pod_s_spectral/w4_n6_tangent_theory/` only. Prior dirs read-only.

## Results

- **n=6 face/tangent at p0=H×H:** N=7^6=117649, rank W^⊗6=5^6=15625, affine/tangent dim102024, support2401, outside115248, tangent cone `{z∈kerW6: z_out≥0}`; H×H vertex (W restricted support invertible). Product tangent `{v⊗pH+pH⊗w}` dim436; nonproduct complement dim101588.
- **Explicit nonproduct feasible direction:** `p_outer=uniform on H6=ker(1,2,3,1,2,3)` (support16807). Enumerated D6 (729): coset weight sums all 12.6035613368, counts [105,104×6]; verified `W6 p_outer=θ^-6=0.0007498995262` on all cosets ⇒ p_outer∈P6. `z=p_outer−p0` feasible/nonproduct.
- **Rφ first variation +∞ along generic nonproduct feasible directions.** At H×H C-sequence [.587847,1,1,.587847,1,1]; deterministic levels1,2,4,5. If `1−C_i=a_i t+O(t²)` with a_i>0, `φ(1−ε)≈(ε/2)(1+ln(2/ε))`, right derivative `+(a_i/2)ln(1/t)→+∞`. Rφ not differentiable at H×H; no finite Hessian; no descending first-order direction. Product uniform-ray slopes ~19.616 Rφ/5.122 R2 (2× Phase16 n3 slopes), positive.
- **R2:** deterministic-level terms `d/dt[−lnC_i]=−C_i'(0)≥0`; non-deterministic levels0,3 may have either sign. n6 R2 slope along p_outer−p0 not computed (would require sparse 117649-state eval); open. No negative direction found.
- **Status:** H×H remains best known Rφ/R2 point (Rφ=.304981326, R2=.162502422 via additivity). Proof needs stratified tangent-cone rates for Rφ and sign bound for R2 non-deterministic levels. No counterexample; no uniform lower bound; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_n6_structure.py`; `outputs/01_n6_structure.json`.
