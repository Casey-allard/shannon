# Submission — c7-pod-s/c7-s-w4, Phase 16 (task-118)

**Scope:** `runs/phase16/pod_s_spectral/w4_theory_deriv/` only. Prior dirs read-only.

## Results

- **Exact evaluator reproduced:** n=3 u1, H uniform on {x0+2x1+3x2=0}: `Eφ=.602527710` (only i=0; i=1,2 C=1 deterministic), `E[-lnC]=.531288258`, `EH=.744071682`, `Ea=.764247963`, target `.450037047`, **Rφ=.152490663, R2=.081251211**. Uniform: Rφ=2.219798673,R2=2.110798232,target .929309179. Matches Phase14/15.
- **H is boundary vertex, not interior:** face affine dim218, tangent space ker W^⊗3 dim218; feasible tangent cone at H is `{z∈kerW: z_x≥0 outside H}`. At H C1=.587847, C2=C3=1. φ(C) is not C² at C=1 (φ(1−ε)≈ε|logε|, derivative diverges), so no ordinary Hessian at H; high curvature singular.
- **Feasible uniform ray increases:** p_t=(1−t)H+t·uniform. t=.001: Rφ=.160325,R2=.083812; t=.01: .211106,.106894; t=1:2.219799,2.110798. One-sided slopes at0 approx9.808 and2.561 positive. No feasible decreasing direction found; H remains best known min.
- **Interior-mixture Hessian (not H):** at pδ=.99H+.01uniform (Rφ=.211106>H, R2=.106894>H), 25 H-translation symmetry blocks summing218, central differences h=2e-4, 3897 evals: all 218 Rφ eigenvalues negative (min −54638.9,max −3261.3); R2 217 negative,1 positive +98.61 (min −54619.8). Interpreted as strong nonconvexity / boundary-singularity from C_i→1 at an interior point not near minimizer, **not** counterexample and **not** Hessian at H. No convexity proof.
- **H×H:** Rφ/R2 additive on products; H×H Rφ=.304981326=2*.152490663; no n6 Hessian computed.
- No uniform lower bound Rφ/R2/Λ proved; no counterexample. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_core_R.py`, `scripts/02_tangent_hessian.py`; `outputs/01_core_values.json`, `outputs/02_tangent_hessian.json`.
