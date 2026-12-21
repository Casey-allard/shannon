# qd-p2-w08 — d=7 Z7²/Weyl–Heisenberg-covariant general PSD beta & block-frame ensembles

**Final status:** exact structural no-go for fully site-translation-covariant general-PSD
m=11 at d=7 (m≤7); covariant SDP relaxation completed for full covariance s=1..3 and
one cyclic-Z7 case (relaxation is feasible/loose); prior r=7 numeric candidates
re-audited with the pinned verifier (best residual 3.0597028225856407e-3, no residual
<1e-12). **No m=11 code, no witness, no manifest; α*(C7⊠²) remains in {10,11}.**

Parent: `qd-pod2` (Pod 2 quantum lower). Assignment: d=7 Z7²-covariant general PSD beta /
block-frame ensembles (rank > 1 per site), Weyl clock-shift operators, fully
covariant / rho=I/7 / twisted character-sector forms, cvxpy CLARABEL SDP feasibility for
covariant variables, nonconvex refinement, block-frame rank s=2..7. No subagents spawned;
all writes only under this agent directory.

## 1. Exact structural no-go (full site-translation covariance, GENERAL PSD B_i)

Take V=Z7² and the 7×7 Weyl displacement operators `D_u = X^{u1} Z^{u2}`
(`X|k>=|k+1>`, `Z=diag(ω^k)`, `ω=e^{2πi/7}`). Under full site-translation covariance
`β_i^{u+t} = D_t β_i^u D_t^*` (regular action on V), every message satisfies
`β_i^u = D_u B_i D_u^*` with `B_i = β_i^0` PSD.

- The same-site cross condition `β_i^u β_j^u = 0` for all `i≠j` (u=v is a confusable
  pair because M has closed neighbourhood) gives `B_i B_j = 0` (conjugate by `D_u^*`).
  For PSD matrices this means the ranges of the nonzero `B_i` are pairwise orthogonal
  subspaces of C^7.
- Twirl: `∑_u D_u B_i D_u^* = 7 Tr(B_i) I_7 = ρ`; since `Tr ρ = 1`, `Tr(B_i) = 1/49`
  and **ρ = I/7**. Every nonzero `B_i` has rank ≥ 1, so `∑_i rank(B_i) ≤ 7`, hence
  **m ≤ 7** (at most 7 nonzero messages) and **m=11 is impossible**.
- This is for **general PSD B_i, any rank per site** (not only rank-one frames);
  it strictly strengthens prior W06 lemma L2 (`m≤r` for rank-one frames).
- Checked numerically: twirl identity on random PSD (max error 1.478e-12);
  PSD orthogonal-range product max 2.81e-16. Weyl identities verified to ≤4.1e-15
  (unitarity 3.997e-15, Weyl relation 4.104e-15, conjugation 6.505e-15,
  orthogonality 1.421e-14, M7 basis expansion 4.584e-15, twirl 3.908e-14).
- Twisted scalar-character covariance `β^{u+t}=χ(t)D_tβ^uD_t^*` is impossible for PSD
  on odd-order Z7²: conjugation preserves the spectrum, so positivity/Hermiticity
  forces `χ(t)` real positive, hence `χ(t)=1`. All nontrivial Z7² characters take
  nonreal values (checked).
- Adjoint Weyl character sectors: `M_7 = span{D_u}` decomposes into 49 1D characters
  of conjugation by the Weyl group; every nontrivial `D_u` is non-Hermitian
  (Hermitian defect >1e-6), so only the trivial scalar sector `cI` is PSD. A single
  nontrivial sector cannot host nonzero PSD effects.
- Orbit span note: `span{D_w v : w∈S={-1,0,1}²}` is full C^7 for all 200 random unit
  vectors; it is only dim 3 for coordinate-basis vectors and dim 5 for XZ
  eigenstates (S is the 9 confusable shifts, not all 49 displacements), so full
  covariance itself is not vacuous for small m. The m≤7 cap still excludes m=11.
- Full-covariant message-dependent unitary implementations are also covered: at the
  common origin site u=0 the seeds B_i themselves satisfy B_i B_j=0, so m≤d=7 again.

## 2. Covariant SDP relaxations (cvxpy + CLARABEL)

The constraints `Y_i^* D_w Y_j = 0` (`w∈S`) and normalization are linear in the
outer-product matrix `X = vec(Y) vec(Y)^*` (rank 1). Relaxing `X ⪰ 0` gives a convex
SDP. The problem is invariant under message permutations S_m (convex), so WLOG in the
relaxation `X_ij=X_o (i≠j), X_ii=X_d` with `P=X_d-X_o ⪰ 0`, `Q=X_d+(m-1)X_o ⪰ 0`
(local dimension 7s for full covariance, 49s for cyclic Z7 covariance).
Scripts: `scripts/s02_covariant_sdp.py`, `scripts/s02b_cyclic_sdp.py`.
Outputs: `outputs/s02_sdp_results.json`, `outputs/s02b_cyclic_sdp.json`, logs.

Completed runs (all `optimal`):

| family | m | s | direction | rho | blocks | eq | status | min eig P | min eig Q | max eq res | time |
|---|---:|---:|---|---|---|---:|---|---:|---:|---:|---:|
| full site-transl. | 2 | 1 | — | I/7 | 14,14 | 50 | optimal | 2.915e-3 | 2.915e-3 | 2.1e-15 | 1.36s |
| full site-transl. | 3 | 1 | — | I/7 | 14,14 | 50 | optimal | 2.915e-3 | 2.915e-3 | 3.2e-14 | 1.33s |
| full site-transl. | 7 | 1 | — | I/7 | 14,14 | 50 | optimal | 2.915e-3 | 2.915e-3 | 1.3e-18 | 1.26s |
| full site-transl. | 8 | 1 | — | I/7 | 14,14 | 50 | optimal | 2.915e-3 | 2.915e-3 | 2.8e-17 | 1.36s |
| full site-transl. | 11 | 1 | — | I/7 | 14,14 | 50 | optimal | 2.915e-3 | 2.915e-3 | 1.0e-13 | 1.68s |
| full site-transl. | 11 | 2 | — | I/7 | 28,28 | 110 | optimal | 1.458e-3 | 1.458e-3 | 1.0e-14 | 6.73s |
| full site-transl. | 11 | 3 | — | I/7 | 42,42 | 180 | optimal | 9.718e-4 | 9.718e-4 | 1.5e-18 | 15.93s |
| cyclic Z7 (t=(1,0)) | 11 | 1 | (1,0) | I/7 | 49,49 | 70 | optimal | 2.915e-3 | 2.915e-3 | 2.9e-15 | 174.16s |

**Honest interpretation:** the rank-1-dropped relaxation is **loose**: it is optimal
(feasible) even at m=11 for full covariance, where the exact rank-count proof above
excludes the actual general-PSD ensemble. Feasibility of the SDP relaxation is NOT an
ensemble/witness and does not contradict the no-go; no rank-1 extraction was obtained.
The exact rank-count proof is the certificate for full covariance. For cyclic Z7,
`t=(1,0), s=1, rho=I/7` is likewise only a feasible relaxation (no actual rank-one
ensemble extracted, no exact m=11 conclusion). Remaining cyclic runs
(t=(1,2),(0,1),(1,1), free_diag, s≥2) and full-cov s=7 were stopped at wrap-up; their
absence is not a negative result. `cyclic_triple_count=63` (7 orbits × 9 confusable
shifts). No nonconvex cyclic factor refinement or block-frame s=2..7 optimization run
completed before wrap-up; see prior-candidate re-audit below.

## 3. Prior r=7 (d=7) numeric candidates re-audited (pinned verifier)

`scripts/s03_prior_r7_survey.py` re-ran the pinned
`PRIOR/common/c7sq.verify_ensemble` (independent metric =
`max(sum_residual, cross_product_fro_max)`) on read-only prior r=7 candidates.
Output: `outputs/prior_r7_residuals.json`. **0 / 15 below 1e-12.**

| candidate | residual_metric | sum_res | cross_max |
|---|---:|---:|---:|
| lq-p4l-w01/r07_best (rank-one frame W) | **3.0597028225856407e-3** | ~3.6e-16 | 3.0597e-3 |
| lq-p4l-w11 blockframe_r7_K4_warm | 3.5523417677486148e-3 | ~3.1e-16 | 3.5523e-3 |
| lq-p4l-w11 blockframe_r7_K7_warm | 3.6369795761579805e-3 | ~4.4e-16 | 3.6370e-3 |
| lq-p4l-w11 blockframe_r7_K1_warm | 4.026977543795418e-3 | ~3.1e-16 | 4.0270e-3 |
| lq-p4l-w11 blockframe_r7_K1_random | 8.75631083199705e-3 | ~3.3e-16 | 8.7563e-3 |
| lq-p4l-w11 blockframe_r7_K4_random | 1.0412642453846252e-2 | ~4.2e-16 | 1.0413e-2 |
| lq-p4l-w11 blockframe_r7_K7_random | 1.1051456322290274e-2 | ~3.6e-16 | 1.1051e-2 |
| lq-p4l-w06 hcov r7 (8 directions) | 13.07 .. 29.77 | — | unnormalized trace-49 rho |

Best r=7 residual: **0.0030597028225856407** (prior `lq-p4l-w01` frame). These are
prior numerical near-candidates only, NOT codes/certificates; `min eig beta ≈ -3e-17`
numerical-zero, `min eig rho ≈ 0.14268`. W11 K4/K7 are general block-frame candidates
(K=4,7), re-verified here; no new optimization improved them.

## 4. Files

- Scripts: `scripts/w08_lib.py`, `scripts/s01_weyl_structure.py`,
  `scripts/s02_covariant_sdp.py`, `scripts/s02b_cyclic_sdp.py`,
  `scripts/s03_prior_r7_survey.py`, `scripts/s04_summarize.py`.
- Outputs: `outputs/weyl_checks.json`, `outputs/s01_structural.json`,
  `outputs/weyl_D7.npz` (49,7,7 complex128 Weyl operators),
  `outputs/s02_sdp_results.json`, `outputs/s02b_cyclic_sdp.json`,
  `outputs/prior_r7_residuals.json`, `outputs/summary.json` (aggregate + file hashes),
  `outputs/logs/{s02_sdp.log,s02b_cyclic_sdp.log,s03_prior_r7.log}`.
- `submission.json`; this `README.md`.

## 5. Reproduction (mandated environment)

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s01_weyl_structure.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s03_prior_r7_survey.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s02_covariant_sdp.py     # full-cov rows in s02_sdp_results.json; heavy
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s02b_cyclic_sdp.py       # slow (~174s per cyclic solve)
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s04_summarize.py
```

## 6. Honesty / status

- **Proved (exact argument + finite checks):** fully site-translation-covariant general
  PSD ensemble at d=7 has m≤7, rho=I/7, pairwise-orthogonal B_i supports.
- **Numerical only:** SDP relaxation statuses, prior r=7 residuals.
- **Not achieved:** no m=11 POVM code, no residual <1e-12, no exact cyclotomic lift
  attempted, no nonconvex cyclic/block-frame s=2..7 optimization completed.
- `alpha*(C7⊠²) ∈ {10,11}` unchanged; no corridor movement, no witness manifest.
