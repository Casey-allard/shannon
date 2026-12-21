# qd-p2-w02 — Riemannian L-BFGS on corrected site-dependent Gc seeds

**Agent:** `qd-p2-w02` (Pod 2, `pod2_quantum_lower`)  
**Assignment:** Riemannian L-BFGS on corrected site-dependent Gc PSD-factor manifold  
**Verdict:** Numerical near-candidates only. **No m=11 witness, no residual < 1e-12,
no `povm_code` manifest, no exact Q(zeta7) lift.** `alpha*(C7^2)` remains in `{10,11}`.
All writes are under this agent directory (`runs/round1/pod2_quantum_lower/agents/qd-p2-w02/`).

## 1. Headline numeric table (independently verified with PRIOR/common/c7sq.py)

All entries below were re-verified with the read-only shared verifier
`verify_ensemble(rho, betas)` (`outputs/best_audit.json`). None passes the
`< 1e-12` threshold. `min eig beta` values of order `-1e-19` are floating-point
zero (PSD up to roundoff); `sum_residual` is the equal-message-sum residual.

| d | r | seed Gc cross | init cleaned residual | **best residual_metric** | F_engine | grad_norm (manifold) | min eig beta | min eig rho | sum residual | uniform floor (same r) | classification |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 16 | 3.263580e-5 | 3.263580e-5 | **6.507705e-6** | 1.027205e-6 | 7.41e-14 | +1.275510e-3 | 6.250000e-2 | 3.05e-16 | 6.507705e-6 | **TRIVIAL UNIFORM-FLOOR ARTIFACT** (`rho=I/16`, `beta=I/784`) |
| 5 | 25 | 1.676129e-5 | 1.675363e-5 | **3.933557e-6** | 3.183905e-7 | 2.30e-8 | -5.01e-19 | 3.422022e-2 | 2.08e-16 | 3.331945e-6 | weakly non-uniform, **not** a local minimum (uniform is descent) |
| 6 | 36 | 1.174309e-5 | 1.173803e-5 | **2.277418e-6** | 1.069039e-7 | 3.31e-9 | -6.57e-19 | 1.957545e-2 | 1.63e-16 | 1.928209e-6 | weakly non-uniform, **not** a local minimum (uniform is descent) |
| 7 | 49 | 7.136095e-6 | 7.133205e-6 | **1.638785e-6** | 4.597173e-8 | 1.87e-8 | -8.13e-19 | 9.788186e-3 | 9.71e-17 | 1.214266e-6 | weakly non-uniform, **not** a local minimum (uniform is descent) |

- `best_residual` overall: **1.638784746466563e-6** (d=7, r=49).
- Best among the original d=4,5,6 assignment: **2.277417942812983e-6** (d=6, r=36).
- Uniform floor formula: for `beta_i^u = I/(49r)`, `rho = I/r`, every confusable
  product is `I/(49r)^2`, so Frobenius residual is
  `sqrt(r)/(49r)^2 = 1/(2401 r^(3/2))` (r=16: 6.507705e-6, r=25: 3.331945e-6,
  r=36: 1.928209e-6, r=49: 1.214266e-6). This is a nonzero product family; large r
  can make the number small but never zero, so it is **not** an exact code/witness.

## 2. Corrected Gc reconstruction (independent)

Concrete formula used (matches lead clarification and PRIOR W07 `gns_r16.py`):
`Gc(i,u) = D^{-1/2} E_r[newidx]^T L0 E_r[newidx] D^{-1/2}`, where `M2`,`L0` are the
full 540x540 degree-3 SCS p=0.0005 moment/localizing matrices, `E_r` = top-r
eigenvectors of M2, `D` = diag(top-r eigenvalues), and `newidx` is the
`S_11 x Aut(C7^2)` site permutation. Both `E_r` factors are permuted; `L0` stays
fixed (the old W08 formula `E[newidx]^T (L0 E)[newidx]` collapses to a constant
operator and was **not** used).

- d=4 r=16 independent reconstruction matches prior W07 `G_direct` to `3.14e-18`
  (`outputs/seeds_audit.json`).
- Seeds saved in `outputs/seeds/gc_raw_d{4,5,6,7}.npz`, `gc_seed_d{4,5,6,7}.npz`.

## 3. Manifold parameterization and optimizer

For each message i=0..10, let `V_i` be a `(49r x r)` co-isometry (`V_i^* V_i = I_r`)
with 49 blocks `V_i^u` (r x r). Let `L` be complex r x r with `||L||_F=1`. Set

    C_i^u = V_i^{u*} V_i^u >= 0,   sum_u C_i^u = I_r
    beta_i^u = L C_i^u L^dag >= 0, sum_u beta_i^u = L L^dag = rho, Tr rho = 1.

So PSD and equal message sums hold **by construction** (numerically ~1e-16).
Manifold: `S(||L||_F=1) x St(49r,r)^11`. Objective:
`F = sum_{i<j} sum_{u,v: M[u,v]=1} ||beta_i^u beta_j^v||_F^2
= sum_{i<j} sum M_uv Tr((beta_i^u)^2 (beta_j^v)^2)` (products are non-Hermitian;
we only use `||XY||_F^2 = Tr(X^2 Y^2)` for Hermitian PSD X,Y; no symmetrization).

Analytic gradient in the ambient beta space:
`G_i^u = beta_i^u Q_i^u + Q_i^u beta_i^u`, `Q_i^u = sum_{j!=i} sum_v M_uv (beta_j^v)^2`;
chain rule gives `H_i^u = L^dag G_i^u L`, `G_L = 2 sum_{i,u} G_i^u L C_i^u`,
`G_{V_i^u} = 2 V_i^u H_i^u`, then orthogonal projection to tangent of sphere/Stiefel.
Optimizer: Riemannian L-BFGS (two-loop recursion, m=15-20) with orthogonal-projection
vector transport, polar retraction on each Stiefel factor, radial retraction on L,
and Armijo backtracking. Finite-difference validation at d=4/r=16: predicted
directional derivative `1.819859e-8` vs FD `1.820e-8` at eps=1e-5
(`outputs/test_engine.json`).

## 4. Uniform artifact and uniform-direction audit (important)

`outputs/uniform_direction_analysis.json` tests all four saved candidates:

- **d=4 is the trivial full-rank uniform ensemble**: `rho=I/16` to `1.8e-10`,
  `beta_i^u = I/784` to max abs `1.18e-10`, residual `6.507705288e-6` equals
  the exact uniform floor `1/(2401*16^(3/2)) = 6.507705123e-6`. It is **not** a
  genuine non-uniform candidate or code.
- **d=5,6,7 are weakly non-uniform arrays** (max deviation from `rho/49`:
  Fro `1.459e-3`, `1.096e-3`, `1.267e-3`; max abs `3.509e-4`, `2.325e-4`,
  `3.069e-4`; rho eigen spread `8.224e-3`, `9.732e-3`, `1.237e-2`).
- **They are not genuine local minima / are drifting toward the uniform floor.**
  Along the exact feasible straight segment
  `beta(t)=(1-t)beta+t I/(49r)`, `rho(t)=(1-t)rho+t I/r`, `F(t)` decreases
  monotonically to the uniform value, and the analytic ambient derivative at t=0 is
  negative: `dF/dt = -1.040e-7` (d5), `-3.578e-8` (d6), `-2.114e-8` (d7).
  From init to best, `uniform_dev` and `rho` eigen spread both decrease for every d:
  - d5: `uniform_dev_F 4.562e-3 -> 1.459e-3`, `rho spread 3.341e-2 -> 8.224e-3`
  - d6: `uniform_dev_F 4.753e-3 -> 1.096e-3`, `rho spread 2.319e-2 -> 9.732e-3`
  - d7: `uniform_dev_F 3.681e-3 -> 1.267e-3`, `rho spread 1.694e-2 -> 1.237e-2`
  So the observed floor is the uniform floor scale, not evidence for a distinct
  non-uniform zero-error solution. Ambient beta-space gradient norms are still
  `1.29e-5` (d5), `5.19e-6` (d6), `2.56e-6` (d7); parameterization metric
  gradients are small (`2.3e-8`, `3.3e-9`, `1.9e-8`), i.e. the factor
  parameterization is ill-conditioned and L-BFGS was slowly drifting along the
  uniform direction. No `<1e-12` exact zero was found or approached.

## 5. Scripts and captured outputs

Scripts (`scripts/`):
- `common_paths.py` — paths/loaders (writes only under this agent dir); imports read-only `PRIOR/common/c7sq.py`.
- `reconstruct_gc.py` — independent corrected Gc d=4,5,6 reconstruction + seed audit.
- `extract_gc_d7.py` — corrected Gc d=7/r=49 extraction + seed audit.
- `engine.py`, `polish_ref.py` — manifold parameterization, analytic gradient, retractions, diagnostics.
- `test_engine.py` — feasibility initialization + finite-difference gradient test.
- `build_init_states.py`, `build_init_d7.py` — clean Gc seeds into feasible manifold initial states.
- `run_rlbfgs.py` — original d=4 run driver; `run_rlbfgs_cp.py` — checkpoint-every-accepted-improvement driver used for d5,d6,d7.
- `audit_best.py` — independent `verify_ensemble` audit of all best arrays.
- `analyze_uniform_direction.py` — uniform-floor and uniform-direction analysis.
- `finalize.py` — generates `outputs/summary.json`, `outputs/MANIFEST.json`, `submission.json`.

Key outputs (`outputs/`):
- `best/rlbfgs_d{4,5,6}_best.npz`, `best/rlbfgs_d7_r49_best.npz` — state/arrays with `rho`, `betas`, `L`, `Vs`; `*_best_arrays.npz` hold only `rho`,`betas`.
- `best_audit.json` + `best_audit.log` — independent verifier metrics, PSD/eigenvalues, residual distributions, SHA-256 hashes, nonuniformity flags.
- `seeds_audit.json`, `seeds_audit_d7.json`; `seeds/gc_raw_d*.npz`, `seeds/gc_seed_d*.npz`.
- `init_states.json`, `init_state_d7.json`; `init/gc_state_d*.npz`.
- `runs/rlbfgs_d4.json`, `rlbfgs_d5.json`, `rlbfgs_d6.json`, `rlbfgs_d7_r49.json` — full per-iteration F, residual metric (every mc_every iters), gradient norms, alpha, line-search trials, timings.
- `rlbfgs_d4.log`, `rlbfgs_d5_resume.log`, `rlbfgs_d6_resume.log`, `rlbfgs_d7_r49.log` — captured stdout (earlier interrupted-pass logs also retained: `rlbfgs_d5.log`, `rlbfgs_d6.log`).
- `uniform_direction_analysis.json/log`, `summary.json`, `MANIFEST.json` (all file SHA-256s).
- `checkpoints/rlbfgs_d{5,6,7_r49}_latest_state.npz` — latest accepted checkpoint states (best arrays save separately on every improvement in best_mc).

## 6. Reproduction (CPU only)

Run from `scripts/` with `CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`:

    python -B -W error reconstruct_gc.py
    python -B -W error extract_gc_d7.py
    python -B -W error build_init_states.py
    python -B -W error build_init_d7.py 12
    python -B -W error run_rlbfgs.py --d 4 --maxiter 500 --m 20 --mc_every 5 --tag rlbfgs_d4
    python -B -W error run_rlbfgs_cp.py --d 5 --maxiter 160 --m 20 --mc_every 10 --tag rlbfgs_d5
    python -B -W error run_rlbfgs_cp.py --d 6 --maxiter 140 --m 20 --mc_every 10 --tag rlbfgs_d6
    python -B -W error run_rlbfgs_cp.py --d 7 --maxiter 70 --m 15 --mc_every 10 --tag rlbfgs_d7_r49
    python -B -W error audit_best.py
    python -B -W error analyze_uniform_direction.py
    python -B -W error finalize.py

## 7. Honesty / no-claim statement

- **No `<1e-12` survivor; no m=11 `povm_code` manifest; no Q(zeta7) or rational
  exact lift.** All saved arrays are numerical near-candidates/controls only.
- **d=4 is a uniform-floor artifact, not a non-uniform candidate.**
- **d=5,6,7 are weakly non-uniform but not local minima; the uniform ensemble is
  a descent direction and their deviations from uniform decrease.** The observed
  residual scale is the trivial uniform floor, far above 1e-12, not an exact
  zero-error ensemble.
- Protected paths/prior campaign untouched; no git, no installs, no `__pycache__`.
