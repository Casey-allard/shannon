# qd-p2-w03 — L-BFGS / trust-constr high-precision polish of the corrected GNS `Gc` seeds and the d=6 lead

**Agent:** `qd-p2-w03` (Pod 2, `pod2_quantum_lower`, Round 1)
**Assignment:** high-precision polish of the corrected site-dependent GNS `Gc` seeds
(`d=4,5,6`, `r=16,25,36`) and the prior `polished_d6` lead (`r=36`); factor /
exact-sum parameterisation; L-BFGS-B with analytic gradients (finite-difference
checked), plus SLSQP/trust-constr checks, alternating/IRLS variants, multi-start
and residual-floor characterisation.
**Status:** numerical only — **no residual `< 1e-12`, no m=11 code, no
`povm_code` manifest**, `alpha*(C7⊠2) in {10,11}` unchanged.

All writes are confined to this agent directory. Every Python invocation used
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No installs, no git, no `__pycache__`, no subagents. Prior campaign tree was read
only.

---

## 1. Headline

1. **`Gc` reconstruction** (`d=4,5,6`, top-`r` eigenvectors/eigenvalues of the
   prior M2, `Gc(i,u)=D^{-1/2}(E[newidx]^T L0 E[newidx])D^{-1/2}` per W07) is
   reproduced exactly: `r=16` matches the lead's saved `gns_r16_correct` arrays
   to **0.0** max abs difference (W07 `G_direct` to 7e-18). Raw normalised
   residuals: `3.263580081074e-5` (d4), `1.676129152282e-5` (d5),
   `1.174309159775e-5` (d6). The d5/d6 raw `Gc` blocks have small negative
   eigenvalues (`-2.763e-6`, `-1.925e-6`), and d6 has a small truncation-induced
   sum mismatch (`5.127e-10`); after Dykstra PSD/equal-sum repair the seeds are
   PSD with sum residual `<=1e-16`.

2. **L-BFGS-B in an exact-sum PSD POVM parameterisation** (analytic gradients,
   FD-verified) drives the nonuniform `Gc` seeds **toward the trivial uniform
   ensemble `beta_i^u = rho/49`**. `d=4` converged to `rho = I_16/16` exactly:
   `cross_product_fro_max = 6.5077052460e-6`, `F = 1.0272047308e-6`, equal to
   the exact uniform floor `1/(16^{3/2}*2401) = 6.5077051229e-6` (F/floor =
   `1.000000000000005`). `d=5` and `d=6` are monotonically descending on the
   same uniform-family trajectory (final verified cross `3.7327529113e-6` and
   `2.1244076850e-6`, still above their full-rank uniform floors `3.331945e-6`
   and `1.928209e-6`, F/floor `1.0865` and `1.0662`, slow tail at iteration
   caps).

3. **The prior W06/lead `polished_d4/d5/d6` and `gns_norm_d4/d5/d6` are the
   trivial uniform artefact `beta_i^u = rho/49`** (independent verification:
   max abs deviation `4.4e-14`, `5.7e-16`, `3.5e-17` for polished d4/d5/d6;
   `<=5e-18` for `gns_norm`). Their residual equals `||rho^2||_F/2401` to
   <=1e-13 relative and matches the rank-`rho` uniform floor; they are **not**
   nontrivial codes. Running L-BFGS-B from the regularised `polished_d6` only
   moves it to the rank-33 uniform floor `2.1970347700e-6` (= uniform rho with
   33 eigenvalues `1/33` and 3 regularisation-floor eigenvalues `~2.45e-11`),
   still a trivial uniform state.

4. **Residual floor characterisation.** The uniform family
   `beta_i^u = rho/49` is exactly feasible for any PSD trace-1 `rho` and has
   `beta_i^u beta_j^v = rho^2/2401`; its residual is `||rho^2||_F/2401`,
   minimised at `rho = I_r/r` giving the exact floor
   `1/(r^{3/2}*2401)` (F = `24255/(r^3*2401^2)`). It is never a code (exact
   rational certificate in `outputs/reports/s09_summary_exact.json`). For
   `r=16,25,36` the floors are `6.507705e-6`, `3.331945e-6`, `1.928209e-6`.
   No tested method beat this floor: max-focused IRLS stalled at `9.04e-6` for
   r=16; perturbed multi-starts around the uniform point returned to the floor;
   SLSQP and trust-constr on a 24-dim random feasible subspace returned
   `F/floor = 1+1.2e-8` and `1+7e-16`; random second variations at uniform were
   positive. These are local numerical statements; no global minimality of the
   uniform floor is claimed.

5. **No witness.** All residuals are ~6 orders of magnitude above `1e-12`.
   No exact lift to `Q(zeta7)` was attempted because no candidate passed the
   `<1e-12` numerical witness threshold. No `povm_code` manifest was created.
   Saved arrays are numerical near-candidates (`witness:false` manifests from
   `c7sq.save_candidate`).

---

## 2. Final residual table

All final values are from independent `common/c7sq.py::verify_ensemble` on the
saved arrays (`outputs/arrays/*.npz`); `F = sum_{i<j} sum_{conf} ||beta_i^u beta_j^v||_F^2`.

| candidate / stage | r | cross_product_fro_max | sum_residual | min eig beta | min eig rho | F | `<1e-12` |
|---|---:|---:|---:|---:|---:|---:|:---:|
| Gc d4 raw normalised | 16 | 3.263580081074e-05 | 5.55e-17 | +2.581e-06 | +1.881e-02 | 3.607457e-06 | no |
| Gc d5 raw normalised | 25 | 1.676129152282e-05 | 4.16e-17 | -2.763e-06 | +1.197e-02 | 1.165329e-06 | no |
| Gc d6 raw normalised | 36 | 1.174309159775e-05 | 5.13e-10 | -1.925e-06 | +8.313e-03 | 3.890850e-07 | no |
| Gc d4 repaired seed | 16 | 3.263580e-05 | 1.8e-16 | PSD (>=0) | +1.9e-02 | 3.607457e-06 | no |
| Gc d5 repaired seed | 25 | 1.675563e-05 | 1.0e-16 | PSD (>=0) | +1.2e-02 | 1.164379e-06 | no |
| Gc d6 repaired seed | 36 | 1.173847e-05 | 6.9e-17 | PSD (>=0) | +8.3e-03 | 3.887352e-07 | no |
| **L-BFGS-B Gc d4** (`lbfgs_gc_d4_lbfgs`) | 16 | **6.5077052460e-06** | 2.71e-16 | +1.276e-03 | +6.25e-02 | 1.0272047308e-06 | no |
| **L-BFGS-B Gc d5** (`lbfgs_gc_d5_cont`) | 25 | **3.7327529113e-06** | 1.80e-16 | -1.08e-19 | +2.95e-02 | 2.9257441399e-07 | no |
| **L-BFGS-B Gc d6** (`lbfgs_gc_d6_cont`) | 36 | **2.1244076850e-06** | 1.21e-16 | +8.0e-19 | +2.03e-02 | 9.6148640783e-08 | no |
| prior `polished_d6` (W06) | 36 | 2.5093447466e-06 | 2.78e-17 | -8.19e-19 | +3.47e-17 | 1.5272915220e-07 | no |
| **L-BFGS-B prior polished_d6** (`lbfgs_polished_d6_lbfgs`) | 36 | **2.1970347700e-06** | 5.2e-17 | +5.0e-13 | +2.45e-11 | 1.1707795799e-07 | no |

Intermediate verified checkpoints (before continuation, also saved):

| candidate | r | cross | F | note |
|---|---:|---:|---:|---|
| `lbfgs_gc_d5_resume` (it 300) | 25 | 3.8101471851e-06 | 2.9492176623e-07 | checkpoint audited by `s06` |
| `lbfgs_gc_d6_resume` (it 160) | 36 | 2.1343460387e-06 | 9.7192384774e-08 | checkpoint audited by `s06` |

Exact uniform floors (`rho=I_r/r`, `beta_i^u=I_r/(49r)`):

| r | cross floor `1/(r^{3/2}*2401)` | F floor `24255/(r^3*2401^2)` |
|---:|---:|---:|
| 15 (rank of prior polished_d4) | 7.1692042134e-06 | — (matches polished_d4 7.1692042134e-6) |
| 16 | 6.5077051228654727e-06 | 1.0272047308094416e-06 |
| 23 (rank of prior polished_d5) | 3.7758617615e-06 | — |
| 25 | 3.3319450229071220e-06 | 2.6927555695331027e-07 |
| 33 (rank of prior/lb polished_d6) | 2.1970347703e-06 | — (matches L-BFGS polished_d6 2.1970347700e-6) |
| 36 | 1.9282089252934734e-06 | 9.0179839193147140e-08 |
| 49 | 1.2142656789e-06 | — |
| 64 | 8.1346314036e-07 | — (trivial uniform r=64 is already <1e-6) |

Exact 60-digit uniform-floor values are in
`outputs/reports/s09_summary_exact.json` (`exact_uniform` and `uniform_floors`).
The r=16,25,36 intervals were checked with `fractions.Fraction`: exact PSD
positive diagonal, exact `sum_u beta = rho`, exact trace 1, and exact nonzero
cross product diagonal `1/(2401 r^2) > 0` (so the uniform family can never be a
code).

---

## 3. Inputs and provenance

| item | path (read-only) | sha256 (recorded in `s02` report) |
|---|---|---|
| pseudo-moment | `PRIOR/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json` | `d6e...` see `outputs/reports/s02_reconstruct_baseline.json` |
| moment builders | `research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py` | see s02 |
| shared verifier | `PRIOR/runs/round2/pod4_lower_round2/common/c7sq.py` | see s02 |
| W06 arrays | `PRIOR/runs/round2/pod4_lower_round2/agents/lq-p4l-w06/outputs/arrays/polished_d{4,5,6}.npz`, `gns_norm_d{4,5,6}.npz` | see s02 |
| W07/lead Gc r16 | `.../lq-p4l-w07/outputs/gns_r16.npz`, `.../lq-pod4-lower/outputs/gns_r16_correct/...` | compared in s02 |

`PRIOR` = `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2`;
the pseudo-moment is under the prior round-1 tree. The full input hashes are in
`outputs/reports/s02_reconstruct_baseline.json`.

### Gc reconstruction details

Following the lead clarification and W07 `gns_r16.py`:
`Gc(i,u) = D^{-1/2} (E[newidx]^T L0 E[newidx]) D^{-1/2}`, with `D=diag(top-r
eigenvalues of M2)`, `E = top-r eigenvectors of the 540x540 prior M2`, and the
permutation `newidx` built from the message permutation + torus shift (as in
W06/W07). `Gc` is then symmetrised, `Hs=sum_u Gc`, `H0=(H_s[0]+H_s[0]^*)/2`,
`rho=H0/Tr(H0)`, `betas=Gc/Tr(H0)`. The d=6 raw extraction has
`max_i ||H_i-H_0|| = 5.33e-10` (symmetry breaking from truncating at r=36
inside a near-degenerate multiplet); d4/d5 are ~3e-17.

Conventions of `common/c7sq.py`: `VERT` 49 sites, `M[u,v]` closed-neighbourhood
confusability (441 ordered pairs incl. diagonal), `verify_ensemble` checks PSD,
`sum_u beta_i^u = rho`, `beta_i^u beta_j^v = 0` for `i!=j`, `M[u,v]=1`, and
`residual_metric=max(sum_residual, cross_product_fro_max)`.

---

## 4. Methods

### 4.1 Exact-sum PSD POVM parameterisation (`scripts/w03lib.py`)

For each message `i` and site `u`, let `L_i^u` be complex lower triangular with
real diagonal (`r^2` real parameters per block), `X_i^u = L_i^u (L_i^u)^H`,
`S_i = sum_u X_i^u`, `Y_i = S_i^{-1/2}`, and
`A_i^u = Y_i X_i^u Y_i` so `A_i^u >= 0` and `sum_u A_i^u = I_r` exactly.
With `lam = softmax([theta,0])` (`theta in R^{r-1}`), `D=diag(sqrt(lam))`,
`beta_i^u = D A_i^u D`, `rho = diag(lam)`. Then every iterate is exactly PSD
with `sum_u beta_i^u = rho`, `Tr rho=1` (**no POVM feasibility projection or
penalty needed**; sum residuals `~1e-16`). Parameter count `n = 11*49*r^2 +
(r-1)` (`r=16: 137999`, `r=25: 336874`, `r=36: 698579`).

Objective `F(beta) = sum_{i<j} sum_{(u,v):M[u,v]=1} ||beta_i^u beta_j^v||_F^2
= 0.5 sum_i sum_u Tr((beta_i^u)^2 Q_i^u)`,
`Q_i^u = sum_{j!=i} sum_v M[u,v] (beta_j^v)^2`,
gradient `G_i^u = beta_i^u Q_i^u + Q_i^u beta_i^u` (Hermitian). It is
backpropagated analytically through `beta = D A D`, the matrix inverse square
root `S^{-1/2}` (Fr\'echet derivative in the eigenbasis,
`K_ab=-1/(sqrt(w_a)sqrt(w_b)(sqrt(w_a)+sqrt(w_b)))`), the congruence
normalisation `A=YXY`, and softmax. Weighted variant
`F_W = sum_{i<j} sum_{u,v} W4[i,j,u,v] ||beta_i^u beta_j^v||_F^2` with gradient
`{beta_i^u, Q_i^u}`, `Q_i^u = sum_{j!=i}sum_v W4[i,j,u,v](beta_j^v)^2`, is used
for smooth-max IRLS.

**Finite-difference checks** (central differences):
- r=3 random parameter point, 5 random directions: relative errors
  `1.6e-7, 4.7e-9, 1.6e-7, 7.1e-9, 3.4e-8`; selected coordinates max rel err
  ~1.5e-7 (see `outputs/logs/s03_pack_gradcheck.log`).
- r=16 at the Gc d4 seed, 2 random directions (step `1e-6*||p||`):
  relative errors `1.77e-9`, `1.14e-8` (`s08_escape_tests.json`).
- weighted gradient at r=3 (lse weights): 4 random directions max relative
  error `1.0e-7`, and weighted objective matches `sum W*T` to machine zero
  (`s07_irls_lse_gc_d4.json`).

### 4.2 Seed preparation (`scripts/s04_prepare_seeds.py`)

Seeds are repaired to exact PSD + equal sums by Dykstra alternating projections
with `rho` fixed to the PSD-projected normalised `H0` (14 inner iterations for
Gc, 8 for polished), then strictly-regularised by `delta=1e-9`:
`rho'=(1-delta)rho + delta/r I`, `beta'=(1-delta)beta + delta/(r*49) I`, which
keeps exact sums/trace and makes `rho'>0` for the `softmax`/whitening
parameterisation without changing residuals above `~1e-14`. Packing into
`(L,theta)` involves rotation to the eigenbasis of `rho'`; the mixing unitary
`U` is saved in every seed/checkpoint/array (`seed_*.npz`, `lbfgs_*.npz`) so
the original convention is recoverable (`beta_orig = U beta_rot U^H`).
Pack reconstruction error: `3e-17` (Gc d4), `2.4e-7` (Gc d6, after tiny
eigenvalue clipping), `<=1e-17` (polished arrays). `rho_min` after
regularisation `1.9e-2`, `1.2e-2`, `8.3e-3` (Gc d4/d5/d6) and
`6.5e-11`, `4.0e-11`, `2.8e-11` (polished d4/d5/d6).

### 4.3 L-BFGS-B runs (`scripts/s05_lbfgs_polish.py`)

`scipy.optimize.minimize(method="L-BFGS-B", jac=True)` with analytic gradient,
`ftol=0.0`, `maxls=50`, `gtol=1e-16`, callback logging best actual residual and
checkpointing every 20 iterations. Runs:

| seed | config | iterations | time | result |
|---|---|---:|---:|---|
| Gc d4 | `maxcor=30`, maxiter 800 | 616 (status 0 converged) | 209.9 s | F 3.607e-6 -> 1.027205e-6, cross 6.507705e-6 = floor |
| Gc d5 | `maxcor=20`, 300 + continuation 260 | 560 | 529 + 308 s | F -> 2.925744e-7, cross 3.732753e-6 (floor 3.331945e-6) |
| Gc d6 | `maxcor=20`, 160 + continuation 160 | 320 | ~1100 s | F -> 9.614864e-8, cross 2.124408e-6 (floor 1.928209e-6) |
| prior polished_d6 | `maxcor=20`, maxiter 300 | 30 (status 0 converged) | 47.5 s | cross 2.509345e-6 -> 2.197035e-6 = rank-33 uniform floor |

The d5/d6 runs were interrupted by a harness restart after checkpointing; the
saved checkpoints were audited with `c7sq.verify_ensemble`
(`scripts/s06_finalize_checkpoint.py`: cross `3.810147e-6` d5, `2.134346e-6`
d6) and then continued with `--init-ckpt` to the final values above. Reports:
`s05_lbfgs_gc_d4_lbfgs.json`, `s05_lbfgs_gc_d5_cont.json`,
`s05_lbfgs_gc_d6_cont.json`, `s05_lbfgs_polished_d6_lbfgs.json`.

**Attractor check.** For d4 the final `rho` eigenvalues are `0.0625` to
`5e-10` and `max|beta-rho/49|=2.1e-10`; F equals the exact uniform-floor value
to relative `5e-15`. For d5/d6 the deviation from `rho/49`
(`||beta-rho/49||/||beta||`) decreases monotonically along the runs
(d5: 0.2266 -> 0.2165; d6: 0.2048 -> 0.1901) and `F/F_floor` decreases
(d5: 1.0952 -> 1.0865; d6: 1.0778 -> 1.0662), with `rho` eigenvalues moving
slowly toward `1/r` (e.g. d6 rho max abs deviation from `1/36` 0.00744 after
320 iterations). The slow tail is a local convergence-rate observation; it is
honest to say the final d5/d6 candidates are **near** the uniform family, still
above the full-rank uniform floor, not yet stationary at it.

### 4.4 Uniform artefact verification (`outputs/reports/uniform_identity_check.json`)

Independently checked for all six prior arrays:

| array | max abs `beta - rho/49` | rank rho (1e-9) | cross | `||rho^2||_F/2401` | rel diff |
|---|---:|---:|---:|---:|---:|
| `polished_d4` | 4.44e-14 | 15 | 7.1692042134e-6 | 7.1692042134e-6 | 4.8e-13 |
| `polished_d5` | 5.74e-16 | 23 | 4.0337180149e-6 | 4.0337180149e-6 | 3.1e-14 |
| `polished_d6` | 3.47e-17 | 33 | 2.5093447466e-6 | 2.5093447466e-6 | 1.1e-14 |
| `gns_norm_d4` | 4.99e-18 | — | — | — | — |
| `gns_norm_d5` | 3.36e-18 | — | — | — | — |
| `gns_norm_d6` | 2.28e-18 | — | — | — | — |

For uniform `beta_i^u=rho/49`, every product is `rho^2/2401`; the exact product
check for one pair differs from `rho^2/2401` by `<=1.6e-18`, `<=8.8e-20`,
`<=7.8e-21` for d4/d5/d6. The rank-15/33 uniform floors equal the measured
`polished_d4` and our L-BFGS `polished_d6` values to 10 digits
(`7.1692042134e-6`, `2.1970347700e-6`). The `polished_d5` value is slightly
above its rank-23 floor `3.7758617615e-6` (rho eigenvalues not yet equal).

### 4.5 Max-focused IRLS (`scripts/s07_irls_max_polish.py`)

On Gc d4, 5 outer IRLS rounds with weights
`w ~ exp(2*(T-Tmax)/Tmax)` (gradient of a smooth max over the ordered
confusable squared pair norms) and 20 inner L-BFGS-B weighted steps:
best actual residual `9.042650e-6` (worse than the uniform floor `6.507705e-6`);
subsequent rounds from the best state stagnated at `9.04e-6`, never beating the
uniform floor. Weighted gradient FD check max rel error `1.0e-7` and objective
matches `sum W*T` exactly. (This is a local result for one seed/focus; no claim
about all max-focused objectives.)

### 4.6 Escape / multi-start / second-order checks (`scripts/s08_escape_tests.py`)

- Uniform r=16 state in the parameterisation reproduces `F/floor =
  0.9999999999999967`, `dev_from_uniform=8.5e-16`.
- Random-direction curvature of F at uniform: 8 random directions, mean
  `(F(+)+F(-))/2 - F_floor` in `[4.27e-12, 4.29e-12] > 0`, asymmetry `~1e-17`
  — all sampled directions have positive curvature at this scale.
- Multi-start L-BFGS-B (120 iterations) from perturbations of the uniform r=16
  state (relative p perturbations `1e-2, 1e-1, 3e-1`): all return to
  `F/floor = 1.000000` (cross `6.507705e-6`), no escape.
- Multi-start from perturbations of the Gc d4 seed (`eps=0.02,0.1,0.3`):
  after 120 iterations still descending, `F/floor = 1.12,1.12,1.10`
  (cross `7.48e-6`-`7.60e-6`), consistent with slow convergence to the same
  uniform floor.
- 24-dimensional random feasible subspace through the uniform r=16 state,
  random start `w0` (`dev=1.47e-2`, `F=1.027652e-6`):
  - SLSQP (16 nit): `F=1.0272047430e-6`, `cross=6.5079266e-6`,
    `F/floor=1+1.19e-8`, `below_floor=false`;
  - trust-constr (21 nit): `F=1.027204730810e-6`, `cross=6.5077070e-6`,
    `F/floor=1+7.0e-15`, `below_floor=false`.
  No negative-curvature/escape direction was found in this subspace.

**Alternating optimisation note.** The W06 `rho`-free PGD (PSD + equal-sum
alternating projections, rho re-estimated as the message mean) already produced
the uniform artefact (`gns_norm` is already exactly `rho/49`). Our
parameterisation optimises `rho` (softmax eigenvalues) jointly with the
exact-sum PSD effects, which contains the alternating rho/beta step; the
alternating-projection observations in the W06 README are consistent with the
uniform attractor.

### 4.7 Numerics / multi-precision

`numpy 2.5.4`, `scipy 1.18.1`; on this arm64 macOS host `np.longdouble` is
8-byte `float64` (verified), and `mpmath`, `gmpy2`, `sympy`, `flint` are not
installed, so no arbitrary-precision dense linear algebra was available.
Float64 residual evaluation is far from roundoff for these candidates
(residuals ~1e-6..1e-4 vs machine epsilon ~1e-16 products). Exact arithmetic
was used where possible: `fractions.Fraction` for the uniform-family feasibility
and nonzero-product certificate, and `decimal.Decimal` at 60 digits for the
`r^{-3/2}/2401` floor values. Any future `<1e-12` survivor would still require
the separate exact algebraic/cyclotomic lift; none arose here.

---

## 5. Files and reproduction

Scripts (`scripts/`):
- `w03lib.py` — shared library: Gc reconstruction, fast metrics, `obj_grad`,
  weighted objective, exact-sum PSD POVM parameterisation/backprop, projections,
  seed repair/regularisation.
- `s02_reconstruct_baseline.py` — reconstruct Gc d4/5/6, verify raw and W06
  baselines, save arrays.
- `s03_pack_gradcheck.py` — FD gradient check (r=3) + pack round-trip (aborted
  at polished_d6 before the zero-eigenvalue guard was added; FD output preserved
  in `outputs/logs/s03_pack_gradcheck.log`).
- `s04_prepare_seeds.py` — Dykstra repair + delta regularisation + pack all
  seeds, save `seed_*.npz`.
- `s05_lbfgs_polish.py` — L-BFGS-B driver (`--seed`, `--init-ckpt`, etc.).
- `s06_finalize_checkpoint.py` — reconstruct arrays from checkpoint, verify,
  uniform diagnostics.
- `s07_irls_max_polish.py` — smooth-max IRLS weighted L-BFGS-B with FD check.
- `s08_escape_tests.py` — FD r16, perturbed multistarts, SLSQP/trust-constr
  subspace, random curvature.
- `s09_summary_exact.py` — exact rational uniform certificate, final table,
  re-verification, `outputs/SUMMARY.json`.
- `s11_build_submission.py` — final re-verification with `c7sq.verify_ensemble`
  and assembly of `submission.json` (files/scripts/outputs lists).
- `s10_manifest.py` — sha256/size manifest of all files.

Key outputs:
- `outputs/SUMMARY.json` — machine-readable summary of all tables/certificates.
- `outputs/reports/s09_summary_exact.json` — exact uniform certificate + final
  candidate analysis.
- `outputs/reports/s02_reconstruct_baseline.json`, `s04_prepare_seeds.json`,
  `s05_lbfgs_*.json`, `s06_resume_*.json`, `s07_irls_lse_gc_d4.json`,
  `s08_escape_tests.json`, `uniform_identity_check.json`.
- `outputs/arrays/gc_d{4,5,6}_r{16,25,36}.npz` — normalised Gc raw arrays
  (`rho`, `betas`).
- `outputs/arrays/seed_*.npz` — repaired regularised seeds + parameter vectors
  `p`, eigenbasis `U`.
- `outputs/arrays/lbfgs_gc_d4_lbfgs.npz`, `lbfgs_gc_d5_cont.npz`,
  `lbfgs_gc_d6_cont.npz`, `lbfgs_polished_d6_lbfgs.npz` — **best final arrays**
  (`rho`, `betas`, `p`, `U`); checkpoints `ckpt_*.npz`, resumed
  `lbfgs_gc_d5_resume.npz`, `lbfgs_gc_d6_resume.npz`,
  `irls_irls_lse_gc_d4.npz`.
- `outputs/candidates/<tag>/<tag>_candidate.npz` + `.manifest.json` — best
  candidates saved via `c7sq.save_candidate` (manifests explicitly
  `witness:false`, `residual_metric`, seed/method metadata; these are NOT
  verifier `povm_code` manifests).
- `outputs/logs/*.log`, `*.stdout` — captured per-run progress and final verify
  lines.
- `outputs/MANIFEST.json` — sha256 of every file in this agent directory.

Reproduce (from this agent directory; exact environment flags):
```bash
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s02_reconstruct_baseline.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s04_prepare_seeds.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s05_lbfgs_polish.py --seed gc_d4 --maxiter 800 --maxcor 30 --log-every 10 --save-every 20 --tag gc_d4_lbfgs
# d5/d6 (checkpointed; resume with --init-ckpt outputs/arrays/ckpt_<tag>.npz):
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s05_lbfgs_polish.py --seed gc_d5 --maxiter 300 --maxcor 20 --log-every 10 --save-every 20 --tag gc_d5_lbfgs
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s06_finalize_checkpoint.py --ckpt outputs/arrays/ckpt_gc_d5_lbfgs.npz --tag gc_d5_resume --seed gc_d5
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s05_lbfgs_polish.py --seed gc_d5 --init-ckpt outputs/arrays/ckpt_gc_d5_lbfgs.npz --maxiter 260 --maxcor 20 --log-every 20 --save-every 20 --tag gc_d5_cont
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s05_lbfgs_polish.py --seed gc_d6 --maxiter 160 --maxcor 20 --log-every 10 --save-every 20 --tag gc_d6_lbfgs
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s06_finalize_checkpoint.py --ckpt outputs/arrays/ckpt_gc_d6_lbfgs.npz --tag gc_d6_resume --seed gc_d6
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s05_lbfgs_polish.py --seed gc_d6 --init-ckpt outputs/arrays/ckpt_gc_d6_lbfgs.npz --maxiter 160 --maxcor 20 --log-every 20 --save-every 20 --tag gc_d6_cont
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s05_lbfgs_polish.py --seed polished_d6 --maxiter 300 --maxcor 20 --log-every 5 --save-every 10 --tag polished_d6_lbfgs
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s07_irls_max_polish.py --seed gc_d4 --mode lse --focus 2.0 --max-outer 5 --inner 20 --tag irls_lse_gc_d4
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s08_escape_tests.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s09_summary_exact.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s11_build_submission.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/s10_manifest.py
```
(The interrupted first d5/d6 runs wrote `ckpt_gc_d5_lbfgs.npz`/
`ckpt_gc_d6_lbfgs.npz` before the harness restart; the `s06` step audits them
and the `--init-ckpt` continuations produced the final `*_cont.npz` arrays.)

---

## 6. Honesty / falsifier

- **No m=11 code, no `<1e-12` witness, no `povm_code` manifest.** Best verified
  numerical residual is `2.1244076850e-6` (Gc d6, r=36), ~6 orders of magnitude
  above the threshold. All candidates are labelled numerical
  near-candidates/controls only.
- **Falsifier:** any explicit `(rho, betas)` with
  `c7sq.verify_ensemble(...)["residual_metric"] < 1e-12` and PSD/trace/sum
  checks would contradict the "no witness" statement; none was found.
  Conversely, the uniform-artefact identity and floor values can be checked
  directly from the saved arrays and the exact `rho=I/r` formula.
- **No global optimality claim:** L-BFGS-B finds local minima; the uniform
  family being reached from these seeds is an empirical basin statement. The
  uniform floor `1/(r^{3/2}*2401)` is proved only within the uniform ansatz
  `beta_i^u=rho/49`, not over all PSD ensembles.
- **Closed-bucket avoidance:** quantum lower construction only; avoids all
  closed classical upper-bound mechanisms/buckets; no SCS pseudo-moment is
  claimed as a certificate; read-only prior paths untouched; no writes outside
  this agent directory.
