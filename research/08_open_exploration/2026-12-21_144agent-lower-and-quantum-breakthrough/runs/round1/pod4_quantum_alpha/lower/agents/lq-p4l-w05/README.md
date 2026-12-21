# W05 — Low-rank general-PSD search for an 11-message POVM code on C7⊠²

**Agent:** `lq-p4l-w05` (Pod 4 Lower, 12-seat lower half)  
**Pod:** `pod4_lower`  
**Campaign tree:** `tree-cf3b9aaf4be9b9c1`  
**Write scope:** everything here is under `runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w05/`.

## 0. Headline

- **No 11-message zero-error entanglement-assisted code was found** in the low-rank search
  (ranks `r=2,3,4,5`, general PSD beta per site, real and complex fields).
  The best numerical residual is far from zero:
  - **Best general-POVM candidate:** `verify_ensemble.residual_metric = 4.8617e-05`
    (cross-product Frobenius max; `sum_residual ~1e-15`), at `r=5`, complex,
    seed `620502`, saved in `outputs/candidates/povm_5_cplx_best.*`.
  - **Best block-frame candidate:** `residual_metric = 8.7062e-03` at `r=5`, `K=4`,
    complex, seed `500590`, saved in `outputs/candidates/block_5_4_cplx_best.*`.
  - No candidate has any residual `< 1e-12`; `feasible_numeric_1e-12` is `false`
    for every saved best candidate. **All nonzero minima are numerical negative
    evidence only, not an impossibility proof.**
- **Rank-one-per-site is NOT a WLOG restriction of the general PSD beta ensemble
  at fixed rank r.** The correct rank-one decomposition has `K=r` rows (summands)
  per site. This is proved by an explicit exact small-dimensional example
  (`P3`, `m=2`, `r=3`: general beta feasible with rank-2 per-site blocks;
  rank-one-per-site provably infeasible). See §2 and
  `outputs/small_example.json`.
- **The general/direct exact-sum POVM parametrisation with L-BFGS-B found much
  smaller residuals than the rank-one/block-frame Adam pilot** (e.g. `r=2`:
  `cross_product_fro_max 1.47e-4` vs block-frame best `0.1278`), and every
  saved POVM best candidate has **full-rank or near-full-rank beta blocks at
  every site** (`rank_beta_hist` in `outputs/local_minima_and_ranks.json`).
  This shows the general-PSD degrees of freedom are being exercised and change
  the numerical landscape; it does not prove feasibility.
- **Status: `numerical`.** No exact witness, no algebraic/rational lift, and no
  rigorous small-r impossibility claim were obtained.

## 1. Exact definitions and parametrisations

Graph `G = C7 ⊠ C7`: 49 vertices `(i,j)∈Z7²`; distinct vertices are confusable
iff both cyclic coordinate differences are in `{−1,0,1}`; a vertex is confusable
with itself. `M[u,v]=1` iff confusable (441 ordered pairs, 9 per vertex, 196
edges).

The unrestricted CLMW/Li–Zuiddam ensemble form at rank `r`:

```
rho >= 0 (r x r),  beta_i^u >= 0 (r x r),  i=1..11, u=1..49
sum_u beta_i^u = rho            for every i
beta_i^u beta_j^v = 0           for every i != j, u ~ v (u=v or u~v)
```

(with `Tr rho=1` after normalisation). Equivalent direct-POVM form:
`A_i^u = rho^{-1/2} beta_i^u rho^{-1/2}` Hermitian PSD,
`sum_u A_i^u = I_r`, and `A_i^u rho A_j^v = 0` for `i≠j`, `u~v`.
In a basis diagonalising `rho=diag(lambda)` this is
`beta_i^u = rho^{1/2} A_i^u rho^{1/2}`.

### (a) Rank-one-per-site frame-exact (`block-frame K=1`)

`beta_i^u = w_i^u (w_i^u)^*`, `W_i` (49×r) with rows `(w_i^u)^*`,
`W_i^* W_i = rho`; after a common unitary `rho=diag(lam²)` and
`W_i = Q_i diag(lam)`, `Q_i^* Q_i = I_r`. Objective

```
Fo = 2 sum_{i<j} || M ⊙ (W_i W_j^*) ||_F^2 .
```

This is the old 2026-12-20 ansatz, here run as a baseline with learning-rate
decay and warm starts.

### (b) General PSD beta via K rows per site (block-frame, `K=1..r`)

For any PSD `beta_i^u` of rank at most `K`, spectral decomposition gives
`beta_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*`. Stack `N=49K` rows (u,k):
`W_i ∈ C^{N×r}`, `W_i^* W_i = rho`, `W_i = Q_i diag(lam)`, `Q_i^* Q_i = I_r`.
The confusability condition is

```
MK ⊙ (W_i W_j^*) = 0,     MK = M ⊗ ones(K,K).
```

`K=1` is rank-one-per-site; **`K=r` is complete for general PSD beta at rank r**.
We run `K=1..r` for `r=2..5`. This is mathematically the same general ensemble as
(b) via the raw-factor penalty form also implemented in `scripts/searchlib.py`
(`raw_beta_forward`, objective `O_beta + w P`, with `P=sum_i||rho_i-rho||_F^2`);
the raw-penalty form was gradient-derived and included in the library but was
not run at scale before the lead's wrap directive.

`searchlib.block_obj_grad_fast2` evaluates the block objective using only the
9 confusable neighbours per vertex; it was checked against the dense
`block_objective_grad` to ~1e-16 relative error.

### (c) Direct general POVM with exact sum constraint

`X_i^u = L_i^u L_i^{u*}`, `S_i = sum_u X_i^u`,
`A_i^u = S_i^{-1/2} X_i^u S_i^{-1/2}` (L lower triangular, `r²` real
parameters per site in complex mode; `r(r+1)/2` in real mode). This enforces
`A_i^u >= 0`, `sum_u A_i^u = I_r` exactly. With `rho=diag(lam)`,

```
O = 2 sum_{i<j} sum_{u,v} M_uv || A_i^u rho A_j^v ||_F^2 ,
```

so `O=0` iff the ensemble is feasible. Analytic gradients through the
eigendecomposition-based `S^{-1/2}` map and through the Cholesky factors were
validated by central finite differences (`scripts/test_gradients.py`,
`outputs/gradient_checks.json`: all POVM max absolute errors ~1e-11–1e-12,
frame errors ~1e-9). L-BFGS-B was run with this analytic gradient and tight
tolerances (`ftol=1e-15`, `gtol=1e-11`).

## 2. Why rank-one-per-site loses solutions: small exact example

Graph `P3` with vertices `a,b,c`, confusability edges `a-c, b-c` (c universal;
`a-b` non-confusable), `m=2`, `r=3`, `rho=I_3` (divide by 3 for trace 1).
The general ensemble

```
message 1: beta_1^a = diag(1,0,0), beta_1^b = diag(0,1,1), beta_1^c = 0
message 2: beta_2^a = diag(0,1,1), beta_2^b = diag(1,0,0), beta_2^c = 0
```

satisfies both sums `= I_3` and all 14 cross-product checks at confusable
ordered pairs vanish exactly (checked in integer arithmetic in
`scripts/small_example_general_beats_rank1.py`). Each nonzero beta has rank 2.

**Rank-one-per-site is impossible at r=3 for this instance.** Each message
needs at least 3 nonzero rank-one vectors because `sum_u beta_i^u=I_3` has rank
3 while one vector per site has rank ≤1 per site. With only 3 sites, each
message has exactly one nonzero vector at each of `a,b,c`. Message 2's vector
`w_2^c` at the universal vertex must be orthogonal to `w_1^a,w_1^b,w_1^c`;
message 1's three vectors form a rank-3 frame (`sum w w*=I_3`) and span `C³`,
forcing `w_2^c=0`, contradiction. At `r=2` rank-one-per-site is feasible on P3
(messages use `(a,b)` with swapped `e1,e2`), so the loss is specifically at
fixed rank `r=3`. Details and logs: `outputs/small_example.json`,
`outputs/logs/small_example.log`.

Consequence: the earlier 2026-12-20 claim that decomposing `beta_i^u` into
rank-one summands makes rank-one-per-site WLOG is invalid at fixed dimension —
the summands remain multiple vectors at the same site. The correct complete
parametrisation is `K=r` rows per site (or equivalently general POVM).

## 3. Search performed and results

All runs are CPU-only, deterministic seeds, environment locked
(`CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).

### 3.1 Block-frame pilot (`scripts/block_search.py`, `scripts/run_block_campaign.py`)

Plan: `outputs/runs/plan_block_pilot.json`, 42 jobs: for every
`r∈{2,3,4,5}`, `K=1..r`: 2 random restarts + 1 warm start from a feasible
classical `m=10` full-rank code plus random 11th message; complex field;
Adam, 250 steps, `lr=0.02 → 0.002` cosine-ish geometric decay, pulse-style
Stiefel polar retraction. Records: `outputs/runs/block_pilot.jsonl`; log:
`outputs/logs/block_pilot.log`.

Best `Fo` and independent `verify_ensemble.residual_metric` per `(r,K)`:

| r | K | best Fo | init | verify residual metric |
|---:|---:|---:|---|---:|
| 2 | 1 | 0.7501247 | warm_m10 | 0.1277571 |
| 2 | 2 | 0.7501530 | warm_m10 | 0.1264663 |
| 3 | 1 | 0.4484488 | warm_m10 | 0.0429009 |
| 3 | 2 | 0.4490927 | warm_m10 | 0.0423432 |
| 3 | 3 | 0.4486299 | warm_m10 | 0.0423825 |
| 4 | 1 | 0.3126694 | warm_m10 | 0.0166170 |
| 4 | 2 | 0.3139548 | warm_m10 | 0.0180023 |
| 4 | 3 | 0.3126771 | warm_m10 | 0.0164920 |
| 4 | 4 | 0.3134622 | warm_m10 | 0.0173724 |
| 5 | 1 | 0.2420635 | warm_m10 | 0.0101400 |
| 5 | 2 | 0.2409519 | warm_m10 | 0.0093564 |
| 5 | 3 | 0.2413454 | warm_m10 | 0.0093734 |
| 5 | 4 | 0.2402788 | warm_m10 | 0.0087062 |
| 5 | 5 | 0.2405807 | warm_m10 | 0.0087874 |

Observations:
- All 14 configs have a warm-start local minimum in `Fo≈0.24–0.75`, monotonically
  decreasing with `r`; raising `K` from 1 to `r` changes the best Fo by at most
  ~0.4% in this shallow Adam pilot. Random restarts are much worse
  (`Fo≈0.77–3.98`), except one `r=5,K=3` random run reached `0.768`.
- Best per config arrays are saved under `outputs/arrays/best_block_*.npz` and
  re-verified candidates under `outputs/candidates/block_*_best.*`.

### 3.2 Direct general-POVM exact-sum search (`scripts/povm_search.py`, `scripts/run_povm_campaign.py`)

Plans: `outputs/runs/plan_povm_pilot.json` (6 jobs) and
`outputs/runs/plan_povm_round2.json` (26 jobs). Optimiser: L-BFGS-B with
analytic gradients, `maxiter` 120–150, `maxfun` 200–250. Initialisations:
random positive POVM, warm `m=10` classical code + random 11th, and warm from
the best block candidate (`warm_block`). Real and complex fields were both run
in round2.

Best candidates per `(r, field)` (from `outputs/summary.json`):

| r | field | best O | best cross residual | init / seed | rank-beta histogram |
|---:|:---:|---:|---:|---|---|
| 2 | complex | 0.00420743 | 1.47253e-04 | random / 610200 | all 539 blocks rank 2 |
| 2 | real | 0.00420743 | 1.47253e-04 | random / 630201 | all 539 blocks rank 2 |
| 3 | complex | 0.00285907 | 9.61860e-05 | warm_m10 / 610331 | 538 rank 3, 1 rank 2 |
| 3 | real | 0.00292536 | 1.05001e-04 | random / 630301 | 536 rank 3, 3 rank 2 |
| 4 | complex | 0.00246076 | 6.82139e-05 | random / 620402 | 358 rank 4, 181 rank 3 |
| 4 | real | 0.00242304 | 6.45212e-05 | random / 630401 | 489 rank 4, 50 rank 3 |
| 5 | complex | 0.00200649 | 4.86170e-05 | random / 620502 | 287 rank 5, 252 rank 4 |
| 5 | real | 0.00204691 | 5.11757e-05 | random / 630500 | 367 rank 5, 172 rank 4 |

- **Best overall numerical residual:** `4.8617e-05` (`r=5`, complex). It is
  still `~4.9e+7` times larger than the `1e-12` feasibility threshold.
- **Real vs complex:** at `r=2` real and complex reach the same O to ~1e-15;
  at `r=3,5` complex is slightly lower (`~1–3%` in O), at `r=4` real is
  slightly lower (`~1.5%`). Both fields behave very similarly at the sampled
  budget; no evidence that real-field restriction loses a low-r solution.
- Every best POVM candidate has **all 539 beta blocks nondegenerate/full-rank or
  near full-rank** (e.g. `r=5`: 287 rank 5 + 252 rank 4; min eigenvalue
  `8.87e-20`). Thus the optimum is in the genuinely general-PSD region, not
  rank-one-per-site.
- Warm `m=10` starts in this parametrisation generally end at *higher* O
  (`~0.009–0.021` for `r=3..5`) than random starts; `warm_block` starts also
  ended near O~0.01–0.013. The best POVM points came from random starts
  (except `r=3` complex warm_m10).

### 3.3 Local minima multiplicity (`scripts/characterize.py`)

Detailed in `outputs/local_minima_and_ranks.json`:
- POVM random restarts mostly converge to **distinct** minima (e.g. `r=4`
  complex: 4/4 distinct within 1e-4 relative; `r=5` complex: 4/4 distinct,
  O in `[0.002006, 0.002117]`). Exceptions: both `r=2` complex random runs
  converged to the same `O=0.00420743`; real `r=2` random likewise.
- Warm `m=10`/`warm_block` POVM runs form separate, higher-O clusters
  (`~0.009–0.021`), so they sample a different basin than random starts.
- Block-frame warm starts cluster tightly around the values in §3.1 for every
  K (differences <0.5% in Fo), consistent with a K-insensitive basin;
  random starts give many higher distinct minima.
- No candidate reached the `feasible_numeric_1e-12` flag.

## 4. Independent residual audit and files

All best arrays were passed through `lower/common/c7sq.verify_ensemble`
(`sum_residual`, `cross_product_fro_max`, `min_eig_rho`, `min_eig_beta`,
`feasible_numeric_1e-12`) and saved with shape/dtype/SHA-256 manifests by
`scripts/make_manifests.py` using `c7sq.save_candidate`.

Key files (relative to this directory):
- `scripts/searchlib.py` — graph, frame/block/POVM objectives + validated analytic gradients, raw-beta penalty form, Cholesky helpers.
- `scripts/test_gradients.py` — finite-difference validation; writes `outputs/gradient_checks.json`.
- `scripts/block_search.py`, `scripts/run_block_campaign.py` — block-frame K-row engine and parallel runner.
- `scripts/povm_search.py`, `scripts/run_povm_campaign.py` — exact-sum general POVM L-BFGS-B engine and parallel runner.
- `scripts/small_example_general_beats_rank1.py` — exact P3 separation.
- `scripts/characterize.py` — local-minima clusters + candidate rank statistics.
- `scripts/make_manifests.py` — aggregation, re-verification, manifests.
- `outputs/summary.json` — all aggregated results.
- `outputs/local_minima_and_ranks.json` — §3.3.
- `outputs/small_example.json` — §2.
- `outputs/gradient_checks.json` — gradient validation.
- `outputs/runs/*.jsonl`, `outputs/logs/*.log` — raw per-run records and captured logs.
- `outputs/arrays/` — raw best `(Q,lam)` for block and `(A,lam)` for POVM.
- `outputs/candidates/` — `*.npz` beta ensembles + `*.manifest.json` (22 candidates: 14 block + 8 POVM).

Reproduction (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/test_gradients.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/small_example_general_beats_rank1.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_manifests.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/characterize.py
# campaigns (the plans in outputs/runs/ are the captured plans):
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_block_campaign.py \
  --plan outputs/runs/plan_block_pilot.json --tag pilot --workers 8
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_povm_campaign.py \
  --plan outputs/runs/plan_povm_round2.json --tag round2 --workers 8
```

Note: re-running campaigns appends to the JSONL records in `outputs/runs/`;
use a fresh tag or copy if bit-level reruns are needed.

## 5. Honest limitations / scope

- Runs are **nonconvex local searches**. Nonzero minima do not prove global
  infeasibility at any rank; no interval/dual/exact certificate was derived.
- Search was restricted to `r∈{2,3,4,5}`, `m=11`, block `K=1..r`, and
  POVM `L-BFGS-B` budgets of at most 150 iterations / 250 function evaluations
  per run, with a small number of restarts per config (2–4 random + warm).
  No basin hopping, simulated annealing, penalty-continuation campaign, or
  large-scale block Adam sweep was completed before the wrap directive; the
  raw-beta penalty form is implemented but not run at scale.
- Real/complex comparisons are from a small round2 sample; no conclusion about
  global infeasibility over either field is justified.
- No exact algebraic/rational lift of any numerical candidate was attempted.
- All claims are bounded by the captured scripts/logs in this directory;
  the exact small example in §2 is the only "proved" statement here.

## 6. Closed-bucket avoidance

This work is a **constructive quantum lower-bound search** (Pod 4 Lower), not
an upper-bound proposal. It does not revive or depend on any of the closed
Buckets 1–37 of `MASTER_OBSTRUCTION_MAP_2026-12-20.md`, nor `POD1C`, the
`T4-SHEARER-TC-1118` line, single-vertex `P3^⊠d` variance floors, or any
classical spectral/entropy/LP/SOS upper-bound engine. It only tests the
unrestricted finite-dimensional POVM/beta feasibility definition of
`alpha*(C7⊠²)` at low rank via explicit numerical search.
