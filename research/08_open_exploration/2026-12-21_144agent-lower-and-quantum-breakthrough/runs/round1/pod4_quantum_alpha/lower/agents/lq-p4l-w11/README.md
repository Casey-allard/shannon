# W11 — General PSD-effects direct optimization on C7⊠² (m=11)

**Agent:** `lq-p4l-w11` (Pod 4 Lower, seat 12)  
**Campaign tree:** `tree-cf3b9aaf4be9b9c1` (lower-half shared task `task-26`)  
**Status:** **numerical** — no 11-message witness found; **no impossibility proof**.  
**Bottom line:** 66 general-K block-frame Adam runs (r=3..8, K=1..r, random and
m=10-warm starts, non-uniform ρ), 24 smooth-penalty PSD-effect runs (r=3..5,
A-form and β-form), and 11 weight-continuation homotopy runs (r=3..6) did
**not** reach a feasible m=11 ensemble. The smallest squared block-frame
residual is `Fo = 0.1413515` (r=8, K=4, warm start, seed 20270121), with
subspace-normalised overlap residual `0.852` — far from zero. No candidate has
any residual `< 1e-12`; `common.verify_ensemble` reports
`feasible_numeric_1e-12 = False` for all 78 saved candidates. The exact m=10
classical code calibrates to residual `0` / metric `~1e-16` in every tested
r=3..8 and for all tested K. `10 <= alpha*(C7⊠²) <= 11` is unchanged.

All writes are confined to this directory. Every Python invocation used
`CUDA_VISIBLE_DEVICES=""` and `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

---

## 1. Exact problem and the two exact parametrisations used

Exact unrestricted entanglement-assisted zero-error ensemble (shared `common/c7sq.py`):
`rho ⪰ 0, Tr rho = 1`, `beta_i^u ⪰ 0`, `sum_u beta_i^u = rho`,
`beta_i^u beta_j^v = 0` for `i != j`, `u ~ v` (49 vertices, closed-neighbourhood
mask `M`, 441 ordered confusable pairs), equivalently POVM effects
`A_i^u = rho^{-1/2} beta_i^u rho^{-1/2}` with `sum_u A_i^u = I_r`,
`A_i^u rho A_j^v = 0`.  WLOG `rho = diag(lam^2)` (unitary conjugation) and
`beta_i^u` has rank at most r.

### 1.1 Exact general block-frame (lead's insight; W11 primary machinery)
For any `K >= 1`, rows indexed `(u,k)` with `u in 0..48`, `k in 0..K-1`:
`Q_i in C^{49K × r}`, `Q_i^* Q_i = I_r`, `W_i = Q_i diag(lam)` with
`rho = diag(lam^2)`, so `W_i^* W_i = rho` and
`beta_i^u = (W_i^u)^* W_i^u` is a general K-rank PSD effect summing to rho.
`K=1` is the old one-vector-per-site frame ansatz; **`K=r` is complete for
every general PSD beta ensemble at Schmidt rank r** (decompose each PSD
beta into at most r rank-one summands).  The exact baseline objective is

```
Fo = 2 sum_{i<j} sum_{u,v: M_uv=1} || W_i^u (W_j^v)^* ||_F^2
   = 2 sum_{i<j} sum_{u~v} Tr(D A_i^u D A_j^v),   D = diag(lam) = rho,
   A_i^u = (Q_i^u)^* Q_i^u,  sum_u A_i^u = I_r.
```

`Fo = 0` iff feasible. `blockframe_Fo_grad` implements analytic complex
Wirtinger gradients on the product of Stiefel manifolds times the simplex;
Adam uses SVD polar retraction and tangent projection (`w11lib.py`).
Gradient checks against central finite differences pass at rel. err `1e-8..3e-7`
(`calibration.json`).  Note: `Fo` is the same normalisation as the prior
`povm_search.py`/`c7sq.rank_one_objective` objective.

### 1.2 Smooth-penalty direct PSD effects (mission brief)
Mode A: `A_i^u = X_i^u X_i^{u*}` (PSD by construction), `rho = Y Y^*/Tr(Y Y^*)`,
`P = w_sum sum_i ||sum_u A_i^u - I||_F^2 + w_orth sum_{i<j,u~v} ||A_i^u rho A_j^v||_F^2`.
Mode B: `beta_i^u = X_i^u X_i^{u*}`, `rho = Y Y^*/Tr(Y Y^*)`,
`P = w_sum sum_i ||sum_u beta_i^u - rho||_F^2 + w_orth sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2`.
`w_sum` ramps `1 -> 10 -> 100 -> 1000`, LR decays `0.01 -> 0.001` (mode A)
or `0.0005` warm runs; all gradients validated against finite differences.

---

## 2. Calibration: exact feasible m=10 code for r=3..8, K=1..r

The cyclic Hales construction embedded in the block frame:
message i uses vertices `INDEP[(i+j) % 10]`, j=0..r-1, with `A_i^u = |e_j><e_j|`;
it is feasible for any diagonal rho.  `INDEP = [0,2,12,15,17,26,29,31,41,46]`
is a verified 10-vertex independent set of C7⊠².

* `calibrate.py` (`outputs/calibration.json`, `outputs/logs/calibrate.log`):
  - A-form residual `sum_residual_max_abs = 0.0`, `orth_frob_max = 0.0` for
    r=3..8, both uniform and non-uniform rho.
  - `common.verify_ensemble` -> `feasible_numeric_1e-12 = True`, metric
    `<= 1.1e-16`.
  - Block-frame `Fo = 0.0` exactly for K=1, K=2, K=r and r=3..8.
  - All analytic-gradient finite-difference checks pass (Steifel O,
    penalty-A X/Y, penalty-B X/Y, blockframe K=1 and K=3 Q/theta).
  - Block-frame `Fo` agrees with a direct `W_i W_j^*` block sum to `5e-16`.

---

## 3. General-K block-frame sweep (primary result)

`scripts/sweep_blockframe.py`, 66 runs:
r=3 (15 runs: K=1,2,3), r=4 (15: K=1,2,4), r=5 (12: K=1,2,4,5),
r=6 (12: K=1,2,4,6), r=7 (6: K=1,4,7), r=8 (6: K=1,4,8).
Random starts and m=10+random-11th warm starts; uniform and random
(non-uniform) initial rho; 500/450/400/320/280 steps with LR
`0.01 -> 0.0005`; deterministic seeds `20261221 + 1000 r + 100 K + idx`.
Data: `outputs/blockframe_sweep_r{3..8}.json`, logs
`outputs/logs/blockframe_r{3..8}.log`, saved arrays/manifests for the best
state per (r,K) in `outputs/arrays/blockframe_*`.

### 3.1 Best `Fo` per (r,K) over all starts

| r | K=1 | K=2 | K=4 | K=r | best K |
|---:|---:|---:|---:|---:|---:|
| 3 | 0.448890 | 0.444461 | — | 0.444449 (K=3) | 3 |
| 4 | 0.312830 | **0.312526** | 0.312827 | 0.312827 (K=4) | 2 |
| 5 | 0.241634 | 0.240726 | 0.240326 | **0.240128** (K=5) | 5 |
| 6 | 0.195861 | **0.195026** | 0.195079 | 0.195222 (K=6) | 2 |
| 7 | 0.164816 | — | 0.163862 | **0.163713** (K=7) | 7 |
| 8 | 0.143216 | — | **0.141352** | 0.141412 (K=8) | 4 |

Every best (r,K) state is a warm start; random starts are much higher
(e.g. r=8 K=1 random best 0.4619 vs warm 0.1432).  The best overall candidate:
`blockframe_r8_K4_warm_seed20270121`, `Fo = 0.14135153195245057`,
`sum_residual = 2.78e-16` (exact Stiefel sum), `min_eig(beta) = -3.6e-17`,
absolute `cross_prod_fro_max = 2.562e-3`, but **normalised overlap residual
`0.8524`** (definition below).  `common.verify_ensemble` on its saved arrays:
`residual_metric = 0.00256246`, `feasible_numeric_1e-12 = False`.

### 3.2 Does K>1 beat K=1?  Yes, modestly for warm starts and substantially for random starts

| r | K=1 best Fo | best K>1 Fo | rel. improvement | K=1 random Fo | best K>1 random Fo |
|---:|---:|---:|---:|---:|---:|
| 3 | 0.448890 | 0.444449 | +0.989% | 0.947679 | 0.786137 |
| 4 | 0.312830 | 0.312526 | +0.097% | 0.666807 | 0.545088 |
| 5 | 0.241634 | 0.240128 | +0.623% | 0.622131 | 0.515754 |
| 6 | 0.195861 | 0.195026 | +0.426% | 0.496826 | 0.401640 |
| 7 | 0.164816 | 0.163713 | +0.669% | 0.471110 | 0.373493 |
| 8 | 0.143216 | 0.141352 | +1.302% | 0.461882 | 0.348166 |

So multi-row-per-site `K>1` does lower `Fo` systematically relative to the old
`K=1` baseline, but the improvement over the best warm start is only
0.1–1.3% (random starts improve 10–25%).  All minima remain O(0.1), never
approaching feasibility.

### 3.3 Absolute vs normalised residuals — a scaling trap

`cross_prod_fro_max = max ||beta_i^u beta_j^v||_F` decreases with r
(0.0372 at r=3 → 0.00256 at r=8 in the best runs), which could look like
progress.  It is largely the `1/r` scale of beta entries (sum_u beta = rho,
trace 1).  The scale-free residual
`max ||beta_i^u beta_j^v||_F / (||beta_i^u||_F ||beta_j^v||_F)` is
**0.9865 (r=3), 0.9758 (r=4), 0.9263 (r=5), 0.9392 (r=6), 0.7294 (r=7),
0.8524 (r=8)** — still O(1) at every r.  In other words the optimised states
have almost-collinear large-eigenvalue β components at confusable sites, not
small perturbations of an orthogonal code.  See `outputs/summary.json`
`normalized_residuals`.

### 3.4 Non-uniform rho / lambda spectrum

`rho` is optimised freely via `lam = softmax(theta)`.
* Every best (minimum-`Fo`) run has **full-rank, essentially uniform**
  `lam_a ≈ 1/r`: max |lam_a - 1/r| = `5.5e-5` (r=3), `4.4e-5` (r=4),
  `9.0e-5` (r=5), `1.42e-4` (r=6), `2.7e-5` (r=7), `3.1e-5` (r=8).
  Example r=8 best λ = `[0.124988, 0.125031, 0.125000, 0.124975, 0.125020,
  0.124984, 0.124979, 0.125023]`.
* Runs explicitly initialised with random non-uniform lambda drifted back
  toward uniform when they reached low `Fo`; runs that stayed strongly
  non-uniform had worse `Fo`.  No boundary solution (`lam_a -> 0`) improves
  the objective.  Thus our search finds **no advantage from non-uniform rho**;
  uniform maximally-mixed-like rho is the best point in the explored basins.
* Penalty-form runs also return rho eigenvalues near equal: e.g. r=5
  A-warm `[0.178,0.199,0.204,0.207,0.211]` (uniform 0.2), B-warm
  `[0.197,0.198,0.200,0.202,0.203]`.

---

## 4. Homotopy / continuation from m=10 to m=11

`scripts/homotopy.py`, outputs `outputs/homotopy_r{3..6}.json`,
`outputs/logs/homotopy_r*.log`.  Start from the exact m=10 classical code
plus a random 11th message; ramp the orthogonality weight `w` of all message-11
pairs through `0.005, 0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0`, re-optimising
Q and rho in each stage.  `w=1` is the full m=11 objective.

* The path is smooth and monotone in `full_Fo`; it never bifurcates to zero.
* At small `w` the m=10 mono residual grows and the cross residual decreases
  only to `~0.5` (r=4) / `~0.67` (r=3) / `~0.40` (r=5) / `~0.33` (r=6)
  before bending; at `w=1` it lands in the same local basin as direct warm
  optimisation.
* Best full Fo found along homotopy paths:
  r=3 `0.444445` (K=1, seed 20267322), r=4 `0.312500` (K=1, seed 20269322),
  r=5 `0.241452` (K=5, seed 20271721), r=6 `0.194770` (K=1, seed 20273321).
  These are essentially the direct sweep values, only marginal improvements
  (e.g. r=4 `0.312500` vs direct `0.312526`); no path approaches 0.
* `K=r` and `K=1` homotopy paths are nearly identical (e.g. r=4 final
  full `0.31449` vs `0.31250`), confirming the nonzero minimum is not a
  K=1 artefact.
* All homotopy states retain exact Stiefel sum (`sum residual <= 6e-16`).

---

## 5. Direct smooth-penalty PSD-effect runs (A-form and β-form)

`scripts/penalty_sweep.py`, r=3,4,5; 24 runs (mode A/B ×
random_uniform, random_nonuniform, warm_uniform, warm_nonuniform);
`outputs/logs/penalty_r{3,4,5}.log`, `outputs/penalty_sweep_r{3,4,5}.json`
(best-by-config), saved arrays `outputs/arrays/penalty_*`.
(The original `penalty_sweep_r*.json` `runs` list is empty due to a missing
`records.append`; the bug is fixed in the script, and `aggregate.py` reconstructs
all 24 run records from the captured logs into `outputs/summary.json`.)

| init family | Fo_trace range | cross_prod_fro_max | sum_residual | distance to uniform β=ρ/49 |
|---|---:|---:|---:|---:|
| random (mode A/B, r=3..5) | 4.05 – 6.80 | 3.0e-4 – 2.27e-3 | 5.1e-6 – 1.0e-4 | 8.7e-3 – 1.18e-2 |
| warm m=10 (mode A/B, r=3..5) | 0.687 – 1.114 | 2.1e-3 – 5.4e-3 | 1.4e-6 – 2.4e-4 | 2.6e-2 – 2.9e-2 |

* **Trivial uniform local-minimum trap:** random-init penalty runs collapse to
  `beta_i^u ≈ rho/49` for every i,u.  This makes the absolute
  `cross_prod_fro_max` tiny (`~1e-4`) *only because each beta is O(1/49)*;
  its `Fo_trace ≈ 4–7` is far worse than the warm block-frame minima and its
  normalised overlap is ~1.  It is a symmetric stationary/local minimum of the
  squared-product penalty, not a code.  This is why the block-frame `Fo`
  normalisation is the primary metric.
* Warm-init penalty runs keep the m=10 structure (`Fo_trace = 0.687–1.114`),
  worse than block-frame best `0.1414`; penalty objective is not a better
  route to feasibility at these ranks.  Best penalty by `Fo_trace`: r=5
  mode-B warm, `0.68707`, `cross=3.559e-3`, `sum_residual=2.38e-4` (not near
  1e-12; `rho_eig ≈ [0.197,0.198,0.200,0.202,0.203]`).
* Non-uniform initial rho gave no improvement over uniform initialisation in
  either mode (random_uniform and random_nonuniform Fo differ by <0.6%;
  warm_uniform and warm_nonuniform landed on the same local minimum).

---

## 6. Precision, polishing, rational reconstruction

* float64 throughout; analytic gradients finite-difference checked.
* Optimisation includes LR decay `0.01 -> 5e-4` (block frame) / `0.01 -> 1e-3`
  (penalty); best iterates tracked and saved with shape/dtype/sha256 manifests.
* No candidate reached a residual anywhere near `1e-12` (best block-frame
  absolute `cross_prod_fro_max = 2.56e-3`; best `Fo = 0.1414`; normalised
  residual `0.73–0.99` across r=3..8).  Therefore the planned Newton/L-BFGS
  high-precision polishing from a near-feasible point was not triggered:
  polishing a non-feasible O(0.1) local minimum cannot produce a 1e-12
  witness.  The LR-decayed final optimisation stages and independent verifier
  audit are the precision evidence available.
* Rational reconstruction check on the best candidate (`aggregate.py`,
  `outputs/summary.json`): the minimiser coordinates remain generic float64.
  For the 68,992 real/imag entries of the A array, distance to the nearest
  denominator-≤10000 rational has median 0, p90 `6.15e-9`, max `4.85e-5`
  (dominated by structural zeros and O(1e-3) non-rational residuals); rho
  diagonal entries are near 1/8 with absolute deviations up to `3.1e-5`.
  **No exact rational/algebraic lift is warranted or claimed.**
* `common.verify_ensemble` run on all 78 saved candidates:
  `n_any_feasible_1e-12 = 0`.  All manifests are in `outputs/arrays/`.

---

## 7. What this does and does not establish

**Does:** provides a complete, reproducible, analytic-gradient implementation
of the exact general-PSD-effect problem in both the exact general-K block-frame
parametrisation (`K=r` complete) and direct penalty forms; calibrates exact
m=10 codes for r=3..8/K=1..r; shows `K>1` beats `K=1` Fo at every r (small for
warm, large for random starts); searches non-uniform rho and finds the best
locus at full-rank uniform rho; tracks m=10→11 weight homotopy paths with no
zero crossing; documents the trivial uniform local-minimum trap of squared
penalties; and provides 78 saved array+manifest candidates audited by the
shared verifier, none feasible.

**Does not:** prove that no m=11 general PSD-effect code exists, in r=3..8 or
any dimension, nor prove `alpha*(C7⊠²)=10`.  The search is nonconvex, finite
seeds/steps, local; nonzero minima are negative numerical evidence only.
No claim about dimensions r>8 or rank r>8, nor about non-diagonal rho beyond
the unitary WLOG.  Corridor `10 <= alpha*(C7⊠²) <= 11` is unchanged.

**Falsifier:** an explicit m=11 ensemble (`rho`, `beta_i^u`) with every
residual `< 1e-12` (sum, cross-product, hermiticity, PSD), or a reproducible
optimizer run finding one, would falsify the negative reading and must be
saved via `common.save_candidate` + `common.verify_ensemble` and reported to
the lead immediately (no such candidate was found by W11).

**Closed-bucket avoidance:** This is a direct constructive lower-bound /
entanglement-assisted search on `C7⊠²`, not a classical upper-bound proposal.
It does not use or revive any of the closed Buckets 1–37, `POD1C`, the
`T4-SHEARER-TC-1118` line, or single-vertex `P3^⊠d` local-field variance
floors, and it does not touch protected paths or the prior 2026-12-20
tournament.

---

## 8. Reproduction (from this directory; CPU only)

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/calibrate.py

# parallel block-frame sweep by rank
for r in 3 4 5 6 7 8; do
  CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/sweep_blockframe.py --r $r --Ks all --nrand 3 --nwarm 2 --steps 500
done

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/homotopy.py --r 4 --Ks 1,4

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/penalty_sweep.py --r 4 --steps 500

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/aggregate.py
```

`scripts/w11lib.py` contains all definitions, gradients, optimisers and the
`common/c7sq.py` bridge. `scripts/aggregate.py` builds `outputs/summary.json`
from captured logs/JSONs/arrays.

## 9. File map

- `scripts/`: `w11lib.py`, `calibrate.py`, `sweep_blockframe.py`,
  `homotopy.py`, `penalty_sweep.py`, `aggregate.py`.
- `outputs/calibration.json` — exact m=10 calibration, gradient checks,
  consistency checks.
- `outputs/blockframe_sweep_r{3..8}.json` — 66 run records, best by K.
- `outputs/homotopy_r{3..6}.json` — 11 continuation runs with stage tables.
- `outputs/penalty_sweep_r{3..5}.json` — best-by-config penalty summaries.
- `outputs/summary.json` — full aggregated summary, K comparison, normalised
  residuals, rho spectrum, rational check, headline.
- `outputs/logs/` — captured stdout/stderr for calibration, sweeps, homotopy,
  penalty, aggregation.
- `outputs/arrays/` — 78 `.npz` best/saved candidates + 78 `.manifest.json`
  files (shape/dtype/sha256 hashes, `common.verify_ensemble` audits).
- `submission.json` — required machine-readable submission.
