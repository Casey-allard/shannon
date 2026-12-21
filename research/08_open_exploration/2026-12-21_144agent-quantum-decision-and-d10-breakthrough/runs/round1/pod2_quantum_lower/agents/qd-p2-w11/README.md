# qd-p2-w11 — d=10 local-dimension projective and block-frame search

**Agent:** `qd-p2-w11` (Pod 2 quantum lower, Round 1)
**Assignment:** expand the local Hilbert dimension to d=10: (a) rank-one-per-site
projective frames W_i (49 x 10 complex), (b) general PSD block-frame ensembles
with factor rank s=2..10, (c) real vs complex; multi-start Adam / Riemannian
L-BFGS with exact-sum projection; seeds random, clock-shift/DFT, Lovasz-theta
padded to 10, and embeddings of prior r=3..9 arrays.

## Bottom line (honest, numerical only)

- **No m=11 zero-error ensemble, no residual `< 1e-12`, no exact/cyclotomic
  lift, and no `povm_code` certificate was produced.** `alpha*(C7^2) in
  {10,11}` is unchanged. All outputs below are numerical near-candidates /
  diagnostics only.
- The Round-1 wrap-up interrupted the search after the driver validation,
  prior inventory, three audited structured seeds, and a **2-run complex
  rank-one d=10 pilot**. The walk-on preset `rank1_real`, `block_cx`,
  `block_real` and the residual-objective (`R`) polish were implemented but
  **not run** before wrap-up; no results are claimed for them.
- **Best residual among saved audited d=10 arrays:** `3.758598174008964e-4`
  (`outputs/arrays/seed_dft_diag11.npz`), an **unoptimized** complex
  rank-one d=10 partial-Fourier seed (`Fo = 1.5519728323824886`,
  `sum_residual = 2.9143e-16`, `min_eig_beta = -8.66e-18`,
  `min_eig_rho = 0.09999999999999967`; prior `common/c7sq.verify_ensemble`
  agrees to 1e-18). It is ~3.8e8 above the 1e-12 threshold and is NOT a code.
- **Best objective Fo among saved arrays:** `0.11000000000000015`
  (`outputs/arrays/seed_etf_clock.npz`, exact clock-shift harmonic-ETF
  rank-one construction; residual `cross_product_fro_max =
  1.0000000000000135e-3`, `sum = 2.498e-16`, `min_eig_beta = -3.67e-17`,
  `min_eig_rho = 0.09999999999999967`). This reproduces the prior W01
  r=10 rank-one "ETF" best value `(r+1)/r^2 = 0.11`; still NOT a code.
- **Best optimized pilot result (2 random complex rank-one starts, Adam 450 +
  Riemannian L-BFGS 200 each):** `random_cx_s101` residual
  `4.497975621498632e-03` (common verifier `4.497975621498631e-03`),
  `Fo = 0.23914615313746104`, `sum_residual = 3.05e-16`,
  `min_eig_beta = -3.86e-17`, `min_eig_rho = 0.0965696`; second seed
  `random_cx_s102` residual `4.549769653631307e-03`, Fo `0.248415465`.
  Saved as `outputs/arrays/best_rank1_cx.npz`.
- **Prior d=10 reference (read-only, not our production):** the best prior
  r=10 residual found in PRIOR/agents is `1.4903092779553901e-5` (with
  `Fo_trace = 2.0201034669597386`) in
  `r2/lq-p4l-w08/outputs/improved/w07_r10_s2.npz`. Our saved d=10 candidates
  do not beat that reference.

## What was computed

### 1. Engine and validation (`scripts/lib_d10.py`, `scripts/validate_lib.py`)

Exact-sum block-frame parametrisation at Schmidt rank r=10:
`Q_i in C^{49*s x 10}` with `Q_i^*Q_i = I_10` (product Stiefel), `theta in R^10`,
`lam = exp(theta)/||exp(theta)||_2`, `rho = diag(lam^2)`,
`X_i^u = Q_i^u diag(lam)`, `T_i^u = X_i^{u*}X_i^u = beta_i^u = Y_i^u Y_i^{u*}`.
`sum_u beta_i^u = rho` holds by construction for every message.
K=1 is the rank-one-per-site frame `W_i (49 x 10)`; s=10 is the complete
general PSD beta ensemble at Schmidt rank r=10.

Two objectives with analytic gradients were implemented and finite-difference
validated:
- `Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2 = 2 sum_{i<j} sum_{u~v} Tr(T_i^u T_j^v)`
  (`outputs/validation.json`: Fo fast vs dense rel. diff <= 5.6e-15;
  gradient rel. err <= 4.3e-7 over s=1,2,4,10);
- `R = 2 sum_{i<j} sum_{u~v} ||T_i^u T_j^v||_F^2` (sum of squared verifier
  cross residuals; FD gradient rel. err `5.2e-7` at s=2, recorded in
  `outputs/wrapup_checks.json`). Note R != Fo for s=1 when row norms differ;
  both are implemented with gradients.

Optimisers: Adam on product Stiefel x theta (polar retraction, cosine LR) and
Riemannian L-BFGS (two-loop recursion, vector transport, Armijo backtracking).
`scipy L-BFGS-B` was not used directly because the exact-sum manifold is a
product of Stiefel manifolds; the Riemannian L-BFGS is used instead.

### 2. Prior inventory (`scripts/scan_prior.py`, `outputs/prior_inventory.json`)

105 valid prior candidates (round-2 Pod-4 lower arrays with rho+betas and
round-1 rank-one W frames) with r in 3..10 were re-audited with an independent
implementation in `lib_d10.py`; 0 feasible at 1e-12. Best prior residual by r
(reference, read-only): r=3 8.015e-5, r=4 6.435e-5, r=5 3.726e-5,
r=6 4.679e-3, r=7 3.060e-3, r=8 2.125e-3, r=9 1.581e-5, r=10 1.490e-5.
These arrays are used as warm-start embeddings (`seeds_d10.py`).

### 3. Seeds prepared (`scripts/seeds_d10.py`)

- random complex/real Stiefel frames;
- `classical_latin`: exact m=10 classical rank-one frame on a size-10
  independent set of C7⊠C7 (Latin-square directions) plus an 11th message;
- `etf_clock`: exact clock-shift harmonic ETF in C^10 (11 equiangular vectors
  from F11 minus a column, diagonal clock-shift rotations at the 10 independent
  vertices); gives Fo=0.11, residual 1e-3 (saved and audited);
- partial-Fourier / "clock-shift DFT" frames of Z7^2 with 10 characters and
  message unitaries (diagonal 11th-root, diagonal 10th-root, shifts, Haar);
- Weyl-orbit seed `(X^a Z^b)|psi_i>` in C^10;
- Lovasz-theta Gram matrix of C7⊠C7: optimal rank-3 theta representation of
  C7, tensor square rank 9, padded to 10 columns (theta=11.0069157), with
  random-phase and translation seeds (saved/audited phase seed);
- embeddings of prior r=3..9 candidates: rank-one dominant-eigenvector
  projection to K=1, and exact/truncated spectral-factor embeddings into
  block frames s=2..10, plus padded prior W01 rank-one frames r=8,9,10.

### 4. Structured seed audits (single evaluations, no optimization)

From `outputs/arrays/structured_seeds_audit.json` (our audit and prior
`common/c7sq.verify_ensemble` agree):
| seed | Fo | residual_metric | sum_residual | min_eig_beta |
|---|---:|---:|---:|---:|
| `seed_dft_diag11` | 1.5519728324 | **3.7585981740e-04** | 2.91e-16 | -8.66e-18 |
| `seed_theta_phase` | 2.2577654876 | 5.4102050106e-04 | 5.13e-16 | -6.85e-18 |
| `seed_etf_clock` | 0.1100000000 | 1.0000000000e-03 | 2.50e-16 | -3.67e-17 |
All three are PSD (min eig within 1e-16) and exact-sum, but none is a code
(all `feasible_numeric_1e-12 = False`).

## Files and reproduction

All writes are under this agent directory. Prior campaign inputs were
read-only. Every Python command used `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

- `scripts/lib_d10.py` — graph mask, exact-sum frame engine, Fo/R objectives
  and gradients, Adam, Riemannian L-BFGS, residual audit, save/load.
- `scripts/validate_lib.py` — finite-difference validation of Fo gradient and
  Fo fast-vs-dense (`outputs/validation.json`).
- `scripts/seeds_d10.py` — all seed constructors, prior embeddings, theta Gram.
- `scripts/scan_prior.py` — prior inventory (`outputs/prior_inventory.json`,
  `logs/scan_prior.log`).
- `scripts/run_search.py` — multi-start driver with presets `rank1_cx`,
  `rank1_real`, `block_cx`, `block_real` (only `rank1_cx --max-runs 2` was run:
  `outputs/results_rank1_cx.json`).
- `outputs/arrays/best_rank1_cx.npz` (+ manifest) — 2-run pilot best.
- `outputs/arrays/seed_dft_diag11.npz`, `seed_theta_phase.npz`,
  `seed_etf_clock.npz` (+ manifests) — audited structured seeds.
- `outputs/wrapup_checks.json` — R gradient FD check, Fo vs R check, seed
  audits.

Reproduce the saved arrays/audits:
```bash
cd "$(dirname "$0")"
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/validate_lib.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/scan_prior.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_search.py --preset rank1_cx --max-runs 2
```

**Status:** numerical, no witness, no exactness claim. `alpha*(C7^2) in
{10,11}` unchanged. Any future continuation should run the prepared
`rank1_real`, `block_cx` (s=2..10), `block_real` and R-objective residual
polish, and independently re-audit every survivor with the shared verifier
before any exact lift attempt.
