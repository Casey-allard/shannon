# qd-p2-w10 — d=9 local-dimension projective and block-frame search

**Pod:** `pod2_quantum_lower` (Pod 2, Round 1)
**Assignment:** expand the local Hilbert dimension to d=9: (a) rank-one-per-site
projective frames `W_i` (49×9 complex), (b) general PSD block-frame ensembles
with factor rank s=2..9, (c) real vs complex, multi-start L-BFGS-B/Adam, seeds
random / clock-shift-DFT / Lovasz-theta orthogonal representation / prior
d=3..8 embeddings.

## Verdict (numerical only; no overclaim)

- **No m=11 zero-error entanglement-assisted ensemble was found.**
- **0 / 162 saved arrays are feasible at the 1e-12 threshold.**
- Best verified residual metric
  `max(sum_residual, cross_product_fro_max)` is **1.5425671402347783e-05**,
  attained by the analytic **completely depolarising (uniform) POVM**
  `beta_i^u = I_9/441`, `rho = I_9/9` (`outputs/arrays/trivial_uniform_K9.npz`).
  This is an artifact floor, **not** a code.
- Best residual reached from a non-trivial optimised start is
  **1.5432189141648403e-05** (`adam_K9_C_R_random_s0_v0`, factor rank s=9,
  complex, residual-aligned objective R), essentially equal to the uniform
  floor.
- Best optimisation objective value `Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2`
  is **0.12368166891318506** (`adam_K1_C_Fo_m10_s0_v0`, rank-one-per-site
  K=1 complex, m=10 classical + random 11th seed); its official residual metric
  is 1.5987001661225445e-03 (worse than the uniform floor).
- All residuals are ~7 orders of magnitude above 1e-12; no exact Q(zeta7) lift
  was attempted because there is no numerical survivor. `alpha*(C7⊠²)` remains
  in {10, 11}.

## Main results

| quantity | value | candidate |
|---|---:|---|
| best verified residual metric | **1.5425671402347783e-05** | `trivial_uniform_K9` (uniform POVM floor, control) |
| best verified search residual | **1.5432189141648403e-05** | `bestFo_adam_K9_C_R_random_s0_v0` (s=9 complex, R objective) |
| best verified Fo | **0.12368166891318506** | `bestFo_adam_K1_C_Fo_m10_s0_v0` (s=1 complex, Fo objective) |
| best L-BFGS-B Fo | 0.13182975529982083 | `lbfgsb_K1_C_m10_s0` (residual 3.5097e-03) |
| feasible at 1e-12 | **0 / 162** | `outputs/final_verification.json` |

Top residual rows (all from `outputs/final_verification.json`; the
`bestRes_`/`bestFo_` duplicates have identical metrics):

| residual_metric | sum_residual | min eig beta | Fo | candidate |
|---:|---:|---:|---:|---|
| 1.542567e-05 | 0 | +2.2676e-03 | 2.244898 | `trivial_uniform_K9` (uniform control) |
| 1.543219e-05 | 4.44e-16 | +2.2557e-03 | 2.244914 | `bestFo_adam_K9_C_R_random_s0_v0` |
| 1.543963e-05 | 4.58e-16 | +2.24e-03 | 2.2450 | `bestFo_adam_K9_R_R_random_s0_v0` |
| 3.947382e-05 | 3.47e-16 | ~0 | 1.7815 | `bestFo_adam_K5_C_R_random_s0_v0` |
| 4.010431e-05 | 4.16e-16 | ~0 | 1.7984 | `bestFo_adam_K5_R_R_random_s0_v0` |
| 1.598700e-03 | 4.44e-16 | -3.0e-17 | 0.123682 | `bestFo_adam_K1_C_Fo_m10_s0_v0` (best Fo) |

The small negative `min_eig_beta` values (~1e-17) are float64 roundoff in the
PSD factor construction `beta=YY^H`; all ensembles are PSD to numerical
precision. `sum_residual` is ~1e-16 for every exact-sum frame candidate.

## Search coverage (181 recorded runs: 171 Adam + 9 L-BFGS-B + 1 analytic baseline)

- **(a) Rank-one-per-site projective frames K=1, r=9:** complex and real; seeds
  random Haar, DFT/character, Weyl–Heisenberg clock-shift padded to C^9,
  Lovasz-theta orthogonal representation `R^3⊗R^3` (49×9), m=10 classical
  independent-set + random 11th; both Fo and residual-aligned R objectives.
  Best residual 4.4773e-04 (complex R), best Fo 0.123682 (complex m10 seed).
- **(b) General PSD block-frame ensembles at ambient rank r=9 with factor rank
  s=2..9 (K=s, complex & real):** random, DFT, clock-shift, Lovasz, m10, and
  warm start from the factor-rank-2 prior array `lq-p4l-w03/best_r9_s2.npz`.
  Best residuals by K (all objectives, all dtypes): K=1 4.48e-04,
  K=2 1.66e-04, K=3 2.37e-03, K=4 2.66e-03, K=5 3.95e-05,
  K=6 2.67e-03, K=7 2.80e-03, K=8 1.88e-03, K=9 1.5432e-05.
- **(c) Real vs complex:** both explored for every K (except a few R-objective
  runs limited to complex/real subsets). Best overall residual is essentially
  equal: complex 1.543219e-05 vs real 1.543963e-05 at K=9; best Fo complex
  0.123682 vs real 0.124600. No qualitative advantage of complex over real or
  vice versa at d=9.
- **L-BFGS-B:** scipy `L-BFGS-B` on raw `W` with exact-sum quadratic penalty
  `mu*sum_i||W_i^*W_i - Gbar||^2 + mu_tr*(tr Gbar -1)^2`, followed by polar
  exact-sum projection; 9 runs (K=1,2,5,9; complex & real). It reduced Fo but
  was less effective than projected Adam for this geometry; best L-BFGS-B
  residual 3.51e-03, best Fo 0.13183.
- **Prior d=3..8 embeddings:** each PRIOR `best_by_rank` rho/betas array was
  spectrally factored and embedded into r=9 with K=9 (and truncated K=2..8
  embeddings), complex and real, then optimised. Initial residuals reproduce
  the prior values: r=3 8.0154e-05, r=4 6.4350e-05, r=5 3.7258e-05,
  r=6 5.2396e-03, r=7 3.4707e-03, r=8 2.4176e-03. Fo descent generally moved
  these away from low residual because Fo weights inner products differently
  from the official beta-product Frobenius residual.

## Important diagnostic: the uniform-POVM artifact floor

For any rank r, the completely depolarising POVM
`beta_i^u = I_r/(49r)`, `rho = I_r/r` has exact
`cross_product_fro_max = sqrt(r)/(49 r)^2 = 1/(49^2 r^(3/2))` and zero sum
residual. At r=9 this is **1.5425671402347783e-05** (verified numerically with
`common/c7sq.py`, `outputs/trivial_baseline_comparison.json`).

Comparing every PRIOR Round-2 `best_by_rank` rho+betas array with this floor
shows the prior "best" residuals are **not competitive with the trivial mixed
POVM**:

| r | prior best residual | uniform floor 1/(49² r^{3/2}) | prior/floor |
|---:|---:|---:|---:|
| 3 | 8.0154e-05 | 8.0154e-05 | 1.0000 |
| 4 | 6.4350e-05 | 5.2062e-05 | 1.236 |
| 5 | 3.7258e-05 | 3.7252e-05 | 1.0001 |
| 6 | 5.2396e-03 | 2.8339e-05 | 184.9 |
| 7 | 3.4707e-03 | 2.2489e-05 | 154.3 |
| 8 | 2.4176e-03 | 1.8407e-05 | 131.3 |
| 9 | 1.5813e-05 | 1.5426e-05 | 1.025 |
| 10 | 1.4903e-05 | 1.3171e-05 | 1.132 |
| 11 | 1.1931e-05 | 1.1416e-05 | 1.045 |
| 12 | 1.0597e-05 | 1.0019e-05 | 1.058 |
| 16 | 7.1692e-06 | 6.5077e-06 | 1.102 |
| 25 | 4.0337e-06 | 3.3319e-06 | 1.211 |
| 36 | 2.5093e-06 | 1.9282e-06 | 1.301 |

Thus the prior near-candidate basin (including the `w07/w08` r9 s2 "improved"
array, whose betas are full rank with nearly equal eigenvalues) is the uniform
mixed POVM basin, not an approach to an exact code. This explains why polish
efforts stalled ~1e-5..1e-6 away from 1e-12. Our K=9 residual-aligned R
optimisation from random starts converges to the same uniform state
(R `5.7718e-06`, residual `1.5432e-05`). Optimising Fo alone can lower Fo far
below the uniform value (to 0.1237) by concentrating frame mass while worsening
the official beta-product residual (to ~1.6e-3); Fo and the verifier residual
metric are not monotone proxies near this basin.

## Engine and independent verification

- `scripts/frame9.py` implements the exact-sum block-frame manifold
  `W_i = Q_i diag(lam)`, `Q_i^*Q_i=I_9`, `||lam||=1`, so `rho=diag(lam^2)`
  satisfies `sum_u beta_i^u = rho` by construction. It provides analytic
  gradients for Fo and for the residual-aligned energy
  `R = sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2`, Adam on the Stiefel
  product, polar exact-sum projection, penalty-L-BFGS-B, and validated
  random/DFT/clock-shift/Lovasz/m10/prior seed builders.
- `scripts/validate_engine.py` passes: fast vs dense objective (~1e-12),
  finite-difference gradient checks for Fo, R and the L-BFGS-B penalty
  (complex and real), beta-convention consistency with `common/c7sq.py`, all
  seeds orthonormal, exact-sum consistency. Output:
  `outputs/validate_engine.json`.
- All 162 saved `.npz` candidates were independently re-verified with the
  PRIOR read-only shared verifier `PRIOR/common/c7sq.py::verify_ensemble`
  (`scripts/verify_best.py`, `outputs/final_verification.json`): 0 errors,
  0 feasible at 1e-12, identical metrics between `Q,lam` reconstruction and
  stored `rho,betas` (<1e-15).
- Environment: `CUDA_VISIBLE_DEVICES=''`,
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, numpy 2.5.4 /
  scipy 1.18.1; no installs, no git, no subagents, no `__pycache__`.

## Files

Scripts (`scripts/`):
`frame9.py`, `validate_engine.py`, `scan_prior.py`, `analyze_baselines.py`,
`run_search.py`, `rerun_missing.py`, `verify_best.py`, `summarize.py`.

Outputs (`outputs/`):
- `results.jsonl` — 181 run records (init/final Fo, R, residual, metrics).
- `run_tables.json` — per-K and real/complex summaries.
- `final_verification.json` — independent verification of all 162 saved arrays.
- `best_by_config.json`, `summary.json` — best-by-Fo and best-by-residual.
- `prior_scan.json` — audit of 73 PRIOR rho+betas arrays per rank.
- `trivial_baseline_comparison.json` — uniform-floor table and numeric checks.
- `validate_engine.json`, logs `log_*.txt`,
  `errors_main_pass_resolved.log` (20 main-pass seed-bug errors, all re-run
  successfully in `rerun_missing.py`).
- `arrays/` — 162 `.npz` candidates + manifest JSONs. Key arrays:
  `trivial_uniform_K9.npz` (sha256
  `830863b7153f6a8c6a5fb7110dce6bb0bb130a17b018d23595332f04c514ec75`),
  `bestFo_adam_K9_C_R_random_s0_v0.npz` (sha256
  `7c32eb0e3563a70c3f88188e44a6d8679d2f34bb83fc431f5dd6266840a03de1`),
  `bestFo_adam_K1_C_Fo_m10_s0_v0.npz` (sha256
  `9833e600adceab6b41bfd990e6abaf185bea0ca3e9f4634393f937ef764734a5`).

Reproduce (from this directory, with `CUDA_VISIBLE_DEVICES=''` and
`PYTHONDONTWRITEBYTECODE=1`):

```
python3 -B -W error scripts/validate_engine.py
python3 -B -W error scripts/scan_prior.py
python3 -B -W error scripts/analyze_baselines.py
python3 -B -W error scripts/run_search.py --group baseline
for g in k1 k2 k35 k69 rpolish lbfgsb; do python3 -B -W error scripts/run_search.py --group $g; done
python3 -B -W error scripts/rerun_missing.py
python3 -B -W error scripts/verify_best.py
python3 -B -W error scripts/summarize.py
```
