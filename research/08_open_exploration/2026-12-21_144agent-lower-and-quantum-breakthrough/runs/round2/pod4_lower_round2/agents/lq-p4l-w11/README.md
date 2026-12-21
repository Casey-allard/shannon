# W11 — Round 2 (R2-6): homotopy/continuation and smooth-penalty high-precision polish

**Agent:** `lq-p4l-w11` (Pod 4 Lower, seat 12, Round 2)  
**Order:** R2-6, shared task `task-33`, tree `tree-cf3b9aaf4be9b9c1`  
**Status:** **numerical / checked_noncertificate controls only** — no m=11 witness
with all residuals `< 1e-12`; **no `povm_code` manifest created**.  
**Bottom line:** Short L-BFGS-B exact-sum POVM polish improved the best round-1
W05 r=5 absolute cross residual `4.8617e-5 -> 4.85049e-5` (tiny) and, much more
notably, the W02 r=3 uniform PGD candidate `7.13995e-4 -> 8.0154e-5` (~8.9x
improvement) with `sum_residual ~1e-15`. A short general-K (`K=r`) block-frame
continuation from round-1 W11 best arrays improved every r=3..8 slightly
(r=8: `Fo 0.141352 -> 0.141130`, `cross 2.5625e-3 -> 2.4176e-3`). All saved
candidates still fail the `<1e-12` bar; `common.verify_ensemble` reports
`feasible_numeric_1e-12 = False` on all 15 saved manifests.

All writes are confined to this Round-2 agent directory. Round-1 artifacts were
read-only inputs. Every Python command used `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git, no installs,
no new spawn. **Work stopped at the lead's Round-2 wrap-up directive**; items
not completed are listed honestly in §5.

---

## 1. What was implemented

Scripts in `scripts/`:

- `w11lib.py` — copied Round-1 W11 library (round2 common path), general-K
  block-frame `Fo` objective/gradients, Adam on product of Stiefel manifolds,
  `beta_metrics`, JSON/hash helpers.
- `w05_searchlib.py` — copied read-only Round-1 W05 library: exact-sum general
  POVM parametrisation `X_i^u = L_i^u L_i^{u*}`, `S_i = sum_u X_i^u`,
  `A_i^u = S_i^{-1/2} X_i^u S_i^{-1/2}` (PSD and exact `sum_u A_i^u = I` by
  construction), Cholesky packing, W05 `O_A` gradient/backprop.
- `r2lib.py` — new Round-2 helpers:
  - `beta_to_A_diag` (unitary rotate rho to diagonal, `A = rho^{-1/2} beta rho^{-1/2}`,
    whitening fallback) and `beta_to_blockframe` (spectral factorisation of
    general PSD beta into `K=r` block-frame rows; exact-sum Q with `Q^*Q=I_r`);
  - `povm_objective_grad` in the exact-sum POVM parametrisation with analytic
    gradients for three objectives:
    - `A` = W05 `O_A = 2 sum_{i<j,u~v} ||A_i^u rho A_j^v||_F^2`;
    - `beta2` = `sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2` (verifier-type cross residual);
    - `trace` = `2 sum_{i<j,u~v} Tr(beta_i^u beta_j^v)` (block-frame Fo);
  - IRLS pair-weight helper `make_weights_from_beta` (implemented; weighted
    continuation beyond unweighted objectives was not run before wrap-up);
  - independent audit/save helpers using Round-2 `common/c7sq.py`.
- `audit_sources.py` — reads round-1 source candidates and records
  `common.verify_ensemble` + scale-free normalised cross residuals.
- `polish_lbfgs.py` — short L-BFGS-B polish (`ftol=1e-16`, `gtol=1e-11`,
  `maxcor=30..40`) from W05 r=5, W05 r=4 real, W02 r=3 uniform/free candidates,
  with objectives `A`, `beta2`, `trace`; saves improved candidates+manifests.
- `polish_blockframe_r2.py` — general-K `K=r` block-frame continuation from
  round-1 W11 best arrays r=3..8 (Q recovered as `sqrt(A_i^u)`, theta from
  `rho`), plus converted W05 r5 / W02 r3 warm starts and W07 r=9..12 conversion
  diagnostics.
- `aggregate_r2.py` — builds `outputs/summary.json` from captured JSONs and
  manifests.
- `calibration`-style checks were inherited from Round 1 (analytic gradients
  finite-difference validated there); Round-2 `r2lib` objectives were exercised
  in the short L-BFGS runs below with monotone decrease and independent
  `common.verify_ensemble` audit after every step.

**Exact-block-frame note:** `K=r` (rows per site) is complete for general PSD
beta at Schmidt rank r; `K=1` is the old one-vector-per-site restriction. Saved
Round-1 W11 arrays carry `A` (effects) and `rho`; `Q_i^u = sqrt(A_i^u)` gives a
valid `K=r` block frame with `Q^*Q=I_r` (verified `qerr <= 3.6e-15`).

---

## 2. Baseline reproduction / source audit (`outputs/source_audit.json`)

All re-audited with Round-2 `common/c7sq.py` (`verify_ensemble`, tol 1e-12):

| source | r | sum residual | cross_product_fro_max | normalised cross max | Fo_trace | feasible<1e-12 |
|---|---:|---:|---:|---:|---:|:---:|
| W05 `povm_5_cplx_best` | 5 | 6.67e-16 | **4.86170e-05** | 0.5297 | 4.4389 | False |
| W05 `povm_4_real_best` | 4 | 7.22e-16 | 6.45212e-05 | 0.5775 | 5.3735 | False |
| W05 `povm_3_cplx_best` | 3 | 8.89e-16 | 9.61860e-05 | 0.7012 | 6.5968 | False |
| W02 `pgd_r3_uniform_s0` | 3 | 1.67e-16 | 7.13995e-04 | 0.9175 | 6.4701 | False |
| W02 `pgd_r3_free_s0` | 3 | 3.89e-16 | 7.75233e-04 | 0.9471 | 6.6572 | False |
| W11 `blockframe_r8_K4_warm` | 8 | 2.78e-16 | 2.56246e-03 | 0.8524 | 0.14135 | False |
| W11 `blockframe_r3_K3_warm` | 3 | 4.44e-16 | 3.71826e-02 | 0.9865 | 0.44445 | False |
| W11 `blockframe_r5_K5_warm` | 5 | 3.33e-16 | 8.61119e-03 | 0.9263 | 0.24013 | False |

These reproduce the round-1 numbers. Note the absolute cross residual and
`Fo_trace` rank candidates differently (W05 small absolute cross but large
trace overlap/small normalised angle; W11 small Fo but larger absolute cross).
Neither is near 1e-12.

---

## 3. L-BFGS-B polish results (`outputs/lbfgs_results.json`, `outputs/logs/polish_lbfgs.log`)

Short bounded runs (maxiter 25–70, maxfun 100–260) in the exact-sum POVM
parametrisation; after optimisation arrays are converted to `rho`, `beta`,
and independently verified by `common.verify_ensemble`.

| source | r | objective | O start → end | cross before → after | sum residual | Fo_trace after | norm cross |
|---|---:|---|---:|---:|---:|---:|---:|
| W05 r5 | 5 | `A` | 2.0065e-3 → 2.0043e-3 | 4.8617e-5 → **4.85049e-5** | 3.61e-16 | 4.44095 | 0.5302 |
| W05 r5 | 5 | `beta2` | 5.0465e-5 → 4.1106e-5 | 4.8617e-5 → 6.0196e-5 | 5.83e-16 | 4.0375 | 0.5422 |
| W05 r5 | 5 | `trace` | 4.4410 → 1.8060 | 4.8617e-5 → 1.5533e-1 | 7.22e-16 | 1.8060 | 1.0 |
| W02 r3 uniform | 3 | `A` | 4.8399e-3 → 2.8050e-3 | 7.1399e-4 → **8.0156e-5** | 5.55e-16 | 6.73469 | 0.5774 |
| W02 r3 uniform | 3 | `beta2` | 1.5583e-4 → 1.5583e-4 | → 8.0154e-5 | 9.44e-16 | 6.73469 | 0.5774 |
| W02 r3 uniform | 3 | `trace` | 6.7347 → 6.7347 | → 8.0154e-5 | 7.77e-16 | 6.73469 | 0.5774 |
| W02 r3 free | 3 | `A` | 1.0844e-2 → 2.9501e-3 | 7.7523e-4 → 9.2696e-5 | 7.22e-16 | 6.74039 | 0.7059 |
| W02 r3 free | 3 | `beta2` | 1.6464e-4 → 1.6031e-4 | → **9.0126e-5** | 6.11e-16 | 6.73249 | 0.7053 |
| W02 r3 free | 3 | `trace` | 6.7325 → 2.0989 | → 9.4688e-2 | 5.00e-16 | 2.0989 | 1.0 |
| W05 r4 real | 4 | `A` | 2.4230e-3 → 2.4113e-3 | 6.4521e-5 → **6.4350e-5** | 5.55e-16 | 5.35940 | 0.5774 |
| W05 r4 real | 4 | `beta2` | 8.7965e-5 → 7.5700e-5 | → 7.0526e-5 | 3.89e-16 | 5.0734 | 0.5775 |
| W05 r4 real | 4 | `trace` | 5.3594 → 4.9414 | → 1.1930e-2 | 7.22e-16 | 4.9414 | 0.9968 |

**Interpretation:** `O_A` is the best objective for preserving the small
absolute cross residual (W05 r5 tiny improvement; W02 r3 uniform large
improvement 8.9x). `beta2` lowers its own sum-of-squares but can increase the
max residual (concentrates error); `trace` (block-frame Fo) sharply lowers
`Fo_trace` but drives one pair to the dominant overlap (`normalised cross -> 1`).
This is a genuine objective-mismatch finding: `Fo` and `trace` are not good
proxies for the `1e-12` max-product verifier residual. Weighted IRLS
continuation to focus worst pairs was implemented in `r2lib` but not run due
to wrap-up.

Saved improved candidates (manifests + independent audit in `outputs/arrays/`):

- `r2_lbfgs_w05_r5_best_A` — best overall absolute cross
  `cross = 4.850488928623218e-05`, sum `3.61e-16`, `min_eig_beta` from manifest
  > -1e-12; `feasible_numeric_1e-12 = False`.
- `r2_lbfgs_w02_r3_uniform_A` / `_beta2` / `_trace` — cross `8.0154e-05`
  (from `7.13995e-4`).
- `r2_lbfgs_w02_r3_free_beta2` (cross `9.0126e-05`), `_A` (9.2696e-05).
- `r2_lbfgs_w05_r4_real_A` (cross `6.4350e-05`).

---

## 4. Block-frame K=r continuation polish (`outputs/blockframe_results.json`, `outputs/logs/polish_blockframe.log`)

Short Adam continuation (lr `0.003 -> 1e-6`, 140–260 steps) from round-1 W11
best arrays, recovered as `K=r` block frames (`Q = sqrt(A)`):

| r | source prefix (round1 W11) | Fo before → after | cross before → after | sum residual | saved R2 prefix |
|---:|---|---:|---:|---:|---|
| 3 | blockframe_r3_K3_warm_seed20265021 | 0.444449 → **0.444447** | 3.7183e-2 → 3.7147e-2 | 6.66e-16 | `r2_blockframe_r3_best` |
| 4 | blockframe_r4_K2_warm_seed20265921 | 0.312526 → **0.312520** | 1.5866e-2 → 1.5809e-2 | 5.00e-16 | `r2_blockframe_r4_best` |
| 5 | blockframe_r5_K5_warm_seed20267221 | 0.240128 → **0.240068** | 8.6112e-3 → 8.3975e-3 | 9.44e-16 | `r2_blockframe_r5_best` |
| 6 | blockframe_r6_K2_warm_seed20267921 | 0.195026 → **0.194724** | 5.2821e-3 → 5.2396e-3 | 4.16e-16 | `r2_blockframe_r6_best` |
| 7 | blockframe_r7_K7_warm_seed20269421 | 0.163713 → **0.163481** | 3.6370e-3 → 3.4707e-3 | 3.05e-16 | `r2_blockframe_r7_best` |
| 8 | blockframe_r8_K4_warm_seed20270121 | 0.141352 → **0.141130** | 2.5625e-3 → 2.4176e-3 | 3.33e-16 | `r2_blockframe_r8_best` |

All `K=r` Q orthogonality errors before/after are `~3e-15` or smaller; every
saved candidate audited with `common.verify_ensemble` (`feasible_numeric_1e-12
= False`). Improvements are real but small (Fo −0.004% to −0.16%; cross −0.5%
to −4.6% at r7/r8), and r=8 remains at Fo 0.141 / cross 2.42e-3.

**Warm-start transfers from general-beta candidates:**
- W05 r5 beta -> `K=r` block frame (exact conversion, Q error ~3e-15): starting
  block-frame Fo `4.4389`; 100 Adam steps -> `4.00826`, but absolute cross
  **worsened** `4.8617e-5 -> 1.4973e-4` (normalised overlap high); saved as
  `r2_blockframe_w05_r5_best_best` for the record, not an improvement in the
  verifier metric.
- W02 r3 uniform beta -> block frame: Fo `6.47013 -> 5.3955`, cross worsened
  `7.1399e-4 -> 3.0437e-3`; saved as `r2_blockframe_w02_r3_uniform_best` as
  control. Again Fo minimisation does not track the common residual.

**High-rank transfer r=9..16:** Round-1 W07 s=2 arrays were read and converted
diagnostically; `Y Y^*` does **not** sum to their stored `rho` (sum residual
~0.899–0.922 across r=9..12), so direct beta->block-frame transfer was rejected
rather than treating them as exact ensembles. Thus r=9..16 continuation was
**not completed** before the Round-2 wrap-up; no r=9..16 candidates are claimed.
GNS r=16 extraction/polish (assigned to W06 / optional for W11) was likewise
not run. These are the honest uncompleted items.

---

## 5. Uncompleted / unclaimed

- Long augmented-Lagrangian / IRLS weighted penalty continuation beyond the
  bounded L-BFGS-B runs and short block-frame continuations was **not run**
  (lead wrap-up). `r2lib.make_weights_from_beta` and weighted `povm_objective_grad`
  are implemented for a future continuation.
- r=9..16 general block-frame transfer/polish was **not completed**; W07 s=2
  arrays rejected as direct transfer due to `sum(Y Y^*) != rho`.
- GNS r=16 was not regenerated or polished by W11 (W06 scope).
- No candidate reaches `<1e-12`; **no `povm_code` manifest** was created and
  no exactness/corridor claim is made. `alpha*(C7⊠²) in {10,11}` is unchanged.

---

## 6. Files (all under this agent dir)

- `README.md`, `submission.json`
- `scripts/w11lib.py`, `scripts/w05_searchlib.py`, `scripts/r2lib.py`,
  `scripts/audit_sources.py`, `scripts/polish_lbfgs.py`,
  `scripts/polish_blockframe_r2.py`, `scripts/aggregate_r2.py`
- `outputs/source_audit.json`, `outputs/lbfgs_results.json`,
  `outputs/blockframe_results.json`, `outputs/summary.json`
- `outputs/logs/audit_sources.log`, `polish_lbfgs.log`, `polish_lbfgs.out`,
  `polish_blockframe.log`, `polish_blockframe.out`, `aggregate_r2.log`
- `outputs/arrays/`: 15 `.npz` + 15 `.manifest.json` (sha256 shape/dtype hashes,
  `common.verify_ensemble` audits; all `feasible_numeric_1e-12 = False`).

Reproduce (short, deterministic, CPU only):

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_sources.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/polish_lbfgs.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/polish_blockframe_r2.py
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/aggregate_r2.py
```

**Falsifier:** any explicit m=11 ensemble with all residuals `< 1e-12`
(Hermiticity/PSD 1e-9, completeness 1e-9, Gram/orthogonality 1e-12, trace 1)
verified independently via `common.verify_ensemble`/shared verifier; none was
found.

**Closed-bucket avoidance:** direct entanglement-assisted POVM construction
search on `C7⊠²` only; no closed Bucket 1–37, POD1C, `T4-SHEARER-TC-1118`, or
`P3^⊠d` local-field floor is used; no protected path or other pod/round-1 file
was modified.
