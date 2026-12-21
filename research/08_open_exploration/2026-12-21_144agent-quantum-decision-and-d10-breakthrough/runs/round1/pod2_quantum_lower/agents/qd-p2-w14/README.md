# qd-p2-w14 — General PSD beta factor-rank s / block-frame K search at d=7,8

- **Agent:** `qd-p2-w14` (direct worker in Pod 2, `pod2_quantum_lower`)
- **Assignment:** `General PSD beta factor-rank and block-frame search at d=7,8`
- **Problem:** unrestricted entanglement-assisted zero-error ensemble on
  `C7⊠²` at `m=11`: `rho` (`d×d`, PSD, trace 1), `beta_i^u` PSD `d×d`,
  `Σ_u beta_i^u = rho`, `beta_i^u beta_j^v = 0` for `i≠j`, `u~v`.
- **Status:** numerical exploration only. **No m=11 code or witness was found;
  no residual is below 1e-12; no `povm_code` claim manifest; no exact
  Q(ζ7) lift was attempted or claimed.** The pinned verifier
  `c7sq.verify_ensemble` reports `feasible_numeric_1e-12=False` for every saved
  candidate.

## Headline numeric result

Best numeric candidate over all `(d,s)` in this sweep:

| quantity | value |
|---|---:|
| d, local matrix dimension | **8** |
| s = K, factor rank / block-frame multiplicity | **8** (full general PSD) |
| residual metric `max(sum_residual, cross_product_fro_max)` | **1.9672221264185894e-03** |
| `cross_product_fro_max` | 1.9672221264185894e-03 |
| `sum_residual` | 3.053113337353138e-16 |
| Fo (block-frame objective) | 0.1406254578305587 |
| `min_eig_beta` | −4.568706462005747e-17 |
| `min_eig_rho` | 0.12499766822296815 |
| trace `rho` | 0.9999999999999999 |
| best run | `continue_s7_noise0.001` (`continue_sminus1`), finished by `gd_polish` |
| saved arrays | `outputs/arrays/d8_s8_best.npz` + `.manifest.json` |

Best at d=7: **s=7**, residual metric **2.9218852005685253e-03**,
`cross_product_fro_max` 2.9218852005685253e-03,
`sum_residual` 2.4981156913086133e-16, Fo 0.16326535749627524,
`min_eig_beta` −5.067258107482986e-17, `min_eig_rho` 0.14285661119309406
(`outputs/arrays/d7_s7_best.npz`).

These numbers are ~`10^9` above the `1e-12` numerical-witness threshold and are
numerical near-candidates only. They are also about 40–60× larger than the
prior-campaign r=5 complex best `4.861696596275989e-05` (W05, further polished
to `3.7257820205616254e-05` by W08), i.e. **d=7/8 general block frames are not
competitive with the best lower-rank near-candidates and do not change the
floor**.

## Parametrisation and method

Exact block-frame / factor-rank form used in every run:

```
W_i = Q_i diag(lam),   Q_i in C^{(49*K) x d},   Q_i^* Q_i = I_d,
lam > 0, ||lam||_2 = 1,   rho = diag(lam^2)  (Tr rho = 1),
beta_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*   (rank <= K per vertex),
M_K = M kron ones(K,K),
Fo = 2 sum_{i<j} || M_K o (W_i W_j^*) ||_F^2
   = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v).
```

Here `K=s`; `s=1` is the restricted rank-one-per-site frame ansatz, and
`s=d` is the complete general PSD beta ensemble with `d×d` matrices (every
`beta_i^u` has rank ≤ d, and `rho` can always be diagonalised by a global
basis change absorbed into `Q_i`). `Y_i^u` has shape `(d,s)` with
`beta_i^u = Y_i^u Y_i^{u*}`, and `rho=diag(lam^2)`, `Q_i^*Q_i=I_d` holds
exactly after polar retraction.

**Optimiser:** Adam on `(Stiefel)^11 × positive sphere` with analytic
Riemannian gradient (`factor_engine_ref.objective_grad_fast`, re-verified in
`calibrate_engine.py`), followed by Riemannian projected-gradient Armijo
line-search polish (`engine.gd_polish`). Adam uses either cosine-decayed
learning rate (`lr=0.01` or `0.03`, final ratio `0.01`) or constant lr, and
best-state tracking always recomputes `Fo` at the returned point.

**Multi-start design for each (d,s):**
- 4 `prior_warm` starts: the best prior round-1 r=d candidates (r7:
  `w01_r7_r07_best`, `w11_r7_K4_warm`, `w11_r7_K7_warm`, `w11_r7_K1_warm`;
  r8: `w01_r8_r08_best`, `w01_r8_r08_probe`, `w11_r8_K8_warm`,
  `w11_r8_K4_warm`), projected to factor rank `s` by truncated spectral
  factorisation of each `beta_i^u`;
- 3 `m10_warm` starts: classical m=10 independent-set rank-one-per-outcome
  code in block layer 0 plus a Haar-random 11th message and small noise in
  extra factor rows;
- 3 `random` Haar-complex starts (1200 Adam steps, cosine/const lr);
- 2 `continue_sminus1` starts (for s≥2): the saved best `(d,s−1)` frame embedded
  into `K=s` with `1e-3` or `5e-2` noise in the new factor rows, then 700 Adam
  steps.

Total: **176 optimisation runs** (10 at s=1 per d, 12 for each s≥2;
82 at d=7, 94 at d=8), wall time ~868 s with 7 single-threaded workers.
Each run logs initial Fo, Adam best Fo, GD-polished best Fo, residual metric,
PSD eigenvalues and timing to `outputs/runs.jsonl` and
`outputs/sweep_summary.json`.

## Calibration / code validation (`outputs/audit/calibration.json`)

- `engine.fast_residuals` matches the shared `c7sq.verify_ensemble` on random
  frames at `(d,s) = (7,2),(8,4),(7,7)`: sum residual difference 0.0, cross
  difference ≤ 2.8e-20.
- `Fo_fast == Fo_dense == 2Σ_{i<j}Σ_{u~v}Tr(beta_i^u beta_j^v)` within
  4.44e-16 at `(d,s)=(7,2)` and `(8,8)`.
- Directional finite-difference gradient check: relative error 3.5e-10 (Q
  projected direction) and 1.7e-11 (lam).
- Warm conversion at `s=d` is lossless: prior `w01_r8_r08_best` metric
  0.002124842202657955 → converted 0.002124842202657957, Q orthogonality
  error 3.4e-15.
- Prior r=7,8 candidates were independently re-audited in
  `outputs/audit/prior_r7_r8_audit.json` (20 entries; prior best r7
  `3.0597e-03`, prior best r8 `2.1248e-03`).

## Best residual per (d,s)

All values were independently recomputed by `final_audit.py` from the saved
`.npz` arrays with `c7sq.verify_ensemble`; manifest SHA-256 hashes match and
the frame `(Q,lam)` reconstructs the saved `rho,betas` with error 0.0. All 15
candidates have `min_eig_beta ≥ −5.83e-17` (PSD to machine roundoff),
`min_eig_rho ≥ 0.12499`, `sum_residual ≤ 4.44e-16`, `abs(Tr rho−1) ≤ 7e-16`, and
`feasible_numeric_1e-12=False`.

### d = 7

| s | best Fo | residual metric = cross | sum_residual | min_eig_beta | best run |
|---:|---:|---:|---:|---:|---|
| 1 | 0.16326773 | 2.958638e-03 | 3.05e-16 | −5.02e-17 | prior_warm: `w11_r7_K4_warm` |
| 2 | 0.16326751 | 2.954061e-03 | 3.61e-16 | −5.31e-17 | continue_s1_noise0.001 |
| 3 | 0.16326750 | 2.951356e-03 | 3.89e-16 | −3.36e-17 | continue_s2_noise0.001 |
| 4 | 0.16326750 | 2.949540e-03 | 3.89e-16 | −5.83e-17 | continue_s3_noise0.001 |
| 5 | 0.16326641 | 2.940040e-03 | 3.05e-16 | −2.83e-17 | m10_seed9155 |
| 6 | 0.16326542 | 2.925777e-03 | 3.05e-16 | −2.79e-17 | continue_s5_noise0.001 |
| 7 | 0.16326536 | 2.921885e-03 | 2.50e-16 | −5.07e-17 | continue_s6_noise0.001 |

### d = 8

| s | best Fo | residual metric = cross | sum_residual | min_eig_beta | best run |
|---:|---:|---:|---:|---:|---|
| 1 | 0.14063255 | 2.012069e-03 | 3.47e-16 | −4.35e-17 | prior_warm: `w11_r8_K8_warm` |
| 2 | 0.14062841 | 1.996023e-03 | 3.19e-16 | −3.82e-17 | continue_s1_noise0.001 |
| 3 | 0.14062766 | 1.985681e-03 | 4.44e-16 | −4.31e-17 | continue_s2_noise0.001 |
| 4 | 0.14062693 | 1.980817e-03 | 3.33e-16 | −2.80e-17 | continue_s3_noise0.001 |
| 5 | 0.14062652 | 1.977890e-03 | 3.61e-16 | −3.49e-17 | continue_s4_noise0.001 |
| 6 | 0.14062622 | 1.975103e-03 | 3.33e-16 | −4.49e-17 | continue_s5_noise0.001 |
| 7 | 0.14062588 | 1.971275e-03 | 3.75e-16 | −3.00e-17 | continue_s6_noise0.001 |
| 8 | 0.14062546 | 1.967222e-03 | 3.05e-16 | −4.57e-17 | continue_s7_noise0.001 |

## Does increasing s at fixed d reduce the floor?

**No meaningful reduction.** Increasing the per-site factor rank / block-frame
multiplicity from rank-one `s=1` to the complete general PSD `s=d` gives only
a tiny monotone refinement inside the same local-minimum basin:

| d | s=1 metric | s=d metric | relative change | Fo(s=1) | Fo(s=d) | Fo relative change |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 2.958638e-03 | 2.921885e-03 | **−1.24%** | 0.16326773 | 0.16326536 | −0.00145% |
| 8 | 2.012069e-03 | 1.967222e-03 | **−2.23%** | 0.14063255 | 0.14062546 | −0.00504% |

The residual metric (largest cross-product Frobenius norm over confusable
pairs) decreases slightly; the smooth objective `Fo` is essentially unchanged
(< 0.006%). Warm prior starts at every `s` converge to the same `Fo` floor
(~0.163268 at d=7, ~0.140633 at d=8), and the `continue_sminus1` chain only
shaves the last ~1–2% off the max cross norm. Random Haar starts remain far
above the floor (best random Fo 0.301 at d=7, 0.233 at d=8 after 1200 steps)
and do not find a new zero-residual basin. Hence:

- Full general PSD `beta` ensembles at d=7,8 (`s=d`) do not lower the floor
  beyond the rank-one frame floor in any substantive way;
- no d=7/8 candidate approaches the 1e-12 witness threshold (all ≥ 1.96e-3,
  about 2×10^9 times above it);
- the floor is ~40–60× worse than the prior r=5 candidate
  (`4.861696596275989e-05`; polished `3.7257820205616254e-05`), so higher
  matrix dimension / general PSD per-site rank at d=7,8 did not rescue the
  m=11 lower construction.

Consequently `10 <= alpha*(C7⊠²) <= 11` is unchanged; this work supplies no
m=11 code and no exact certificate. Any future candidate below 1e-12 would
still need an exact algebraic/cyclotomic Q(ζ7) lift.

## Files / evidence

All paths relative to this agent directory
`runs/round1/pod2_quantum_lower/agents/qd-p2-w14/`:

- Scripts (`scripts/`):
  - `c7sq.py` — exact copy of prior shared definitions (read-only reference);
  - `factor_engine_ref.py` — exact copy of prior validated block-frame engine;
  - `engine.py` — wrapper/extension: consistent Adam, GD polish, warm
    conversions, m10/random starts, metrics;
  - `run_sweep.py` — 176-run multi-start sweep (writes incrementally);
  - `calibrate_engine.py` — objective/gradient/residual calibration;
  - `audit_prior.py` — audit of prior round-1 r=7,8 arrays;
  - `analyze_results.py` — per-(d,s) leaderboard and floor comparisons;
  - `final_audit.py` — independent re-verification of all 15 saved candidates.
- Outputs (`outputs/`):
  - `sweep_summary.json` — full 176-run summary + best per (d,s);
  - `runs.jsonl` — one JSON record per optimisation run;
  - `tables.md`, `analysis_summary.json` — leaderboard tables;
  - `arrays/d{7,8}_s{s}_best.npz` + `...manifest.json` (15 candidates, rho and
    betas, `verify_ensemble` result, hashes);
  - `arrays/frames/d{7,8}_s{s}_frame.npz` + `.manifest.json` (Q, lam, Y);
  - `audit/calibration.json`, `audit/prior_r7_r8_audit.json`,
    `audit/final_audit.json`, `audit/floor_comparison.json`;
  - `logs/run_sweep.log`, `logs/run_sweep.stdout`.

**Honesty statement:** every claim above is numerical and reproducible with
`CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No candidate is a code, no residual is below 1e-12, no PSD/orthogonality
failure was hidden, and no exact certificate is claimed.
