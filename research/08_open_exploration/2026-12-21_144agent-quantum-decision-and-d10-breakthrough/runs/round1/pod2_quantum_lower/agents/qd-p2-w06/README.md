# qd-p2-w06 — d=7 rank-one-per-site projective-frame search (Pod 2, Round 1)

**Agent:** `qd-p2-w06` · **Pod:** `pod2_quantum_lower` · **Assignment:** d=7 unrestricted rank-one projective frame search
**No subagents were spawned.** All writes are confined to this agent directory.

## Headline (honest)

**No m=11 code and no numerical witness: 0/104 runs reach the `<1e-12` residual threshold.**
For the d=7 (r=7) rank-one-per-site projective-frame ansatz on `C7⊠²`, complex mode:

- **Best Frobenius objective:** `Fo = 0.16326530612248488` = **8/49 + 3.6e-14** at `lam = 1/√7`
  (uniform), achieved by `d7c_pad_prior7` (warm start from prior W01 r=7, 1205 L-BFGS-B
  iterations, `grad_norm_inf = 9.95e-9`), with `verify_ensemble` **residual metric
  `2.9154564430362963e-03`** (cross-product max; sum residual `5.27e-16`,
  min eig rho `+0.142857`, min eig beta `-5.62e-17`). This improves the prior rank-one
  r=7 frame Fo `0.16327771956270165` to the exact rational 8/49.
- **Best residual metric:** `4.1649312786338989e-04` = **1/2401** (cross-product max;
  sum residual `0`), from `d7c_color_shift_s0` (one-hot proper-colouring/clock-shift
  frame, uniform `lam=1/√7`, min eig rho `+0.142857`, min eig beta `0`). Tied at the
  same 1/2401 value: `d7c_dft_none_s2`, `d7c_dft_linear_phase_s0`,
  `d7c_dft_random_phase_s1`, `d7c_weyl_basis_s0`.
- Real d=7: best Fo `0.16372795274793298` (`d7r_pad_prior7`, residual `3.5975e-03`);
  best residual `4.1649312786338989e-04` = 1/2401 (`d7r_color_shift_s0`, tied with
  `d7r_color_shift_s4`). Complex beats real on Fo by ~0.28%, ties on best residual.
- **PSD:** all saved/evaluated candidates have numerically PSD `beta_i^u` and `rho`
  (worst min eig beta `-5.8e-17`, i.e. roundoff; rho strictly positive). The frame
  constraint `W_i^H W_i = diag(lam^2)` holds exactly at every iterate by construction
  (`sum_u beta_i^u = rho` residual ≤ c. 4e-15, typical 1e-16 or 0).

**Restriction / no overclaim.** This is a genuine *rank-one-per-site* ansatz
`beta_i^u = w_i^u (w_i^u)^H`; general unrestricted PSD ensembles allow `beta_i^u`
of rank > 1 at a site and are NOT covered by this search. The best d=7 rank-one
residual `4.16e-4` is still ~8.8× above the prior unrestricted-POVM r=5 lead
(`4.742e-5` saved; `4.706e-5` observed) and ~13× above the corrected site-dependent
GNS `Gc` r=16 lead (`3.2636e-5`), and ~165× above the best prior polished PSD
r=36 candidate (`2.5093e-6`) — all are far above 1e-12. **`alpha*(C7⊠²) ∈ {10,11}` is
unchanged; no `povm_code` manifest and no exact Q(zeta7) lift is claimed.**

## Method

Ansatz / exact constraint handling (`scripts/frame_engine.py`):

- `W_i` is 49×r complex, rows `w_i^u`; `beta_i^u = w_i^u (w_i^u)^H`.
- Exact frame parametrisation: `W_i = Q_i diag(lam)`, `Q_i^H Q_i = I_r`, `lam>0`,
  `sum_a lam_a^2 = 1`, so `sum_u beta_i^u = diag(lam^2) = rho` for every message
  *exactly* at every iterate. The diagonal-rho gauge is WLOG for the rank-one ansatz
  because `W_i -> W_i U` (unitary U) leaves `W_i W_j^H` invariant.
- `Q_i = A_i (A_i^H A_i)^{-1/2}` (polar factor of unconstrained `A_i`), `lam` from
  logits `t` via `lam = exp(t)/||exp(t)||_2`; analytic gradient through the polar
  factor (complex and real) was validated against central finite differences
  (max relative error 2.6e-6..8.0e-6 in `frame_engine.check_gradient`, r=2,3).
- Objective `Fo = 2 Σ_{i<j} || M ∘ (W_i W_j^H) ||_F^2` with `M` = 49×49 closed-neighbourhood
  confusability mask (441 ordered confusable pairs, 196 edges), identical to
  `PRIOR/common/c7sq.py`. `rho,betas` are always re-evaluated by the independent
  `c7sq.frame_to_betas` + `c7sq.verify_ensemble`; an additional standalone direct-loop
  audit recomputes all residuals (see below).
- Optimiser: two-stage SciPy L-BFGS-B with analytic gradients (`maxcor` 30/50, ftol
  1e-15/1e-16). Riemannian projected-Adam and message-block alternating helpers are
  implemented in the engine for diagnostics, but the reported production runs are
  L-BFGS-B.

Seeds (`scripts/seeds.py`):

1. **Random complex/real frames** (Haar-like Gaussian `A`, uniform / random / rank-k
   `lam`): 23 complex + 12 real runs at r=7.
2. **Structured proper-colouring / clock-shift** (`c(x,y)=(x+2y) mod 7` is a proper
   7-colouring of `C7⊠²`, each class an independent set of size 7): shift / random
   permutation / phase variants, complex and real.
3. **Heisenberg/Weyl clock-shift orbit in C^7**:
   `w_i^{(a,b)} = X^a Z^b φ_i / 7` gives `rho = I_7/7` for any unit `φ_i`; basis,
   random and mixed (basis+Fourier) `φ_i` variants. Structural limitation: at a
   same vertex `u=v`, zero cross product forces `φ_i ⊥ φ_j`, so a single pure
   Weyl orbit supports at most 7 mutually orthogonal messages (not 11); the seed is
   still used as a starting point.
4. **DFT/clock-shift colour seeds** (7-point DFT columns with linear/random/no phases).
5. **Eigenvectors of M seeds**: top-7, bottom-7, middle-7, spread-7 and random-7
   eigenvectors of the 49×49 mask `M`, with diagonal-phase / DFT / random-unitary
   mixing.
6. **Padded prior rank-one frames** from prior W01 `r=3,5,7` best frames, completed
   to 7 orthonormal columns by QR/Gram-Schmidt with small `lam` on new directions.
7. **Leading-eigenvector compression of prior general-POVM arrays** (r=3,5,7
   complex/real W05 arrays) used as additional warm starts.

Calibration was run in the same engine at r=5 and r=6 (complex and real), with the
natural `(r+1)/r²` behaviour reproduced (see below).

## Leaderboard (all independently re-verified; full JSON in `outputs/leaderboard.json`)

The two metrics are distinct: `Fo = 2 Σ_{i<j} ||M ∘ W_i W_j^H||_F^2` vs
`residual_metric = max(sum_residual, cross_product_fro_max)` with
`cross_product_fro_max = max_{i<j, u~v} ||beta_i^u beta_j^v||_F`. For rank-one
`beta`, `||beta_i^u beta_j^v||_F = ||w_i^u|| ||w_j^v|| |(w_i^u)^H w_j^v|`.
Step-structured one-hot frames have larger Fo but a sparser/attained max residual
(1/2401), whereas the Fo-minimising sparse independent-set frame has smaller Fo but
larger cross max (2.9e-3).

| group | runs | best Fo (candidate) | residual at best Fo | best residual (candidate) | Fo there | min eig rho | min eig beta |
|---|---:|---|---:|---|---:|---:|---:|
| **d7 complex** | 54 | **0.16326530612248488 = 8/49** (`d7c_pad_prior7`) | 2.915456e-03 | **4.164931e-04 = 1/2401** (`d7c_color_shift_s0`) | 2.97959 | +1.43e-01 | 0 / -5.6e-17 |
| **d7 real** | 31 | **0.16372795274793298** (`d7r_pad_prior7`) | 3.597541e-03 | **4.164931e-04 = 1/2401** (`d7r_color_shift_s0`) | 2.97959 | +1.43e-01 | 0 |
| d6 complex (cal) | 7 | **0.194444444444 = 7/36** (`q_d6c_pad_prior6`) | 4.629633e-03 | 4.465008e-04 (`q_d6c_eig_top_phase`) | 2.26552 | +1.67e-01 | -5.4e-17 / -7.1e-18 |
| d6 real (cal) | 3 | 0.197107751819 (`q_d6r_pad_prior6`) | 6.767321e-03 | 5.761466e-04 (`q_d6r_color_shift`) | 3.40843 | +1.66e-01 | -4.0e-17 / 0 |
| d5 complex (cal) | 6 | **0.24 = 6/25** (`q_d5c_pad_prior5`) | 8.000003e-03 | 4.568701e-04 (`q_d5c_eig_top_phase`) | 2.73939 | +2.00e-01 | -5.8e-17 / -4.5e-18 |
| d5 real (cal) | 3 | 0.241824059967 (`q_d5r_pad_prior5`) | 1.008674e-02 | 8.256029e-04 (`q_d5r_color_shift`) | 3.96520 | +1.99e-01 | -5.8e-17 / 0 |

For every group: `feasible_numeric_1e-12 = false` for all runs. Per-family bests are
in `outputs/leaderboard.json` (`groups.<g>.by_seed_family`), including:
- d7 complex: random best Fo 0.261386 (23 runs); coloring best Fo 2.81612; dft best
  Fo 2.91545; eig_M best Fo 0.206754; pad_prior best Fo 0.1632653; povm-compressed
  best Fo 0.284342; weyl best Fo 0.293528. Best residuals by family: coloring/dft/
  weyl 4.1649e-4 = 1/2401; eig_M `eig_middle7_dft` 4.164933e-4 (slightly above
  1/2401); pad_prior 2.9155e-3; povm 1.0877e-2; random 7.9141e-3.
- d7 real: random best Fo 0.274844 (12 runs); coloring best Fo 2.86174; eig_M best
  Fo 0.286903; pad_prior best Fo 0.163728. Best residual coloring 4.1649e-4.
- d5/d6 families are listed in the JSON.

### Independent re-verification (`scripts/finalize.py`, `outputs/audit/independent_audit.json`)

For the top-4 candidates of every group (24 candidate audits) a fresh process:
1. loads the saved `Q,lam` array from `outputs/runs/arrays/<name>.npz`;
2. checks `Q_i^H Q_i = I_r` (isometry error ≤ ~2e-15) and `W = Q diag(lam)`;
3. recomputes `rho`, `betas`, `sum_residual`, `cross_product_fro_max` (all 441
   confusable ordered pairs × all 55 message pairs, explicit loops), eigenvalues,
   Hermiticity, and `Fo` with an independent implementation;
4. cross-checks against `PRIOR/common/c7sq.verify_ensemble` and
   `c7sq.rank_one_objective`.

All audited residuals agree with the stored run records to `0.0e+00` absolute
difference (Fo agreement `0.0`), and all saved best arrays round-trip reload and
re-verify (`roundtrip_matches_audit = true`). Saved arrays are in `outputs/best/`:
both `rho/betas` (`<label>.npz`, via `c7sq.save_candidate`, with `.manifest.json`
hashes) and `Q/lam/W` (`<label>_Qlam.npz`). 12 best-array pairs: best Fo and best
residual for each of the 6 groups.

## Structural observations (numerical, not proofs)

- **Fo minimum pattern.** At d=7 complex, `Fo → 0.16326530612248488 = 8/49` with
  uniform `lam = 1/√7` (deviation 3e-9) and tiny gradient. The same exact pattern
  `(r+1)/r²` appears in the prior W01 rank-one sweep r=3..10 (e.g. r=5 6/25, r=6 7/36,
  r=7 8/49 within their optimisation errors), and our calibration reproduces
  r=5 `0.24=6/25` and r=6 `0.194444444=7/36` exactly. This strongly suggests a
  sharp rank-one-per-site obstruction for r≤10; we did not prove it, and at r=11,12
  the prior best Fo lies above `(r+1)/r²` and exact rank-one feasibility is not
  decided here.
- **Sparse support at the r=7 Fo minimiser** (`d7c_pad_prior7`, `outputs/leaderboard.json`
  `structural_notes_best_Fo_d7_complex`): 81 active message-vertex pairs; messages
  0..9 each have support 7 (rows lie on a 10-vertex maximum independent set of
  `C7⊠²`), message 10 has support 11 (7 vertices in that set + 4 small leakage
  weights on confusable neighbours); 3 active vertices carry 7 messages and 7 carry
  8 messages. Fo splits as `0.15880398396` (same-vertex) + `0.00446132216`
  (off-vertex confusable pairs). This is consistent with the local dimension
  obstruction: at a vertex with 8 active rank-one vectors in C^7, pairwise
  orthogonality is impossible, forcing positive cross products; at one-hot
  structured frames the surviving residual is exactly `(1/7)^4 = 1/2401`.
- **Real vs complex.** Real r=7 best Fo is 0.16372795 (slightly above 8/49);
  best residual ties at 1/2401. Real dft/povm-compressed seeds required a tiny
  jitter because their real rows were rank-deficient; the two r5/r3 real
  povm-compression jobs still hung/skipped (see caveats).

## Comparison to prior state

| prior lead | residual metric | note |
|---|---:|---|
| prior rank-one frame W01 r=7 best | 3.0597028e-03 | Fo 0.1632777196; our d7 Fo minimiser 2.9155e-3 / 8/49 |
| prior rank-one frame W01 r=5 best | 8.29719995e-03 | Fo 0.2401771845; our d7 best residual is 19.9× smaller |
| prior general-POVM r=5 (W05 R2) | 4.742089e-05 saved (4.706035e-05 observed, real) | unrestricted PSD `beta`, not rank-one |
| corrected site-dependent GNS `Gc` r=16 | 3.26358008e-05 | unrestricted PSD near-ensemble |
| best prior polished PSD r=36 (d6) | 2.5093e-06 | prior best overall; still 6+ orders above 1e-12 |

All are non-witnesses; `alpha*(C7⊠²)` remains in `{10,11}`. Our d=7 rank-one best
residual 4.1649e-4 is better than prior rank-one frames at r=5/r=7 but worse than
the unrestricted-POVM/GNS leads, as expected from the rank-one restriction.

## Caveats / completeness

- `core7r` was interrupted by the harness restart at 29/33 records. Four real-mode
  jobs failed in seed construction (overflow in polar factor of rank-deficient
  `dft` / `povmcomp` seeds); after adding deterministic jitter, the two `dft` real
  jobs were completed (`realfix`, records `d7r_dft_none`, `d7r_dft_linear_phase`,
  both worse: Fo 0.3177 / 0.3338, residual 1.30e-2 / 2.41e-2). The two real
  `povmcomp` jobs (`d7r_povmcomp_r5real`, `d7r_povmcomp_r3real`) were stopped after
  hanging with negligible CPU time and are not in the table. Real total = 31 runs.
- `cal56quick` completed 19/20 jobs; the last one (`q_d5r_povmcomp_r5r`) also hung
  and was stopped. All other calibration groups are complete as tabulated.
- All computations ran with `CUDA_VISIBLE_DEVICES=''` and
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs, no git, no
  `__pycache__`/binaries. Some worker stderr printed `DeprecationWarning` traceback
  noise from Python 3.15 `linecache` formatting under `-W error`; completed records
  are unaffected (records JSONL has no error entries for the reported runs).
- No candidate is an exact certificate; no exact Q(zeta7) lift was performed because
  no residual is remotely near 1e-12.

## Files

- `scripts/frame_engine.py` — mask, polar/softmax frame parametrisation, analytic
  gradients, `frame_obj_grad_W`, L-BFGS-B/Adam/alternating helpers, gradient check
  (`check_gradient` max rel err ~2.6e-6..8.0e-6).
- `scripts/seeds.py` — random, proper-colouring/clock-shift, Weyl orbit, DFT,
  eigenvectors-of-M, padded prior W01 frames, leading-eigenvector compression of
  prior general POVM arrays.
- `scripts/run_search.py` — multi-start multiprocessing driver + phases
  `core7c` / `core7r` / `cal56quick` / `realfix`.
- `scripts/finalize.py` — dedup/leaderboard, independent direct residual audit,
  best-array saving (`c7sq.save_candidate` + `Qlam`), structural notes.
- `outputs/leaderboard.json` — full leaderboard, family summaries, audit records,
  structural notes (sha256 `c689a259...` as regenerated; see `outputs/best_arrays_summary.json`
  for per-array hashes).
- `outputs/audit/independent_audit.json`, `outputs/best_arrays_summary.json`.
- `outputs/best/` — 12 best-array pairs (best Fo / best residual × 6 groups) as
  `rho/betas` manifests and `Qlam` .
- `outputs/runs/records_*.jsonl`, `plan_*.json`, `outputs/runs/arrays/*.npz` — all
  104 run records and Q/lam arrays.
- `logs/` — captured stdout/stderr for core7c, core7r, cal56quick, realfix, finalize.
