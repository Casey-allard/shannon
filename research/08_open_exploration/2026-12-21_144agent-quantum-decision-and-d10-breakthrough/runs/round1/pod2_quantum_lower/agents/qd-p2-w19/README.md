# qd-p2-w19 — Global multi-start basin-hopping screen across d=7..11

**Agent:** `qd-p2-w19` · **Pod:** `pod2_quantum_lower` (lead `qd-pod2`, tree
`tree-7e…` campaign tree `tree-a7e8c2de89848c9d`) · **Status:** `numerical`
(no `<1e-12` survivor, no m=11 code, no exact lift claimed).

## Headline

- Screened **35 (d,r) cells**: `d ∈ {7,8,9,10,11}`, `r ∈ {3..min(d,12)}`
  (`d=7: r=3..7`, `d=8: r=3..8`, `d=9: r=3..9`, `d=10: r=3..10`,
  `d=11: r=3..11`).
- **709 Adam phases/restarts** logged (605 screen + 70 polish + 52 basin-hopping),
  **105 saved candidate `.npz`** files (per-cell top-3), **0** with all
  residuals `< 1e-12`.
- **Best official residual over all saved candidates:**
  `1.1418407403268725e-05` at `(d=11, r=11)`, family
  `prior_gns_compress` (rank-11 top-eigenvector compression of prior r=36
  polished GNS), `K=11` complete block-frame chart, file
  `arrays/cell_d11_r11_top0.npz` (audited in `outputs/audit.json`).
  Corresponding F2 objective `3.162367570093328e-06`.
- **Best non-prior-family candidate:** `7.403833721001165e-05` at
  `(d=11, r=8)`, `random_stiefel_Kr` full-rank seed family (K=8),
  `arrays/cell_d11_r8_top0.npz`.
- **Best F2 objective overall (all restarts):** `3.162367570093328e-06`
  (same candidate); best non-prior F2 also `7.403833721001165e-05`.
- Every candidate is **far above** the `1e-12` numerical-witness threshold
  (about 7 orders of magnitude); `alpha*(C7⊠²) ∈ {10,11}` is unchanged.
- Independent audit (`scripts/audit_top.py`, fresh
  `PRIOR/common/c7sq.py::verify_ensemble`): **105/105 files audited**, 0
  feasible at 1e-12, best residual above, max Q-orthonormality error `~4e-15`,
  sum residual `~1e-16`, min eigenvalue of beta positive for the top
  candidates. `outputs/audit.json`.

## Leaderboard — best official residual per (d,r) cell

`residual_metric = max(sum_residual, cross_product_fro_max)` from
`PRIOR/common/c7sq.verify_ensemble` on the explicit saved `rho, betas`
arrays (top state per cell, `top3_official[0]` in
`outputs/leaderboard_final.json`).

| d | r=3 | r=4 | r=5 | r=6 | r=7 | r=8 | r=9 | r=10 | r=11 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 8.02e-05 | 6.44e-05 | 3.73e-05 | 4.80e-04 | 2.30e-04 | — | — | — | — |
| 8 | 8.02e-05 | 6.44e-05 | 3.73e-05 | 1.03e-04 | 6.72e-04 | 3.64e-05 | — | — | — |
| 9 | 8.02e-05 | 6.44e-05 | 3.73e-05 | 7.11e-04 | 2.43e-04 | 5.25e-04 | 1.54e-05 | — | — |
| 10 | 8.02e-05 | 6.44e-05 | 3.73e-05 | 1.16e-03 | 7.87e-04 | 7.69e-05 | 1.54e-05 | 1.32e-05 | — |
| 11 | 8.02e-05 | 6.44e-05 | 3.73e-05 | 1.16e-03 | 7.87e-04 | 7.40e-05 | 1.54e-05 | 1.32e-05 | 1.14e-05 |

Notes:
- For each fixed `r` the same warm/structured seed may appear in several
  `d`-rows where `r ≤ d`; `d` only fixes the ambient representation dimension
  used to build theta/spectral/DFT/Hadamard seeds and the allowed rank cap,
  while the saved ensemble lives on `r×r` matrices (as in the `povm_code`
  schema, `local_dimension ≥ rank`).
- Rows `r=9,10,11` are dominated by prior round-2 warm starts (prior best
  per rank: `r9=1.581e-05`, `r10=1.490e-05`, `r11=1.193e-05`) / compressed
  r=36 GNS; the structured/random new-seed bests are noisier, e.g.
  `d11_r11`: theta `6.39e-04`, spectral `2.93e-04`, Fourier `2.64e-04`,
  Hadamard `3.43e-04`, classical `1.82e-01`, umbrella `6.50e-04`,
  random frame `4.96e-04`, random K=2 `1.67e-04`, random K=r `1.09e-04`,
  prior best `3.16e-06`, prior second `1.09e-05`.
- Full per-cell distribution (n_restarts, min/median/q25/q75/max F2,
  best_by_family, top-3 official residuals + npz) is in
  `outputs/leaderboard_final.json`. All restart records are in
  `outputs/screen_restarts_all.jsonl`.

## What was actually run

### Engine (`scripts/searchlib.py`, validated in `scripts/validate_engine.py`)
- Complete block-frame general-PSD chart: `Q_i ∈ C^{49K×r}`, `Q_i^*Q_i=I_r`,
  `lam ∈ R^r_{>0}`, `‖lam‖₂=1`, `rho=diag(lam²)`,
  `beta_i^u=(Q_i^u diag(lam))^*(Q_i^u diag(lam))`, `K=r` is complete for
  general PSD beta ensembles; `K=1` is the rank-one-per-site frame ansatz;
  `K=2` is the factor-rank-2 ansatz.
- Objective used in the final screen: exact squared-Frobenius surrogate
  `F2 = Σ_{i<j} Σ_{u~v} ||beta_i^u beta_j^v||_F² = Σ Tr((beta_i^u)² (beta_j^v)²)`,
  gradient `G = B T + T B`, projected Stiefel gradient, Adam with cosine
  decay and polar/eigh retraction, plus basin-hopping perturbations.
  (An initial screen with the trace objective `Fo` was archived as
  `arrays_traceFo/`, `outputs/leaderboard_traceFo_initial.json`,
  `outputs/screen_restarts_traceFo.jsonl`; it was superseded because the
  trace objective degraded the max-Frobenius residual of prior warm starts.)
- `outputs/engine_validation.json`: all checks pass — F2 dense equivalence
  (`2e-19` abs diff), finite-difference F2 gradients (Q rel err `5.5e-10`,
  lam rel err `2.0e-11`), trace-Fo gradients, classical m=10 controls give
  exact `F2=0` and residual `0` for r=1,3,7,11, prior-array conversion
  round-trip, determinism, timings.

### Seed families (per cell)
(a) Lovász-theta optimal Gram (`CLARABEL` SDP value `11.0069157247`, cached
`outputs/theta_gram.npz`) and top-`d` spectral PSD Gram of `M`, lifted by
translation/dihedral automorphisms + random diagonal phases (K=1).
(b) random Gaussian/sparse orthonormal frames; `Z7²` Fourier character frames;
`d×d` DFT/Hadamard-row frames; random `K=2` factors; full-rank random Stiefel
`K=r` seeds.
(c) classical maximum-independent-set (`m=10`) code + duplicated or
outside-vertex 11th message; C7 umbrella/theta embeddings on the 7
diagonal-line embeddings C7⊠C7.
(d) prior round-2 best arrays per rank from `PRIOR/agents/*/outputs`
(exact K=r conversion), plus rank-r top-eigenvector compression of the
prior r=36 `polished_d6.npz` GNS array for r=9,10,11 (best overall here).
Seed counts: 709 restarts; K distribution `{1:469, 2:42, 3:33, 4:33, 5:33,
6:25, 7:26, 8:20, 9:25, 10:14, 11:7}`.

### Budget / wrap-up note (honest)
- Round-1 wrap-up arrived while the F2 screen was in progress. Cells
  `d7_r3..d9_r8` (17 cells) used the full budget: `screen-steps=35`,
  `polish-steps=55`, `hops=2`, `hop-steps=35`.
- The remaining 18 cells (`d9_r9`, `d10_*`, `d11_*`) were completed with a
  reduced wrap-up budget: `screen-steps=12`, `polish-steps=15`, `hops=1`,
  `hop-steps=8` (`outputs/leaderboard_finish.json`, `logs/screen_finish.log`),
  then merged into `outputs/leaderboard_final.json` / `leaderboard.json`.
- No dedicated `run_basinhop.py` long chain was launched after wrap-up; the
  basin-hopping perturbations actually executed are the 52 logged
  `phase="basinhop"` records inside `run_screen.py`. `run_basinhop.py` is
  left runnable for a follow-up round but is not part of the evidence here.

## Exactness / claim rules
- Float64 residuals only; no `<1e-12` candidate, no `povm_code` manifest, no
  exact/cyclotomic lift, no claim about `alpha*(C7⊠²)`. `K=1`/`K=2` seeds are
  restricted ansätze; `K=r` warm starts are general-PSD chart points. A
  future `<1e-12` survivor would still need an exact `Q(zeta7)` lift.

## Files
- `scripts/searchlib.py` — block-frame engine, seeds, conversions.
- `scripts/validate_engine.py` — engine finite-difference/dense/m10 checks.
- `scripts/inventory_prior.py` — prior round-2 array residual scan.
- `scripts/run_screen.py` — main multi-start + polish + basin-hopping driver.
- `scripts/merge_leaderboards.py` — merges main-17 and finish-18 leaderboards.
- `scripts/audit_top.py` — independent audit of all saved arrays.
- `scripts/run_basinhop.py` — optional deeper basin-hopping driver (not run).
- `outputs/leaderboard_final.json` (+ `leaderboard.json`, `leaderboard_main17.json`,
  `leaderboard_finish.json`, `leaderboard_traceFo_initial.json`).
- `outputs/audit.json`, `outputs/engine_validation.json`,
  `outputs/prior_scan.json`, `outputs/prior_best_by_rank.json`,
  `outputs/theta_gram.npz`, `outputs/screen_restarts_all.jsonl`.
- `arrays/cell_d{d}_r{r}_top{0,1,2}.npz` — Q, lam, rho, betas for per-cell
  top-3 candidates (105 files).
- `logs/` — captured stdout/stderr of every executed script.
