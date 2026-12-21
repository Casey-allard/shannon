# qd-p2-w21 — Independent audit harness and candidate census (Pod 2, Round 1)

- **Agent:** `qd-p2-w21` (direct worker, Pod 2 `pod2_quantum_lower`)
- **Assignment:** Independent audit harness and candidate census
- **Status:** numerical audit complete; **no numerical survivor, no `povm_m11_code` claim, no exact lift attempted**
- **Final census timestamp:** `2026-12-21T15:31:17Z` (leaderboard generation); manifest data-guard refreshed `15:34:50Z`
- **Leaderboard:** `outputs/leaderboard.json` (final timestamped snapshot `outputs/census_snapshots/leaderboard_20261221T153450Z.json`)

## Bottom line

1. **No candidate has all residuals < 1e-12.** 608 `m=11` ensembles were audited
   independently: 93 from the prior round-2 read-only trees (73 direct `rho`/`betas`
   plus 20 reconstructed prior-W05 `A`/`lam` arrays) and 515 saved by the other
   Pod-2 workers. All 608 have `lift_status = NOT_READY_RESIDUAL_GE_1e-12`;
   `n_feasible_numeric_1e-12 = 0`.
2. **The old top prior rows are trivial uniform artifacts.** For
   `beta_i^u = rho/49` for every `i,u`, the sum residual is zero and every cross
   product is `rho^2/2401`, so `cross_product_fro_max = ||rho^2||_F/2401 =
   sqrt(Tr rho^4)/2401`. This was confirmed independently for all 34 flagged
   uniform-artifact ensembles (max `|ratio-1| = 1.43e-10`). In particular
   prior `polished_d6.npz` (2.509345e-6) has
   `max_{i,u}||beta_i^u - rho/49||_F = 7.87e-17`.
3. **Best candidate overall and best genuinely non-uniform candidate** (same file):
   `qd-p2-w02/outputs/best/rlbfgs_d7_r49_best.npz`, `r=49` (local dimension 7).
   - `residual_metric = 1.638784746466563e-06`
   - `sum_residual_max_abs = 9.71445146547012e-17`
   - `cross_product_fro_max = 1.638784746466563e-06`
   - `min_eig_rho = 0.009788186063368155`, `min_eig_beta = -8.127299753073455e-19`
   - numeric rank 49 (rank-consistent with the `povm_code` schema)
   - `uniform_max_dev = 1.2665963172902616e-03`,
     `uniform_fro_dev = 2.542624812438461e-02`,
     `uniform_max_abs_dev = 3.0694742810498203e-04`,
     `rho_eigen_spread = 1.2368393507520899e-02`,
     `uniform_class = nonuniform`, `on_uniform_floor = false`, `uniform_branch = false`.
   It is still **~1.6e6 times above the 1e-12 numerical threshold**; it is not a code.
4. **Best uniform-artifact row:** `qd-p2-w05/arrays/uniform_Ifull_d6.npz` (`r=36`,
   `residual = 1.928209e-6 = 1/(36^{3/2}*2401)`), plus `uniform_refined_d6.npz`
   and the prior `polished_d4/d5/d6`, `gns_r36`, `gns_norm_d6`,
   `start_projected_d6`, `improved/gns_r16` family — all flagged and ranked
   separately from genuine non-uniform candidates.
5. **Pod-6 verifier caveat reproduced and guarded.** A schema-valid
   `povm_code` manifest with `claim_type=povm_m11_code`, `m=11`, `rank=1`, valid
   `sites`, and **absent or null `data`** is reported `accepted=true,
   status=verified_m11_code` by the copied v1.1.0 verifier (9 checks, no arrays read).
   Our `povm_manifest.validate_manifest_data` rejects both probes
   (`data_missing_or_not_dict`), and the manifest generator always emits and locally
   validates a full `data{path,sha256,rho_key,effects_key}` block resolving to real
   `.npz` arrays. Bare `accepted=true` is never treated as evidence.

**No overclaim:** the bracket `10 <= alpha*(C7⊠2) <= 11` is unchanged. No numerical
survivor exists in the audited universe, and no exact `Q(zeta7)` lift was produced.

## Independent residual checker (`scripts/independent_residual.py`)

Implemented from the exact ensemble definition with its own `C7` strong-square
confusability construction (`|dx|,|dy|` circular distance <= 1; 49 vertices,
441 ordered confusable pairs/message-pair, 196 unordered edges). It does not
import optimizer code or `common/c7sq.py`. Checked per candidate:

- Hermiticity: `max|rho-rho^H|`, `max_{i,u}|beta_i^u-(beta_i^u)^H|`.
- PSD: `eigvalsh` on the Hermitian symmetrization `H=0.5*(A+A^H)` for `rho` and all
  `m*49` effects; tracks min eigenvalue and worst `(i,u)`.
- Completeness: `sum_u beta_i^u = rho` for all messages; reports max-abs
  (campaign convention) and Frobenius max, plus relative residual.
- Cross-message products: batched products `beta_i^u beta_j^v` for all `i<j` and all
  ordered confusable `(u,v)`; max Frobenius norm, max-abs entry, nontrivial trace.
- Trace: `|Tr rho - 1|`, per-message trace-sum error, trace-sum vs rho.
- Relative residuals: `sum/||rho||_F` and `cross/||rho||_F^2`.
- Uniform diagnostics: `uniform_max_dev = max_{i,u}||beta_i^u-rho/49||_F`,
  `uniform_fro_dev = sqrt(sum_{i,u}||...||_F^2)`, `uniform_max_abs_dev`,
  `uniform_dev_rel`, predicted floor `||rho^2||_F/2401`, floor ratio,
  `uniform_class` (`uniform_artifact` if rel <= 1e-10, `near_uniform` if <= 1e-5,
  `nonuniform` otherwise), `matches_uniform_floor` / `on_uniform_floor`
  (`|ratio-1|<=1e-6`), `uniform_branch`.
- `rho_eig_min`, `rho_eig_max`, `rho_eigen_spread = max-min`, numeric rank
  (`eig > 1e-9`, matching the schema verifier).
- `residual_metric = max(sum_residual_max_abs, cross_product_fro_max)`;
  `feasible_numeric_1e-12` requires Hermiticity, PSD, sum, cross, trace and metric
  all <= 1e-12.

**Cross-check against `PRIOR/common/c7sq.py::verify_ensemble`:** every audited array
was recomputed with both implementations. `common_crosscheck_failures = []` and
`common_feasible_flag_disagreements = []` for all 608 m=11 candidates (plus the m=10
controls). Observed max absolute differences on prior arrays: `residual_metric`
3.47e-18, `cross_product_fro_max` 3.47e-18; `sum_residual`, eigenvalues and
Hermiticity 0.0 (differences are BLAS summation order only).

## Deterministic tests and verifier integrity

`scripts/run_tests.py` → `outputs/tests/test_log.json`, `test_summary.json`:

- Pinned verifier sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
  matches the documented hash; `--selftest` exit 0, **64 passed / 0 failed**
  (`outputs/verifier_info.json`, `outputs/verifier_selftest.json`).
- Independent checker on synthetic valid controls: classical `m=10` rank-1 (xy and
  yx site orders), rank-2 `m=2`, planted feasible rank-1 `m=2` — all
  `residual_metric = 0`, `feasible_numeric_1e-12 = true`.
- `scripts/povm_manifest.py` generates schema-complete manifests: all four control
  manifests verify `ok=true, accepted=false, status=checked_noncertificate` with
  zero residual orthogonality/completeness (including the `--site-order yx`
  permutation test).
- Negative tests: near-candidate `m=11` manifests are rejected
  (`orthogonality.confusable_pairs_zero`); the `--require-survivor` guard refuses
  to issue `povm_m11_code` (`residual_metric=9.75505945623823e-06`); rank guard
  refuses `polished_d6` (numeric rank 33 != declared 36).
- Caveat probes (`outputs/tests/manifest_CAVEAT_PROBE_*`): verifier returns
  `accepted=true, status=verified_m11_code` with no `data` / `data=null`, while
  the data guard returns exit 1 with `data_missing_or_not_dict`.
- Full `data` validation on real manifests: `13/15` scanned manifests have a valid
  data block (one template has placeholders and one is deliberately tampered).
  **0 manifests have `verifier_accepted=true`**, so there is no
  `povm_m11_code` acceptance, with or without data.

## Prior census and ROUND2_REPORT confirmation

`outputs/prior_audit.json`, `outputs/confirm_round2_table.json`:

| item | recomputed | reported | match |
|---|---:|---:|:---:|
| prior `.npz` scanned | 103 | 103 | yes |
| direct `m=11` `rho`+`betas` candidates | 73 | 73 | yes |
| feasible at 1e-12 | 0 | 0 | yes |
| PSD within 1e-9 | 67 | 67 | yes |
| `m=11` ensembles including W05 `A/lam` reconstruction | 93 | — | — |
| auxiliary non-ensemble arrays (`G,G_direct,...`, `rho,A`, `rho,W`) | 6 | — | — |

All 12 rows of the ROUND2_REPORT top-12 table match: residual-metric max
difference `1.69e-21`, sum/eigen Hermiticity differences 0. The top-12 set and
the 12-value residual sequence are identical; strict path order differs only by
the arbitrary tie ordering of the three ~8.6044e-6 rows
(`gns_norm_d6`, `start_projected_d6`, `GNS_d6_r36`).

The 20 prior-W05 `A,lam` arrays were reconstructed with the documented W05
convention `rho=diag(lam)`, `betas=diag(sqrt(lam)) A diag(sqrt(lam))`; best
reconstructed residual `4.742089231010007e-05` matches W05's reported
`4.742089e-05`.

**Uniform-artifact finding for prior top rows (independently verified):**
`polished_d6` 2.509345e-6, `polished_d5` 4.033718e-6, `polished_d4` 7.169204e-6,
`gns_r36` 8.600605e-6, `GNS_d6_r36_trace1` / `gns_norm_d6` / `start_projected_d6`
8.604416e-6 and `improved/gns_r16` 9.755059e-6 all satisfy
`max_{i,u}||beta_i^u-rho/49||_F <= 2e-16` and `cross/floor` ratio ≈ 1
(`uniform_artifact=true`). They are the trivial uniform family, not constructions.

**Rank/schema caveat:** 31 of 608 `m=11` arrays have numeric `rank(rho)` different
from `rho` dimension (e.g. `polished_d6` dim 36 -> numeric rank 33; `polished_d5`
25 -> 23; `polished_d4` 16 -> 15). The `povm_code` schema requires
`rho.dim_equals_rank`, `rho.local_dimension_ge_rank` and
`rho.numeric_rank_equals_rank`; such candidates would also need support
compression before any manifest could pass.

## Pod-2 candidate census and ranking

`outputs/pod2_census.json` (all other workers; own directory excluded):
**876 `.npz` files scanned, 515 audited `m=11` ensembles**, 0 errors.
Combined with prior: **608 audited `m=11` ensembles**.

Classification counts (m=11, 608): `uniform_artifact = 34`,
`near_uniform = 19`, `nonuniform = 555`; `on_uniform_floor = 48`,
`uniform_branch = 53`; PSD within 1e-9 = 571; rank-consistent = 577.
All 34 uniform artifacts match the predicted floor within 1e-8
(`max|ratio-1| = 1.43e-10`).

Top genuinely non-uniform candidates (full ordered list in `leaderboard.json`):

| r | residual_metric | uniform_max_dev | uniform_fro_dev | rho_eigen_spread | file (Pod 2) |
|---:|---:|---:|---:|---:|---|
| 49 | 1.638785e-06 | 1.267e-03 | 2.543e-02 | 1.237e-02 | `qd-p2-w02/outputs/best/rlbfgs_d7_r49_best.npz` |
| 36 | 2.124408e-06 | 8.230e-04 | 1.532e-02 | 8.039e-03 | `qd-p2-w03/outputs/arrays/lbfgs_gc_d6_cont.npz` |
| 36 | 2.134346e-06 | 8.608e-04 | 1.655e-02 | 7.788e-03 | `qd-p2-w03/outputs/arrays/lbfgs_gc_d6_resume.npz` |
| 36 | 2.277418e-06 | 1.096e-03 | 2.470e-02 | 9.732e-03 | `qd-p2-w02/outputs/best/rlbfgs_d6_best.npz` |
| 36 | 2.736187e-06 | 1.309e-03 | 2.693e-02 | 2.058e-02 | `qd-p2-w01/outputs/pgd_smoke/gns_gc_d6_pgd2.npz` |
| 25 | 3.732753e-06 | 1.177e-03 | 2.105e-02 | 1.163e-02 | `qd-p2-w03/outputs/arrays/lbfgs_gc_d5_cont.npz` |
| 25 | 3.810147e-06 | 1.19e-03 | 2.21e-02 | 1.16e-02 | `qd-p2-w03/outputs/arrays/lbfgs_gc_d5_resume.npz` |
| 25 | 3.933557e-06 | 1.459e-03 | 2.941e-02 | 8.224e-03 | `qd-p2-w02/outputs/best/rlbfgs_d5_best.npz` |
| 16 | 8.298391e-06 | 1.888e-03 | 3.581e-02 | 2.053e-02 | `qd-p2-w03/outputs/arrays/lbfgs_gc_d4_test.npz` |
| 64 | 4.257096e-06 | 2.848e-03 | 6.489e-02 | 1.292e-02 | `qd-p2-w01/outputs/highdim/gns_gc_d8_r64.npz` |

All top genuinely non-uniform rows have `on_uniform_floor=false`,
`uniform_branch=false`, `uniform_class=nonuniform`, rank consistency true, and
`feasible_numeric_1e-12=false`. The d=7 r=49 lead (1.638784746466563e-6) is the
best genuinely non-uniform candidate; the best near-uniform control example
`qd-p2-w02/outputs/best/rlbfgs_d4_best.npz` has residual 6.507705288e-6,
`uniform_max_abs_dev=1.17846e-10`, `uniform_max_dev=3.29282e-10`,
`uniform_fro_dev=6.88257e-09`, `rho_eigen_spread=7.20e-10`,
`uniform_class=near_uniform`, `on_uniform_floor=true` — i.e. the full-rank
`rho=I/16` uniform floor, not a genuine non-uniform lead.

## Exact-lift readiness screen

Every audited `m=11` candidate was screened (`exact_lift_screen.py`) for entries
near simple values: rationals (`p/q`, `q<=28`), quadratic surds
(`±sqrt(k)/q` for squarefree `k<=42`), and low-height
`Q(zeta7)` elements `(1/m) sum_{j=0}^5 c_j zeta7^j` (`c_j in {-1,0,1}, m<=28`
or `c_j in {-2..2}, m<=14`), plus continued-fraction rational reconstruction
(`max denominator 10^4`). Results: `lift_status = NOT_READY_RESIDUAL_GE_1e-12`
for all 608; no survivor exists to lift. For the top uniform/non-uniform entries
the screen shows no significant simple-algebraic signal at 1e-10 (e.g. best d4
uniform-like has 63% hits only because it is near-rational/trivial; non-uniform
top candidates are ~0.2% or less at 1e-10). **This is a heuristic screen, not an
exactness proof**; any future <1e-12 survivor still requires independent algebraic
reconstruction and exact `Q(zeta7)`/Fraction verification of Hermiticity, PSD,
completeness and orthogonality before an `m=11` claim.

## Scripts and outputs

Scripts (runnable with `CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`):

- `scripts/independent_residual.py` — standalone residual checker + uniform diagnostics.
- `scripts/exact_lift_screen.py` — simple-algebraic entry screen.
- `scripts/povm_manifest.py` — `povm_code` manifest generator + `validate_manifest_data` guard + `--require-survivor`.
- `scripts/make_controls.py` — synthetic control arrays under `outputs/tests/`.
- `scripts/run_tests.py` — deterministic tests, caveat probes, captures `outputs/tests/test_log.json`.
- `scripts/audit_census.py` — full prior+Pod-2 census/leaderboard (`--jobs N`, `--reuse-prior-audit`).

Key outputs:

- `outputs/leaderboard.json` — full ranked m=11 census, uniform flags, lift status, manifest guard, confirm table.
- `outputs/census_snapshots/leaderboard_20261221T153450Z.json` — final timestamped snapshot.
- `outputs/prior_audit.json`, `outputs/pod2_census.json`, `outputs/manifests_census.json`.
- `outputs/confirm_round2_table.json` — ROUND2_REPORT confirmation with 12 rows.
- `outputs/tests/` — controls, manifests, caveat probes, `test_log.json`, `test_summary.json`.
- `outputs/verifier_info.json`, `outputs/verifier_selftest.json` — pinned verifier hash + 64/64 selftest.
- `outputs/audit_run_console.txt`, `outputs/audit_run_stderr.txt` — captured final run (stderr empty).
