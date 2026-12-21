# qd-p1-w09 — Round 2: exact rationalization/certification pipeline for the V_Q model

**Worker:** `qd-p1-w09` (Pod 1, Round-2 `task-41`, `tree-a7e8c2de89848c9d`, parent `qd-pod1`)
**Status: pipeline and adapters ready/validated; NO valid numeric dual `Y⪰0` candidate exists; NO exact rational Farkas/dual certificate produced; `alpha*(C7⊠²) <= 10` is NOT claimed by this seat.**

All writes in Round 2 are confined to
`runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w09/`.
Round-1 deliverables remain under
`runs/round1/pod1_quantum_upper/agents/qd-p1-w09/` (read-only here).
No git, no installs, no protected paths, no `__pycache__`/`.pyc`/binaries.

## 1. Deliverables (Round 2)

| file | role |
|---|---|
| [`scripts/certify_dual.py`](scripts/certify_dual.py) | standalone exact-arithmetic pipeline, now with VQ-strengthened conic adapter (32 PSD blocks, 44 ineq, free `y_eq`), corrected-model hash guard, Q(√2) svec row-major/column-major PSD, exact stationarity/pairing, exact rational factorization/shift, synthetic VQ-like selftests, and `qd-p1-w03` exact-rational basis adapter |
| [`outputs/vq_pipeline_selftest.json`](outputs/vq_pipeline_selftest.json) | synthetic VQ-like conic adapter selftests: **5/5 pass** |
| [`outputs/pipeline_selftest_round1_compat.json`](outputs/pipeline_selftest_round1_compat.json) | original rational natural-block selftests: **9/9 pass** (compatibility preserved) |
| [`outputs/cand_scs_vq_feas_p_1e-3_exact.json`](outputs/cand_scs_vq_feas_p_1e-3_exact.json) | exact rational diagnostic of one corrected-model w17 SCS dual: **not_certified** |
| [`outputs/w03_exact_adapter_full.json`](outputs/w03_exact_adapter_full.json), [`outputs/w03_exact_adapter_red.json`](outputs/w03_exact_adapter_red.json), [`outputs/w03_exact_adapter_full_normalized.json`](outputs/w03_exact_adapter_full_normalized.json) | validation of the w03 exact-rational 4957 / reduced4208 export adapter |
| [`submission.json`](submission.json) | machine-readable status, hashes, inventory, limitations |

Script SHA-256 `0eb60e514cb1d26508533d5fab5158e8e514159c1d9276703543dd9ba6fc69cc`;
VQ selftest SHA-256 `8b0d4bf4dbc2d2e404e344fdf87aec2fc1a389ef0608c3783d74232cbfec873e`;
candidate diagnostic SHA-256 `877eb0d1078be150b4719f17799acd71f3f34ab5aa1b3017708d14492337dcbd`.

## 2. Corrected VQ model and sign-erratum guard

The initial VQ export had `+R` VQ rows (invalid `K_V⪯0`); corrected at ~11:23 ET
to `-R` VQ rows so `A x + s = b` gives slack `b - A x = svec(B(x)) = svec(K_V)`
for the VQ rows. The old Round-1 probe result `p≈1.7e-4` is **withdrawn** and
is not evidence for the valid model.

`certify_dual.py` **refuses** to run on any model directory whose
`VQ_MODEL_SHA256.json` SHA-256 is not the corrected value
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`
(corrected full rowmajor Apsd `51caee1a...`, reduced rowmajor `3d1a3a2d...`).
It also refuses candidates whose mtime predates the corrected manifest
(`--vq-allow-stale` exists only for labelled diagnostic experiments; never
used here). No old-sign export was rationalized. The real diagnostic below
uses corrected-model arrays (Apsd SHA `3d1a3a2d6ae8...`).

## 3. VQ conic adapter semantics

Conic primal (corrected convention):
`min q^T x s.t. A_eq x = 0 (zero cone, dual y_eq free), A_ineq x + s_ineq = b_ineq,
s_ineq >= 0 (44 rows), A_psd x + s_psd = b_psd, s_psd = svec(B(x)) >= 0
(32 PSD blocks, dims up to 96 real / 48 complex, 33,048 svec rows)`.

`verify_vq_dual_exact` checks **exactly over Q / Q(√2)**:

* `Y_k ⪰ 0` for all 32 PSD blocks; rational z in the `sqrt(2)`-scaled svec
  convention maps to `Z_ii=z_ii`, `Z_ij=z_ij/√2`. Internally W=2·Dz·Z has
  integer entries in Q(√2) (`W_ii=2 z_ii`, `W_ij=z_ij√2`), W≽0 ⇔ Z≽0, and
  `ldlt_psd_q2` performs exact Q(√2) LDL^T with zero-pivot boundary handling
  and optional sparse factorization verification (`factor_ok`).
* Both svec layouts are supported and tested: `rowmajor` (SCS 3.4) and
  `colmajor` (CLARABEL `PSDTriangleConeT`).
* `λ_i >= 0` for all 44 inequalities (integer numerators), optional
  `--vq-clamp-lambda` is recorded honestly if used.
* Exact stationarity `A_eq^T y_eq + A_ineq^T λ + A_psd^T z_psd + q = 0` via
  integer-scaled sparse loops; exact pairing `P = b_eq^T y_eq + b_ineq^T λ +
  b_psd^T z_psd`. For `farkas_homogeneous` (q=0) certification requires
  `P<0` strictly; for `dual_maxp` (`q=-e_p`) certification requires `P<=0`
  (exact bound excluding positive protocol value `p=1/(49d)`).
* `--vq-auto-shift`: per-block rational diagonal shift `m/Dz` added to the
  integer PSD numerators (estimated from float only to propose m; every test
  is exact Q(√2) LDL) and **the shifted z is the certified object** for
  stationarity/pairing. Recorded in `result.shifts`.
* `--vq-no-factorization` omits sparse Q(√2) L,D from output for speed;
  default includes exact factorization with `scale_factor=2*Dz` and
  `D_W_q2/L_lower_sparse_q2/factor_ok`.
* Exact rationalized instance is bound by `data_sha256` over the integer-scaled
  conic arrays (`data_den=2^40`, `z_den=2^40` by default); no float-only
  claim, no tolerance in verdicts.

## 4. Selftests

Reproduce (short):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
A=research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w09
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$A/scripts/certify_dual.py" --vq-selftest --out "$A/outputs/vq_pipeline_selftest.json"
# exit 0; 5/5 pass
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$A/scripts/certify_dual.py" --selftest --out "$A/outputs/pipeline_selftest_round1_compat.json"
# exit 0; 9/9 pass
```

Synthetic VQ-like system: 1 equality (free `y_eq=1`), 2 inequalities
(`λ=(1,1)`), PSD blocks of dims 3 and 2 in Q(√2); exact rational Farkas
candidate has `A^T z=0`, `b^T z=-1`, block0 PD Q(√2) matrix, block1 rank-1
diagonal boundary (one zero pivot). Tests:

| test | result / evidence |
|---|---|
| `vq_like_farkas_rowmajor` | certified; exact Q(√2) LDL PSD (rank 3 + rank 1/1 zero pivot), factor_ok true, pair `-1` |
| `vq_like_farkas_colmajor` | certified; same system in CLARABEL column-major triangle layout, exact PSD/pair `-1` |
| `vq_like_stationarity_inexact_rejected` | altered PSD diagonal → exact stationarity residue nonzero → **not_certified** |
| `vq_like_negative_lambda_rejected` | λ=-1 → exact `lambda_all_nonneg=false` → **not_certified** |
| `vq_like_auto_shift_certified` | block1 diag(-1,0) with zero coefficients/b; auto exact shift +1 makes PSD; shifted z still has exact stationarity 0 and pairing -1 → **certified** |

Original 9 natural-block fixtures (feasible hand-verified corr3 rank-2 boundary,
infeasible block2 Farkas, mixed scalar/equality Farkas, zero-pivot PSD boundary,
dual optimum with zero λ, noisy candidate rejected/corrected, shift semantics,
Q(√2) svec fixture) still pass 9/9.

## 5. Real candidate inventory and exact diagnostic

All new Round-2 solver outputs on disk are diagnostic SCS/CLARABEL runs, not
certificates. Inventory observed near wrap-up:

* `qd-p1-w17` SCS runs on corrected reduced4208 row-major: `scs_vq_feas_p_1e-3`,
  `feas_p_cap`, `elastic_cap`, `elastic_1e-3`, `maxp150`, `farkas_1e-3`.
  Receipts show float dual stationarity residuals ~1e-5..3.1e-2; dual PSD
  minima ~1e-15..1e-19 (rounding-level negative), `bTy` positive for the
  max-p/feasibility duals; `feas_p_cap` primal near-feasible p≈0.02040816.
  `farkas_1e-3` is a dual-margin SDP, not a feasible cone dual certificate.
* `qd-p1-w08` CLARABEL: `bench_full_maxp_nochordal` and `bench_vq_triv_maxp`
  status `NumericalError` after 1 iteration, dual stationarity ~7.5e5,
  dual cone values not valid certificates; `vq_conditioning` structural data.
* `qd-p1-w07`: early `smoke_maxp` is pre-erratum/stale (refused by guard);
  `homog_red_long` corrected-model SCS run (2201 iters/time limit, inaccurate)
  with receipt p=0.0 etc. is diagnostic only; new `homog_red_long` files were
  not rationalized.
* **No valid numeric dual `Y⪰0` exists on disk.** Corrected model primal
  appears feasible near `p≈1/49`, so no Farkas certificate should exist for
  the m=11 K-lift with VQ.

**Exact run actually executed** (`outputs/cand_scs_vq_feas_p_1e-3_exact.json`):
`qd-p1-w17/outputs/scs_vq_feas_p_1e-3_y.npz`, corrected reduced4208 row-major,
receipt `p0=0.001`, layout rowmajor, model fixed-p equality row prepended
(`z[0]=0.001`), data_den=z_den=2^40. Exact result:

* `status: not_certified`
* `lambda_all_nonneg: true`
* `all_dual_blocks_psd_exact: false` (22/32 blocks exact PSD after rounding;
  10 blocks fail exact Q(√2) LDL due to rounding-level negative directions)
* `stationarity_exact: false`; max residual `9.87512124614e-6`, 2033 nonzero
  coordinates
* `pairing_fraction = 166301133735/302231454903657293676544 ≈ +5.50244e-13`
  (positive, not a Farkas contradiction; `bTy` for p0 feasibility not negative)
* `pairing_negative: false`, `certified: false`.

This is the expected honest outcome: SCS float dual is not a valid exact dual
witness; no m=11 exclusion is claimed.

## 6. Adapter for `qd-p1-w03` exact-rational basis export

`load_w03_exact_rational_spec(exact_dir, variant="full"|"red")` converts the
new exact export (`model/VQ_exact_rational_*`) into the natural rational block
format `qcert-dual-input-v1` used by `certify_dual.py`:

* Decodes 32 blocks of complex Hermitian Gaussian-integer coefficient tensors
  in the rational/integer w03 isotypic basis (`blk,param,row,col,re,im`),
  realifies complex blocks as `[[Re,-Im],[Im,Re]]` (or uses Re for
  `is_real_block` blocks) and writes symmetric upper-triangle rational
  `coef_sparse` for each of the 4957 / 4208 variables.
* Constant blocks: only `old:M2_triv` has `S0[0,0]=1`; full weight 1, reduced
  weight 8 (`8*B_k(T z) = 8*S0_k + Σ_q z_q C_red_int[q]`). Reduced
  coefficients use the integer numerators C_red_int directly (positive scaling
  of the whole block by 8).
* 44 inequalities become 44 `1×1` PSD blocks `b_ineq - A_ineq x >= 0`
  (reduced: `8*bineq - Aineq_red_num z >= 0`); full equality rows E749 are
  supplied as `E_sparse` (declared/validated in `normalize_data`).
* Validated outputs:
  * full: 4957 vars, 76 blocks (32 PSD + 44 ineq), PSD coef nnz 196,533,
    ineq nnz 251, 749 equalities (12,864 nnz); `--w03-normalize` succeeds with
    exact data SHA-256 `f17268d13379e7498765bfcecf6cf86087d47f3f15b41d5877a36ed2742f493c`
  * reduced: 4208 vars, 32 PSD + 44 ineq, PSD coef nnz 1,005,647, ineq nnz
    202, no equalities.
  * Realified block dims match lead labels: `[42,20,12,6,24,12,24,12,48,24,
    50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`.
* This adapter is ready for any future exact/rational dual in the w03 basis:
  construct a `dual_candidate {Y: 32 blocks, nu: 749}` in the realified rational
  blocks, add a `dual_candidate` and run `certify()`. Pod6 `verify_rational_farkas.py`
  can also consume the equivalent natural system (32 PSD blocks + free vars
  for inequality multipliers/equalities) once a valid dual exists.

## 7. Honest limitations / status

* No valid numeric dual `Y⪰0` exists for the VQ model at wrap-up; corrected
  VQ primal appears feasible near `p≈1/49`; therefore **no rational certificate
  and no `alpha*(C7⊠²)≤10` claim**.
* The exact stationarity repair implemented in Round 1 is for the natural
  small/medium block system; for the 4957/4208 conic dual, float rounding
  leaves nonzero stationarity and no efficient exact large-system correction
  was run (a valid exact dual would need either an exact solver output or a
  dedicated huge sparse rational correction).
* Pure-Python Q(√2) LDL is practical on the 32-block real candidate but not
  the fastest possible; no float is used in verdicts.
* Pre-erratum candidates were not rationalized; corrected-model hash guard
  enforced.
