# lq-p4u-w06 — R2-5 seat 6: direct CLARABEL assembly/run of full K lift

**Status: numerical, incomplete (no certificate).** Both direct CLARABEL runs
finished with `status = MaxTime` after **1 iteration** (time limits 240 s /
300 s were exceeded inside the first iteration; wall 577 s / 589 s). No
feasible primal point, no valid dual bound, no Farkas/infeasibility
certificate, and **no claim about `alpha*(C7⊠2)`**. `m=11` remains undecided
from this work. CLARABEL only (no SCS); env lock used for every Python run.

Tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod4`, `lq-reallocate`; shared
`task-32`; order SYNC_01 §R2-5.

## Files

- `scripts/clique_localizers.py` — copied Round-1 w06 script (read-only source;
  root detection patched). Builds exact orbits/parameters/reduced blocks and
  `assemble_direct_model(..., mode="K")`.
- `scripts/r2_direct_k.py` — Round-2 driver: builds m=10/m=11 full K model,
  exports exact sparse data, runs direct CLARABEL (no CVXPY), extracts
  primal/dual vectors, dual PSD slack matrices, residual/eigenvalue receipts.
- `outputs/sdp_export/m10/`, `outputs/sdp_export/m11/` — exact SDP exports:
  `A.npz` (sparse full svec+linear matrix, shape `19593×4957`), `b.npy`,
  `q.npy` (objective; `q[0]=-1` for min `-p`), `A_eq.npz`/`b_eq.npy`,
  `A_ineq.npz`/`b_ineq.npy`, `block_coefficients_sparse.npz` (exact sparse
  HH/HA/AA block coefficient arrays), `block_metadata.json` (block labels,
  svec row ranges, cone order, copies/dims, equality/inequality labels),
  `variable_ordering.json` (old/X/E/T order, offsets, orbit maps),
  `SHA256.json`.
- `outputs/direct_m10_maxp.json`, `outputs/direct_m10_maxp_arrays.npz` —
  m=10 direct CLARABEL receipt + raw primal/dual/dual-slack/primal-PSD arrays.
- `outputs/direct_m11_maxp.json`, `outputs/direct_m11_maxp_arrays.npz` —
  m=11 direct CLARABEL receipt + raw arrays.
- `outputs/structure_checks.json` — exact variable/block/equality/rank/nnz
  counts; `outputs/MANIFEST_SHA256.json` — hashes of all `outputs/**`.
- `outputs/full_m10.log`, `outputs/solve_m11.log`, `outputs/export_m11.log`,
  `outputs/build_m10.log` — captured logs.
- `notes/DEFINITIONS_R1.md` — Round-1 definitions read-only copy.
- `submission.json`.

## (a) Exact SDP export / counts

Full K-lift `K_i(Q0) = [[L_{H²}, L_{H B_i}],[L_{B_i H}, L_{B_i²}]]⪰0`
plus old degree-3 system, symmetry `H0=S_{m-1}×D4(Q0)`.

Exact counts (identical m=10 and m=11):
- variables **4,957** = 392 old + 20 X + 1,463 E + 3,082 T;
- PSD blocks **22** = 12 old realified blocks + 10 realified K blocks;
  realified dims `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`
  (sum of svec rows 19,496; K plain complex sizes `[21,10,6,3,12,6,12,6,24,12]`,
  doubled complex `[42,20,12,6,24,12,24,12,48,24]`, copies as Round 1);
- equality rows **53**, rank **27** (exact double rank, SVD tol 1e-9);
  inequality rows **44**, rank **21**;
- total A shape **19,593 × 4,957**; stored nnz 749,500 (the linear equality/
  inequality rows are stored dense including explicit zeros: true nonzero
  entries: 269,877 total = 268,671 PSD-row nnz + 955 equality nnz + 251
  inequality nnz; `A.npz` retains the same exact values/pattern);
- `b` nonzero 2 entries; `q` nonzero 1 entry at variable index 0 (`-1`, min `-p`);
- equality/inequality row counts and block sizes match w05 Round-2
  `build_m10.json` exactly (4957 vars, 22 blocks, same block_names/sizes,
  53 eq, 44 ineq; w05 `coef_nnz=1,528,868` is their coefficient-count metric,
  ours stored A nnz 749,500 / true nonzero 269,877 — definitions differ, not
  an arithmetic discrepancy in dimensions).
- Export sizes: m10 1.3 MB, m11 1.3 MB. All file SHA-256 in
  `outputs/sdp_export/m*/SHA256.json` and `outputs/MANIFEST_SHA256.json`.

## (b) Direct CLARABEL runs (no CVXPY)

Both runs used `clarabel 0.11.1` direct Python API, sparse svec upper-triangle
with √2 scaling, `P=0`, `tol_gap_abs=tol_gap_rel=tol_feas=1e-8`, max_iter 150,
chordal decomposition/presolve/equilibration default, OMP/OPENBLAS=1.
Cone row order corrected to `[Zero(53), Nonnegative(44), PSDTriangle×40]`
(CLARABEL split the 22 realified PSD blocks into 40 cones after chordal
decomposition: 8,063 variables, 22,375 constraints, nnz(P)=0, nnz(A)=755,712).

| field | m=10 maxp | m=11 maxp |
|---|---:|---:|
| CLARABEL status | **MaxTime** | **MaxTime** |
| iterations | 1 | 1 |
| solve time (s) | 575.62 | 588.05 |
| wall time (s) | 577.15 | 589.23 |
| obj_val_primal (min −p) | −0.017532219051615734 | −0.016892194851244376 |
| implied p value (not feasible/bound) | 0.0175322190516157 | 0.0168921948512444 |
| obj_val_dual | −0.5158269342834967 | −0.5113152647603648 |
| r_prim | 0.475591559565622 | 0.475345447309066 |
| r_dual | 7.8603408389217595 | 7.90722055625765 |
| primal eq max abs residual | 1.5020802442443143e−14 | 5.3248854978149573e−14 |
| primal ineq max violation | 0.0016520333422305952 | 0.0023711975446639682 |
| min PSD primal eig (all 22 blocks) | **−1.9461965029046802** | **−1.954159857746391** |
| min PSD dual eig (all 22 blocks) | **−15.63126773059396** | **−16.515589017933916** |
| dual stationarity ‖Aᵀz+q‖∞ | 203.70671211498038 | 203.52746237579788 |
| bᵀz | 0.5158269342834967 | 0.5113152647603649 |

Raw files: `outputs/direct_m{10,11}_maxp_arrays.npz` contain `primal_x`,
`dual_z_ordered`, `dual_eq`, `dual_ineq`, ordered rhs/perm, all
`dual_psd_<block>` slack matrices and `primal_psd_<block>` matrices;
`x_sha256`:
m10 `9788da2315e90fc8787ee7eb880c4f41f8ae9ad18b8be2796d087585800c8502`,
m11 `d21a7a05fb96999e67116106633e51ded0a46186046bac84807412cb098b4ca4`;
arrays sha256:
m10 `dd177036fc13da5c3611631495c741a5fc7e9d0cbfb12f609c50ff82eeb837fd`,
m11 `be5a1c751a7a647f2bc6dd3e5b45270edaa5d1279f894c2416df7b0551d1f314`.

**Honest reading:** these are mid-iteration / time-limit points, not solutions.
Primal PSD blocks have eigenvalues near −1.95 and dual PSD matrices near −15.6;
r_prim≈0.48, r_dual≈7.9, dual stationarity≈204. They certify nothing; in
particular `bᵀz>0` with large stationarity is not a Farkas certificate and the
primal `p` estimates are not feasible. No `npa_degree4` manifest / verified
receipt can be emitted from these runs.

The full K model is too slow in this environment: first iteration alone took
~575–588 s on the available CPU (unloaded-CPU target was not achieved within
the session), so no m=10 calibration convergence or m=11 decision was reached.
No CVXPY was used for the primary run. Earlier Round-1 CVXPY attempt at m=3
was killed without status; not used here.

## (c) Reproduce

```bash
cd runs/round2/pod4_upper_round2/agents/lq-p4u-w06
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/r2_direct_k.py --m 10 --stage full --time-limit 240 --max-iter 150 --tol 1e-8 --tag maxp
# m=11 export was built separately (outputs/export_m11.log), then solved from export:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/r2_direct_k.py --m 11 --stage solve_exported --time-limit 300 --max-iter 150 --tol 1e-8 --tag maxp
```
`--stage build`/`export` build the exact reduction; build time ~143 s (m10) /
161 s (m11) under shared CPU, model assembly ~17–19 s, export ~4–5 s.

## What remains / next steps

- Run the full K lift with variable/equality elimination or sector reduction
  (Round-2 w01/w02/w05) on genuinely unloaded CPU; full 4,957-variable direct
  solve did not complete one interior-point iteration within ~10 min here.
- If a feasible/optimal point is obtained, emit the `npa_degree4` manifest /
  Pod-6 verifier receipt; no certificate is claimed here.
- All Round-1 corrections remain: `τ(HX)=τ(X)` false; `Σ_i B_i(Q)⪯H` false;
  `R_Q²⪰0` valid, `R_Q⪰0` not assumed.
