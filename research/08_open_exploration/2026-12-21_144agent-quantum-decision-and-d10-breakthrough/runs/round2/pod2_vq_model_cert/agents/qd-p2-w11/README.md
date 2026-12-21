# qd-p2-w11 — Round-2 independent V_Q-model audit / SDP feasibility attempt

**Agent:** `qd-p2-w11` (Pod 2 `pod2_vq_model_cert`, task-42, tree-a7e8c2de89848c9d)
**Assignment:** independent SDP feasibility/dual attempt for the strengthened
m=11 V_Q degree-4 clique-localizer model from Pod1's exported interface/model.
**Status:** numerical diagnostics only; **no certificate**, no exact dual, no
claim that the corrected model is infeasible or feasible.

## Bottom line

1. **Sign bug confirmed in the initial Pod1 export.** Model directory SHA
   `bcc79eda…` (VQ_MODEL_SHA256.json) had VQ PSD rows 19496..33047 equal to
   **+R_k** while old rows were `-R`. The conic slack `b-Ax` was therefore
   `-svec(K_V)`, enforcing `K_V ⪯ 0` (invalid). Pod1 re-exported at
   2026-12-21T16:23:35Z (`VQ_MODEL_SHA256.json` sha
   `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`;
   rowmajor PSD file sha
   `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`).
   Current export verified independently: `max|A_vq + R_k| = 0.0`; use **as-is**
   (do NOT negate again).
2. **Corrected V_Q model is numerically near-feasible at the p cap, not
   infeasible.** Independent bounded SCS 3.4.0 on the corrected full model
   (`max p`, 240 s budget, 501 iterations, OMP/OpenBLAS 1 thread):
   - status `solved (inaccurate - reached time_limit_secs)`;
   - `p_primal = x[0] = 0.02040983760327446` (pobj `-0.0204098376`),
     `p_dual_bound = -dobj = 0.02040986777464692` (dobj
     `-0.0204098678`); both within ~1.7e-6 of `1/49 = 0.0204081633`, i.e.
     at the `49p<=1` cap;
   - raw conic residual `max|b-Ax-s| = 1.1244356508645081e-3`
     (SCS res_pri `1.1244e-3`, res_dual `1.1320e-3`, gap info
     `3.02e-8`, comp_slack `0.0`);
   - equality residual max `2.53e-8`; inequality minimum slack
     `-8.204e-5` (violation `8.20e-5`);
   - min primal PSD eigenvalue **`-9.244638250478405e-5`**
     (worst block `old:E_triv`, block index 8); 16/32 blocks have a tiny
     negative eigenvalue; **VQ worst block min eig `-2.69e-10`**
     (`VQ:A1_std`), with VQ blocks 24–31 all positive (see JSON);
   - min dual PSD eigenvalue `-1.06e-16` (PSD at machine precision);
     min nonneg dual `0.0`; raw dual stationarity max `1.132e-3`;
   - dual cone block signs from `y` are numerically PSD.
   **This is an inaccurate first-order point, not a feasible solution or
   certificate.** No `<1e-12` feasibility is claimed; it only shows the
   corrected strengthened relaxation has an approximate maximum at the cap
   `p≈1/49`, so it provides no exclusion at m=11.
3. **Independent agreement:** lead `qd-pod2`'s independent corrected-model SCS
   receipt (`../qd-pod2/outputs/lead_scs_corrected.json`, 405 iters/274 s)
   reports `p=0.020408282198113803`, pobj/dobj `-0.0204082822/-0.0204140180`,
   res_pri `9.72e-5`, res_dual `1.07e-3`, min PSD eig `-1.184e-4`
   (`old:E_triv`), VQ worst `-1.06e-6`. Both runs land at the cap to ~1e-6
   despite different iteration paths. **Pre-fix `p≈1.70e-4` came from the
   sign-inverted invalid model and must not be cited as evidence.**
4. **Direct CLARABEL 0.11.1 attempts failed numerically at iteration 1**
   (`NumericalError`, zero step, x=0) on the corrected full model in four
   configurations: (a) full `feas_p1` with default chordal decomposition ON
   (chordal split 32→88 PSD cones, 10130 vars, 103s), (b) full `feas_p1`
   with chordal OFF and 4 threads (74 s), (c) full `maxp` with chordal OFF,
   1 thread (50 s), (d) reduced 4208-var `maxp` with chordal OFF, 1 thread
   (179 s). No meaningful primal/dual value or certificate was obtained;
   reported `obj_val`/`obj_val_dual` at the failed iterate are not bounds.
   See outputs `clarabel_*.json`.

## Model validation performed (`scripts/solve_vq_clarabel.py`)

- Independent SHA-256 verification of every file listed in
  `VQ_MODEL_SHA256.json`: 0 mismatches on the current corrected export.
- COLUMN-major realified svec → real symmetric block reconstruction
  (`svec_col_to_mats`) verified on two points:
  - Round-1 `scs_probe_x` mapped to full `x = T x_red`:
    `clique_K min eig = -2.5312e-18` (interface `K_0≈-1.6e-17`),
    **`VQ min eig = -0.042622297525739775`** (interface
    `-0.042622297525739636`). Exact match.
  - Round-1 post-VQ `scs_vq_x.npz` (4957 vars): overall min PSD eig
    `-1.2767528853957488e-5` (`old:M2_triv`), `clique_K min
    -3.950e-8`, `VQ min -2.1265e-6`; eq residual max `4.965e-8`, ineq
    violation max `1.624e-8`.
- Current-model sign check: rows 19496..33047 satisfy `A_vq = -R_k`
  (max abs diff from `-(VQ blocks)` = 0.0); initial pre-fix export had
  `+R_k`. The old `validate_full.json` records the pre-fix export at
  `scs_vq_x` (`sha bcc79eda…`).
- SCS assembly used row-major realified sqrt2 svec rows with row order
  `[zero equalities, nonnegative inequalities, PSD blocks]` and cone
  `{"z":749, "l":44, "s":[32 dims], "q":[], "ep":0, "p":[]}` (validated on a
  tiny mixed zero/linear/PSD problem).
- CLARABEL assembly used COLUMN-major svec rows (-R), cones
  `[32×PSDTriangleConeT(d), NonnegativeConeT(44), ZeroConeT(n_eq)]`,
  `A x + s = b`, exact `P=0`; sign/rows confirmed by the block-eigenvalue
  validation above. Both full (4957 vars) and equality-eliminated reduced
  (4208 vars, `T_4208`) variants were attempted.

## Runs (all under `outputs/`)

| run | variant | status | iters | p / x0 | time | key diagnostics |
|---|---|---|---:|---:|---:|---|
| `scs_maxp_full_corrected` | full, SCS 3.4.0, 240 s, eps 1e-7 | solved (inaccurate, time limit) | 501 | **0.0204098376** | 283.9 s | raw res 1.124e-3; min PSD eig -9.245e-5; VQ worst -2.69e-10 |
| `clarabel_feas_p1_full` | full, chordal ON, 180 s | NumericalError | 1 | x=0 | 50.5 s solve / 53.4 s total | step 0; no bounds |
| `clarabel_feas_p1_full_direct` | full, chordal OFF, 4 threads | NumericalError | 1 | x=0 | 73.8 s solve | step 0; no bounds |
| `clarabel_maxp_full_t1` | full maxp, chordal OFF, 1 thread | NumericalError | 1 | x=0 | 49.7 s solve | step 0; no bounds |
| `clarabel_maxp_reduced_t1` | reduced 4208 maxp, chordal OFF, 1 thread | NumericalError | 1 | x=0 | 178.6 s solve | step 0; no bounds |

*`feas_p1` = add equality x[0]=1 and zero objective; `maxp` = minimize
`q^T x` with `q=-e_0`. Note the exported cap `49p<=1` means the direct
physical feasibility target in this model is `p≈1/49`, not `p=1`; the
`feas_p1` runs failed before giving information.*

## Files

- `scripts/solve_vq_clarabel.py` — model hash check, explicit COLUMN-major
  Clarabel assembly, validation mode (`--mode validate`), bounded CLARABEL
  `maxp`/`feas_p1` solves, raw residual/PSD/dual diagnostics.
- `scripts/solve_vq_scs.py` — independent SCS direct assembly (ROW-major
  svec, corrected export), bounded `maxp`/`feas_p1`, block min-eig audit.
- `outputs/validate_full.json` — validation on initial pre-fix export
  (sha `bcc79eda…`; kept only as sign-erratum provenance).
- `outputs/validate_fixed_full.json` — validation on current fixed export
  (sha `ab7f1a54…`).
- `outputs/clarabel_*.json` + `*_solution.npz` — failed bounded CLARABEL
  attempts (x/z/s saved, all x=0 at NumericalError).
- `outputs/scs_maxp_full_corrected.json` +
  `outputs/scs_maxp_full_corrected_solution.npz` — bounded corrected-model
  SCS diagnostic (p, dual, residuals, per-block PSD min eigenvalues).
- `outputs/round2_summary.json` — consolidated hashes, sign audit,
  validation numbers and run summary.
- `logs/*.log` — full captured solver logs.

## Honesty / exactness

- No feasible m=11 point, no residual `<1e-12`, no rational/exact Farkas
  dual, no `povm_code` certificate; `alpha*(C7⊠2) in {10,11}` unchanged.
- SCS status `solved (inaccurate - reached time_limit_secs)` is not a
  certificate; the `p_dual_bound` derived from `-dobj` exceeds `1/49` by
  1.7e-6 and is inconsistent with strict duality at this accuracy.
- CLARABEL NumericalError at iter 1 yields no evidence for feasibility or
  infeasibility; its dual iterate is not a valid dual bound (raw dual
  stationarity huge).
- Writes confined to this agent directory; no subagents; no git; no installs;
  every Python command used `CUDA_VISIBLE_DEVICES=""` and
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
