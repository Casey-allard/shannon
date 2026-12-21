# lq-p4u-w02 — Round 2 (R2-5, task-32): direct CLARABEL on smaller degree-4 clique-localizer lifts

**Agent:** `lq-p4u-w02` (seat 2, Pod 4 Upper Round 2, pod `pod4_upper_r2`)
**Tree:** `tree-cf3b9aaf4be9b9c1` · **Tasks:** `lq-reallocate` / shared `task-32` · **Order:** `SYNC_01.md` §R2-5.

## Bottom line (honest)

**No valid dual certificate, no positive-margin exclusion, no objective bound and no m=11 decision were obtained.** All direct-CLARABEL attempts on the smaller lifts returned numerical failures (`NumericalError`) or an inaccurate status whose reported primal/dual point violates the PSD/stationarity conditions massively. Therefore `alpha*(C7 box C7)` remains `in {10,11}` from this work and **m=11 is undecided by w02**.

| mode | m | vars | blocks | nnz | task | status | CLARABEL p | primal min block eig | dual min block eig | dual stationarity | b^T z | time |
|---|---:|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---:|
| X (old+L_H2) | 11 | 412 | 22 | 154666 | maxp default+colnorm | NumericalError | 2.81e-5 | **-35.37** | 0.00311 | 0.4075 | 0.015168 | 76.4 s |
| X | 11 | 412 | 22 | 154666 | maxp tight, unscaled | NumericalError | 9.75e-6 | **-26.24** | 5.90e-6 | 0.7660 | 6.53e-5 | 77.7 s |
| X | 11 | 412 | 22 | 154666 | phase1 colnorm+block-frob | AlmostSolved | 2.98e-9 (t=2.70e-10) | **-0.176** | 8.47e-12 | 5.22e-6 | 1.20e-12 | 152.9 s |
| X (calibration) | 10 | 412 | 22 | 154668 | maxp default+colnorm | NumericalError | 1.25e-5 | **-59.36** | 2.87e-5 | 0.1846 | 0.005996 | 140.0 s |
| X (calibration) | 10 | 412 | 22 | 154668 | maxp tight, unscaled | AlmostSolved | 4.87e-8 | **-173.30** | 3.00e-8 | 0.00240 | 2.47e-7 | 199.6 s |
| E (old+L_B²) | 11 | 1855 | 22 | 493971 | maxp default+colnorm | NumericalError | 2.13e-6 | **-0.1776** | 3.99e-5 | 0.0369 | 7.90e-5 | 357.0 s |
| E | 11 | 1855 | 22 | 493971 | maxp tight, unscaled | NumericalError | 4.55e-7 | **-0.0439** | 3.26e-6 | 0.1321 | 6.50e-6 | 379.3 s |

All listed primal residuals satisfy the linear equalities/inequalities to ~1e-8 or
better, but the **PSD blocks have huge negative eigenvalues** (or, for phase-I,
the original (unshifted) blocks do) and the dual stationarity residual
`||A^T z + q||_inf` is not small. These points are **not primal feasible, not
dual feasible, and not certificates**. In particular the dual `b^T z ≈ 0.015`
is only a bound on `p` if the dual is feasible, which it is not; it is not an
upper bound on `alpha*`.  The R2-5 wording "dual objective < 11" does not match
this max-p normalization (the objective is `max p`, `p=tau(A_a)`; exclusion of
m=11 would require a valid dual bound `b^T z <= 0`, or a phase-I Farkas
certificate `b^T z < 0` with dual cone feasibility and `A_orig^T z=0`). No such
receipt exists here.

## What was run (exact instances, copied w05 pipeline)

Scripts copied from Round 1 `upper/agents/lq-p4u-w05/` into this Round-2
directory (`scripts/direct_sdp.py`, `scripts/clique_data.py`,
`scripts/d4_conditioning.py`, `scripts/npa3_data.py`), with only path
adjustments so outputs land in this agent directory. `scripts/run_one.py` is
the w02 driver: builds the requested `clique_data` mode at `(m, mode)` and
calls direct CLARABEL (`clarabel.DefaultSolver`) through w05's realified
svec layer, then saves the compact receipt JSON and primal/dual vectors
(`x`, `z`, `s`) in compressed `.npz` plus SHA-256 of each vector.

Environment for every run: `CUDA_VISIBLE_DEVICES=""`,
`PYTHONDONTWRITEBYTECODE=1`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; CLARABEL 0.11.1,
no SCS, no CVXPY in these runs, no package installs, no writes outside this
directory. CPU load was ~300-380 throughout (all 144 agents active); timings
include that load.

Modes built and run by w02:
- **X** = old degree-3 baseline (392 vars, 12 realified blocks, 53 equalities,
  44 inequalities) + `L_{H^2}` blocks (10 real symmetric blocks
  `[21,10,6,3,12,6,12,6,24,12]`); 412 vars, 22 blocks, 154,666 svec nnz.
- **E** = old baseline + `L_{B_0(Q0)^2}` blocks (10 Hermitian blocks, realified);
  1855 vars (392+1463 E), 22 blocks, 493,971 svec nnz.
- **HE** and **HmB** were **not run** (round-2 time / CPU-load budget; HmB has
  4,957 variables and dense new columns). No result is claimed for them.

Settings: `maxp_default` = CLARABEL default settings with column-equilibrated
variables `x_i = y_i/||column_i||_2`; `maxp_tight_none` = unscaled variables with
`tol_gap_abs=tol_gap_rel=tol_feas=1e-9`; `phase1` = column-norm + block
Frobenius scaling, minimize `t>=0` with blocks shifted by `t I` and
inequalities relaxed by `t`.

## Interpretation / falsifier

* **m=10 calibration did not succeed numerically either** for mode X: both
  runs returned NumericalError/AlmostSolved with large negative primal block
  eigenvalues. This is a conditioning failure of the direct run (new
  degree-4 variables appear only in zero-constant PSD blocks and are unbounded
  from above, so the feasible set has directions that make the unscaled IPM
  ill-conditioned), not evidence of infeasibility (m=10 is classically
  feasible with p≈1/49 and is feasible in the old degree-3 baseline direct
  run recorded by w05).
* **m=11** therefore has neither a positive-p feasible point nor an
  infeasibility/Farkas certificate from w02.  `alpha*(C7^2)` is unchanged.
* Any future claim of exclusion from these lifts must supply: status
  certificates with `tol_feas` satisfied, all primal block min eigenvalues
  >= -tol, dual block min eigenvalues >= -tol, dual stationarity small, and
  either a valid dual bound on `p` or a phase-I Farkas vector with `b^T z < 0`
  and `A_orig^T z ≈ 0`; plus saved block/equality matrices and hashes. None is
  present in this submission.

## Files

| path | content |
|---|---|
| `scripts/direct_sdp.py` | w05 direct CLARABEL layer (copied, read-only reuse) |
| `scripts/clique_data.py` | w05 mode builder for old/X/E/HE/HmB/K (copied, path fixed) |
| `scripts/npa3_data.py` | old degree-3 NPA data loader (copied, path fixed) |
| `scripts/d4_conditioning.py` | w05 conditioning driver (copied, path fixed) |
| `scripts/run_one.py` | w02 driver for one (mode,m) with receipt + vector saving |
| `outputs/run_X_m11.json`, `_arrays.npz` | mode X m=11 receipts + vectors |
| `outputs/run_X_m10.json`, `_arrays.npz` | mode X m=10 calibration attempt |
| `outputs/run_E_m11.json`, `_arrays.npz` | mode E m=11 receipts + vectors |
| `outputs/log_X_m11.txt`, `log_X_m10.txt`, `log_E_m11.txt` | captured stdout |
| `submission.json` | structured claim/status/evidence |

Vector SHA-256 values and array shapes are embedded in each `run_*.json`
under `x_sha256`, `z_sha256`, `s_sha256`; file SHA-256:
```
0cd41b70715a135ba1581aa145f681a70d4ccfede043237d5cfbebfe0c49387e  outputs/run_E_m11.json
5b274286691bfb7ee201125093010d7662bdfd735703d44045afe2a9e15d3b29  outputs/run_X_m10.json
6db9945da97a97256429122fec110765010ff2d05ea875d49002ce161f424076  outputs/run_X_m11.json
76cd071bf921a04ddbeeac9f7008f189f8c572fc992f978325378e806ca1f29a  outputs/run_E_m11_arrays.npz
ce46a1e4548c8d6b459f1f6e0096458e20d1c659a7c66f25ad772a2ad8ecc611  outputs/run_X_m10_arrays.npz
d93166dd8573a60bc912285b6b13e833a72f5adba66d60c991cafd74132d0bcd  outputs/run_X_m11_arrays.npz
```

## Reproduction

```bash
cd .../runs/round2/pod4_upper_round2/agents/lq-p4u-w02/scripts
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_one.py --mode X --m 11 --tasks maxp,phase1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_one.py --mode X --m 10 --tasks maxp
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_one.py --mode E --m 11 --tasks maxp
```
Under the observed campaign CPU load each run took 6-16 min wall, dominated
by rebuilding the sparse reduced blocks.
