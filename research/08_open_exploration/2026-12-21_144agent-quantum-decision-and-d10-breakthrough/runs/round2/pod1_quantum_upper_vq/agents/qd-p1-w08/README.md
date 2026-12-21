# qd-p1-w08 — Round 2: high-precision CLARABEL benchmark + scaling diagnosis on VQ model

| Field | Value |
| :--- | :--- |
| Agent | `qd-p1-w08` (worker 08, Pod 1) |
| Pod / round | `pod1_quantum_upper_vq` / Round 2 (task-41) |
| Campaign | `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/` |
| Write scope | only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w08/` |
| Model used | **corrected export** (VQ rows stored `-R`; `red4208_Apsd_colmajor.npz` sha256 `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`) |
| Status | **no CLARABEL solution / no certificate / no valid dual candidate**; timing + conditioning diagnostics only |

## 0. Bottom line (honest)

- **CLARABEL does not converge on the corrected reduced VQ model under the current loaded host.**
  With column-major svec (verified: `A_colmajor == A_rowmajor[perm]` blockwise; block 0
  perm matches the formula `(i,j) -> j(j+1)/2+i`), chordal decomposition **off** (faster than on):
  - setup **33.6 s**, memory **1.43 GB** after setup (**1.82 GB** peak);
  - **1 iteration completed** (iteration 0 + failed iteration 1) in **117.3 s** solve wall,
    i.e. ~**58 s per iteration** under load 165–377;
  - status **`NumericalError`** at iteration 1 with **step = 0**, **x = 0** (initial point only),
    dual objective −1.91035, `r_prim=0.9426`, `r_dual=764.4`, dual stationarity ‖Aᵀz+q‖∞=7.48e5,
    dual PSD min eig +0.765, dual nonneg min 0.143. The returned `z` is **cone-feasible but not
    dual-feasible** (stationarity off by ~7.5e5), so it is **not a dual candidate**.
  - fixed `p = 1/49` feasibility (corrected model, chordal off, added ZeroCone row):
    setup **32.75 s**, **killed by external 190 s timeout after iteration 0**; iteration 1 did
    not finish in the remaining ~155 s (load ~377). No receipt/arrays returned.
  - Chordal decomposition **on** (measured only on the *pre-erratum* export, see §1):
    setup 52.9 s, memory 2.29 GB, transformed 32 PSD cones → **88 cones**, variables
    4,208 → 9,381, constraints 34,489, nnz 6.82M; killed at 150 s after iter 0.
    It is slower and heavier than chordal off → use `chordal_decomposition_enable=False`.
- **Smaller valid submodel (`vq_triv`: all 22 prior blocks + 5 `_triv` VQ blocks; 27 blocks,
  30,374 PSD rows, 5.28M nnz)**: setup **16.69 s**, solve wall **93.88 s** for iteration 0 +
  failed iteration 1, memory peak 2.46 GB; again **`NumericalError` at iteration 1, step 0,
  x = 0**, dual stationarity 7.48e5, dual PSD min eig 0.765, dual nonneg min 0.143, bᵀz = 1.9104.
  Not a valid dual candidate (same failure mode as the full model). Column-equilibrated variant:
  setup 30.8 s, killed by 170 s timeout after iteration 0 row only (iter0: pcost 0, dcost
  −50.18, gap 50.18, pres 0.739, dres 2.25).
- **Corrected-sign VQ feasibility**: the lead's corrected SCS at ~iter 250 still reports
  p ≈ 0.0204 (no drop yet), so the VQ constraint likely **does not exclude m=11**.
  My CLARABEL runs neither confirm nor refute this; no certificate and no bound is claimed.
- **Model sign erratum**: the initial 11:11 ET export stored VQ rows as +R (enforced K_V ⪯ 0,
  invalid). My first chordal-ON benchmark (started ~11:18 ET) is **discarded**
  (`outputs/logs/bench_full_maxp_PRE_ERRATUM_obsolete.log`, kept only as timing note). All runs
  from 11:25 ET onward record the corrected sha256 in their receipts
  (`outputs/bench_*_arrays.npz`, `w08_vq_findings.json`).

## 1. Files

Scripts (`scripts/`):
- `run_clarabel_vq.py` — direct CLARABEL driver for `model/VQ_red4208_*` column-major svec:
  builds `[Aineq; Apsd_colmajor]`, cones `[NonnegativeConeT(44), PSDTriangleConeT(dims)]`,
  optional fixed-p equality (`ZeroConeT(1)`), optional block subsets (`full`, `vq_triv`,
  `triv_only`, `vq_triv_plus_old`), optional column equilibration, chordal/equilibrate/presolve
  toggles, records model SHA-256, setup/solve wall, peak RSS, status, residuals, per-block
  primal/dual min eigenvalues, and saves `x,z,s` arrays.
- `conditioning_vq.py` — structural / scaling diagnostics: zero rows, block structure, column &
  row norm ranges, column equilibration, valid PSD diagonal congruence `D S D`, T-map family
  distributions. Writes `outputs/vq_conditioning.json`.
- `compile_w08_vq.py` — compiles receipts + logs into `outputs/w08_vq_findings.json`.

Outputs (`outputs/`):
- `w08_vq_findings.json` — machine-readable summary (erratum, hashes, timing table, conditioning,
  honest conclusion).
- `vq_conditioning.json` — full conditioning/equilibration diagnostics.
- `bench_full_maxp_nochordal.json` + `_arrays.npz` — full corrected model, max-p, chordal off
  (NumericalError iter1; arrays x=0, z, s).
- `bench_vq_triv_maxp.json` + `_arrays.npz` — `vq_triv` submodel max-p (NumericalError iter1).
- `logs/` — raw Clarabel verbose logs for every run, incl. `bench_full_maxp_PRE_ERRATUM_obsolete.log`
  and `PRE_ERRATUM_NOTE.txt`.
- `MANIFEST_SHA256.json` — SHA-256 of all files in this agent directory.

Root: `submission.json`, `README.md`.

## 2. Column-major verification and model hashes

- Verified `A_full_colmajor == A_full_rowmajor[perm, :]` (0 differing nnz), `perm` is a
  bijection of 0..33,047, and for block 0 (n=42) `perm` equals
  `[rm_idx(i,j,42) for j in range(42) for i in range(j+1)]`, i.e. CLARABEL
  `PSDTriangleConeT` column-major upper-triangle order. `b_psd` nonzero only at row 3444
  (`old:M2_triv` (0,0) constant = 1; fixed under the blockwise permutation since (0,0) is first
  in both orders), `b_ineq` nonzero only row 1 (=1, `Np<=1`), `qred[0] = -1`.
- Corrected hashes loaded by my runs (sha256):
  - `VQ_red4208_Apsd_colmajor.npz` = `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724`
  - `VQ_red4208_Aineq44.npz` = `4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c`
  - `VQ_red4208_q.npy` = `7049a514fa578282ca2162ce2b8053ee001b8bdaa01b7960da34c78231482735`
  - `VQ_psd_dims.npy` = `b316ca5abfa8e38b44a1f5f61528557389c300400f6f971220b7a8e5645a7909`
  - `VQ_MODEL_SHA256.json` = `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`

## 3. CLARABEL timing table (all corrected-model runs unless marked)

| tag | blocks | settings | setup | solve wall | iters | status | notes |
|---|---|---:|---:|---:|---:|---|---|
| `bench_full_maxp_nochordal` | full (32 blocks, 33,048 PSD rows) | chordal off, max-p, tol 1e-8, max_iter 10 | 33.64 s | 117.33 s | 1 | **NumericalError** | x=0; r_prim 0.9426, r_dual 764.36, dual obj −1.91035, ‖Aᵀz+q‖∞ 7.48e5; mem 1.43 GB setup / 1.82 GB peak |
| `bench_full_fixedp1_49` | full | chordal off, fixed p=1/49, ZeroCone(1), tol 1e-8 | 32.75 s | >155 s (killed at 190 s) | 0 completed (iter0 only) | timeout | no arrays; mem 1.97 GB |
| `bench_vq_triv_maxp` | `vq_triv` 27 blocks, 30,374 rows, 5.28M nnz | chordal off, max-p | 16.69 s | 93.88 s | 1 | **NumericalError** | x=0; r_dual 678.04; stationarity 7.48e5; dual PSD min eig 0.765; mem peak 2.46 GB |
| `bench_vq_triv_maxp_coleq` | `vq_triv` | + column equilibration (`z=diag(s)y`) | 30.82 s | >139 s (killed at 170 s) | 0 completed (iter0 only) | timeout | iter0 dcost −50.18, pres 0.739, dres 2.25 |
| `bench_full_maxp` (PRE-ERRATUM, obsolete) | full | chordal **on**, max-p | 52.91 s | >97 s (killed at 150 s) | 0 completed | timeout | invalid sign; chordal: 32→88 cones, vars 4,208→9,381, cons 33,092→34,489; mem 2.29 GB |

Host load average during runs: **165–428** (8 cores); `OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=1`;
CLARABEL reported `faer 64-bit (8 threads)` internally. Peak RSS includes the Python matrix
loading (~0.43–0.48 GB after model build).

**Why CLARABEL fails:** iteration 0 prints `pcost 0, dcost −1.9104, gap 1.91, pres 0.943,
dres 764`, then the first step length is **0.00e+00** and CLARABEL terminates with
`NumericalError`. The same failure occurs for full and `vq_triv` (identical initial dual
−1.9103543619 and stationarity 7.48e5), i.e. it is driven by the model scaling / initial point,
not by the particular block subset.

## 4. Conditioning / equilibration diagnosis (`vq_conditioning.json`)

Reduced model (`VQ_red4208`, column-major):
- `Apsd` **33,048 × 4,208**, nnz **6,811,320** (density **4.90 %**), 0 explicit zeros;
  **5,282 structurally zero rows** (16.0 %), 27,766 active rows; no zero columns.
- Column nnz: 18 … 6,016 (median 1,392). Row nnz (nonzero rows): 1 … 1,299 (median 80).
- **Column norms:** 3.674 … 5,633.73 → ratio **1,533×**.
  By T-map family: old (392) 5.66 … 5,633.7 (median 178.9); X (20) 16.97 … 27.71;
  E (1,463) 3.674 … 607.3; T (1,711) 5.196 … 856.7; 622 elimination-combination columns
  ("other") also present. (T is 4,957×4,208 CSR with 18,745 nnz.)
- **Row norms (nonzero):** 2.08e-32 … 3,762.27 → ratio ~1.8e35; many rows are
  numerically tiny/zero — these dominate any naive scaling.
- `Aineq` (44 × 4,208, 202 nnz): rows 7, 11, 23 are identically zero with b=0 (harmless
  `0>=0`); the only nonzero rhs is row 1 (`Np<=1`, row norm 49).
- 32 PSD blocks: dims sum 1,219; svec rows 33,048; active 27,766; zero rows 5,282;
  **36 unused indices** (diag-zero) → exact block shrink would give dim sum **1,183** and
  svec rows **31,722** (only ~4 % smaller; not applied to the solver runs).
- Naive dense KKT size n+m = 4,208 + 33,092 = **37,300** (~11.1 GB if dense); CSC A
  ~82 MB; actual CLARABEL sparse factorization setup 16.7–33.6 s, iteration ~47–60 s.

Equilibration experiments (no solve):
- **Column equilibration** (`z = diag(s) y`, `s_j = 1/||A_col_j||₂` over `[Aineq; Apsd]`):
  col norms become [0.557, 1.000]; `s` ∈ [1.775e-4, 0.2722]; max |entry| 0.830. Row norms of
  the active PSD rows remain 2.81e-34 … 5.21 (median 0.146).
- **Valid PSD diagonal congruence** (`S_k → D_k S_k D_k`; svec entry (i,j) scaled by d_i d_j;
  generic per-row Ruiz on PSD rows is **not** cone-valid): on the column-equilibrated matrix,
  `d` ∈ [0.673, 124.18]; median active row norm 0.146 → 0.831, max 55.17, min ~3e-34;
  max |entry| 37.6. Tiny/zero rows remain the dominant dynamic-range problem.
- CLARABEL's internal Ruiz (min_scale 1e-4, max_scale 1e4, 10 iter) cannot repair the
  tiny-row dynamic range; combined with the accurate tol=1e-8 this yields the step-0
  `NumericalError`.
- Structural block shrink to remove the 36 unused indices (exact PSD equivalence) would only
  reduce rows to 31,722; not run. Disabling chordal decomposition is recommended
  (32 cones, vars 4,208, setup 33.6 s vs 88 cones, vars 9,381, setup 52.9 s).

## 5. Dual-candidate / Farkas status

- Full corrected model max-p: no iterate beyond x=0; `z` from the failed second iteration is
  cone-feasible (dual PSD min eig +0.765, dual nonneg min 0.143) but `‖Aᵀz+q‖∞ = 7.48e5`;
  `bᵀz = 1.91035`. It is therefore **not** a dual-feasible point and certifies nothing.
- `vq_triv` submodel: identical situation (`x=0`, dual stationarity 7.48e5, dual PSD min eig
  0.765). **No valid dual candidate was obtained** from the submodel.
- Farkas/feasibility: no certificate, no dual bound, no accepted manifest. The corrected
  empirical picture (lead SCS p≈0.0204 at iter 250) is that the VQ-strengthened model is
  still feasible near p=1/49, so a Farkas infeasibility certificate is not expected; w08's
  CLARABEL runs did not produce any feasible point either.
- Dual-only Farkas formulation (unchanged from Round 1): `min bᵀz s.t. Aᵀz = e_p, z∈K*`
  equals `p_max ≥ 0`; a negative-margin certificate would require `p_max ≤ 0`. Not solved.

## 6. Reproduction

```bash
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w08
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/conditioning_vq.py
# full model max-p benchmark (~150 s on loaded host; wrap with `timeout 190`)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  timeout 190 /opt/homebrew/opt/python@3.15/bin/python3 -B -u -W error \
  scripts/run_clarabel_vq.py --tag bench_full_maxp_nochordal --objective maxp \
  --time-limit 120 --max-iter 10 --tol 1e-8 --chordal off
# fixed p=1/49 feasibility
... scripts/run_clarabel_vq.py --tag bench_full_fixedp1_49 --objective fixedp \
  --fixed-p 0.02040816326530612 --time-limit 120 --max-iter 4 --tol 1e-8 --chordal off
# smaller valid submodel (triv-sector VQ blocks only, 27 blocks)
... scripts/run_clarabel_vq.py --tag bench_vq_triv_maxp --blocks vq_triv \
  --objective maxp --time-limit 130 --max-iter 4 --tol 1e-8 --chordal off
... scripts/compile_w08_vq.py
```

All reads are read-only (`model/*`, prior campaign). Writes only under this agent directory.
No `__pycache__`/`.pyc`/binaries; no protected paths touched.

## 7. Proof-status ledger

| Claim | Status |
|---|---|
| Column-major svec order verified against rowmajor perm | verified exact (0-diff; block-0 formula match) |
| Corrected model loaded (sha256 `5fcc30dc…`) | recorded in every post-11:25 receipt; pre-erratum run discarded |
| CLARABEL setup / per-iteration cost (chordal off, full) | 33.6 s setup, ~58 s/iter, 1.82 GB peak |
| CLARABEL solution / feasible point / dual bound | **none** (`NumericalError`, step 0, x=0) |
| Fixed p=1/49 feasibility via CLARABEL | not completed (timeout after iter0 at 190 s) |
| `vq_triv` submodel dual candidate | **none** (same NumericalError; stationarity 7.48e5) |
| `alpha*(C7⊠2) <= 10` certificate / Farkas dual | **none** from w08 Round 2 |
| Corrected VQ model excludes m=11? | not evidenced: corrected SCS p≈0.0204 (lead); w08 CLARABEL inconclusive/no certificate |
