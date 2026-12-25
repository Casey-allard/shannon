# Move 54 — 3-Branch Contradiction Sprint (`T1-C1` Proof, `S_{0.5}` Void Escape, & `Cov(Y_Lov)` Null)

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`) · Zero-MM AST: **`12,130` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=28 failed=[]`**_

## Results Summary (Full Proofs & Caveats in [`PROOF_NOTE_M54.md`](PROOF_NOTE_M54.md))

- **`54-A` (`m54a_t1c1_algebra_and_nl_wick.py`, `1.1 s`, `PASS` LB / `REFUTED` uniqueness):**
  - **PROVED `Thm 54-A1` & `Thm 54-A2`:** Exact `m_1 = m_2 = 0` (`207/207` `n=6,c=2`), exact `Thm G13` (`err <= 5.42e-19`), exact Lovász-dual derivative identity (`err = 1.11e-16`), and mandatory **`c_1(xi) >= 1, c_2(xi) >= 1`** on every $N_3(\xi)=1$ vector in $A_j^+$ (`0` violations across all `207` `n=6`, `5,247` `n=7`, and `20,119` `n=9` tight codes!).
  - **REFUTED `T1-C1`'s $B_n$-uniqueness clause:** All `17` equality achievers at `n=6, c=2` share `mw = [1,0,0,4,0,0,4]` (`mu(u_1) = 0.25474932`), **but** split into **`2` $L^\perp$ weight-spectrum classes**: `1` product `(H^\perp)^2` (`12` wt-3 vectors) + **`16` non-product twists** (`6` wt-3 vectors). Lower bound survives `0` counterexamples (incl. `C_7^{3..5}@0.580` unrestricted nonlinear ILS: `beat_hperp = False`).
  - Reduced open linear inequality: $\frac{1}{n}\sum_{j=1}^n\sum_{\xi \in A_j^+} c_2^{c_1(\xi)-1} c_3^{c_2(\xi)-1} \le 1$.
- **`54-B` (`m54b_void_escape_and_cov_null_wick.py`, `100.7 s`, `KILL`):** Exact `C_5` controls (`I_5, p=1 KF_ch, p=1 I_3^{ch}`): `gain === 1.000000, VarY === 0, S_{0.5} === 0`. Exact gap identity $E_{u_1}(S_1+S_2) = 1/|I_n| - 1/\vartheta_7^n$ (`err = 1.43e-17`). Although `S_{0.5}` lies `50%–79.9%` outside $S_n$ (`153,439 / 191,959` at `C_7^8`), dumping $I_n \cup S_{0.5}$ fails (`0.943 -> 0.162`) and **unrestricted batched KKT void-escape from $I_n$ stays `bulk = False` (`gain = 1.0000–1.0127, bar_mu <= 0.075`) across all `C_7^{3..8}` and `s_0 in [0.575, 0.620]`**.
- **`54-C` (Exact-density-matched `Cov(Y_Lov)` audit, nuanced `PASS`):** Subsampling `I_108/I_367/I_1120` to exact greedy-MIS sizes yields monotonic divergence **`z = +3.65 (C_7^4) -> +5.24 (C_7^5) -> +20.86 (C_7^6)`** (`real_sub` locked at `+0.660..+0.672` vs `greedy_sub +0.590..+0.603`). *Honest caveat flagged:* on `C_7^{4,5}`, full `I_n` matches `greedy_full` (`z = +0.15, -0.11`), so deletion-induced cavities drive `real_sub` there; Move 55 must compare **un-subsampled** `I_10^3, I_33^2, I_1120, I_3686, I_12143` against equal-size SA/ILS random IS.

## Artifacts & Reproduce

- [`PROOF_NOTE_M54.md`](PROOF_NOTE_M54.md) · [`m54a_t1c1_algebra_and_nl_wick.py`](m54a_t1c1_algebra_and_nl_wick.py) · [`m54b_void_escape_and_cov_null_wick.py`](m54b_void_escape_and_cov_null_wick.py) · [`m54a_out.json`](m54a_out.json) · [`m54b_out.json`](m54b_out.json) · [`checks/verify_move54.py`](checks/verify_move54.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move54-t1c1-proof-s05-void-escape-and-cov-null/checks/verify_move54.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 + B50 = 51`._
