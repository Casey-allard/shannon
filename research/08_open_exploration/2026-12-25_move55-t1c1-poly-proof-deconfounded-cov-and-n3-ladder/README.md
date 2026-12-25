# Move 55 — `T1-C1` Polynomial Proof (`n=6`), `Cov(Y_Lov)` Kill, & Exact `N_3` Fourier Ladder

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `3.4 s`) · Zero-MM AST: **`11,436` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=31 failed=[]`**_

## Summary of Verified Results (Full Proofs in [`PROOF_NOTE_M55.md`](PROOF_NOTE_M55.md))

- **`55-A` (`m55a_t1c1_poly_certificate_wick.py`, `0.4 s`, `PASS`):**
  - **PROVED `Thm 55-A1` (`T1-C1` unconditionally proved at `n=6, c=2`):** $E_L(s) - (1+2s^3)^2 = -2\,m_4(L)\,s^3\,p(s)$ ($p(s) = s^3 - 2s^2 - s + 1$, $p'(u_1) = -2.2959 < 0$), exact remainder `0` on `207/207` codes (`m_4` counts `{0:17, 1:164, 2:26}`).
  - **Exact $\mathbb{Z}[u_1]$ LP transition:** `LP-1` ($m_1=m_2=0, m_w\ge 0$) proves `T1-C1` at `n=6` (`0.25474932`), **but** dips at `n=9` (`LP-2(m_3<=3) = 0.23395720`), `n=12` (`0.20181671`), `n=15` (`0.18193637`).
  - **New `n=9, c=3` discovery (`400/400` tight codes, `35` polys):** `R(s) = (E_L(s) - (1+2s^3)^3)/(s^3 p(s))` has **nonpositive even integer coefficients `r_k <= 0` on `400/400` codes**, `max_m3 = 3`, `min_mu = 0.25474932` (with non-product equality achievers `wt3p = 6`!).
- **`55-B` (`m55b_deconfounded_cov_and_n3_ladder_wick.py`, `3.0 s`, CLEAN `KILL`):** Deconfounded un-subsampled SA/ILS grower (`zero deletion bias`) + product sets prove `Cov(Y_Lov)` does **NOT** separate high-capacity sets from random/product sets: `I_367` (`+0.5846`) sits **below** `SA TOP` (`+0.6074 ± 0.0071`, `z = -3.20`), `I_1120` (`+0.6554`) sits below `I_33^2` (`+0.7603`) and `I_10^3` (`+0.8104`), and `I_3686/I_12143` match `I_10×I_367` and `I_33×I_367`. Retired `Cov(Y_Lov)`.
- **`55-C` (`N_neg` Fourier ladder, NEW INVARIANT BAND):** Exact `C_5` controls (`I_5, p=1 KF_ch, p=1 I_3^{ch}`): `rho_{0/1} === 0.0000`. On **all `C_7^{2..8}` + `I_10^3` + `I_33^2`**, even as `H_0` drops `19×` (`0.2715 -> 0.0141`), **`rho_{S_2/1} = q_I(S_2)/H_1(I)` stays locked in `[0.0703, 0.1267]`** (vs `C_5` defects `0.0314 -> 0.0131`), and **`e58_k1/e58_k0`** marches linearly `-0.0428 -> -0.1675` (`slope = -0.0208/coord`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M55.md`](PROOF_NOTE_M55.md) · [`m55a_t1c1_poly_certificate_wick.py`](m55a_t1c1_poly_certificate_wick.py) · [`m55b_deconfounded_cov_and_n3_ladder_wick.py`](m55b_deconfounded_cov_and_n3_ladder_wick.py) · [`m55a_out.json`](m55a_out.json) · [`m55b_out.json`](m55b_out.json) · [`checks/verify_move55.py`](checks/verify_move55.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move55-t1c1-poly-proof-deconfounded-cov-and-n3-ladder/checks/verify_move55.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 + B50 = 51`._
