# Move 57 — `Thm 57-A1` Line Formula, `n=15, c=5` `R_k<=0` Census, Flux Balance, & 5-Number Audit

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `2.8 s`) · Zero-MM AST: **`15,921` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=38 failed=[]`**_

## Summary of Verified Results (Full Proofs in [`PROOF_NOTE_M57.md`](PROOF_NOTE_M57.md))

- **`57-A` (`m57a_conj55a2_n15_macwilliams_lp_wick.py`, `0.7 s`, `PASS`):**
  - **`Thm 57-A1` (Exact Line Formula for `s^3 R_L(s)`):** Verified across `207/207` `n=6, c=2` tight codes at 9 points including `u_1, u_2, u_3`, **`max_err = 1.07e-14`**.
  - **Exact `Fraction` Simplex LP (`r_k <= 0` cuts):** `R_0, R_1 <= 0` (`m_3 <= c, m_3 + m_4 <= c`) **completely closes `n=9` (`j*=1`, `0.254749`)** without needing `E_1 >= 27`; `j*=4` closes `n=12`; `j*=7` closes `n=15`.
  - **`n=15, c=5` Meet-in-the-Middle (`3^8+3^7`, `0.21 s`, self-check `diff=0`):** **`6,137/6,137`** tight codes (`416` distinct polys): `rem_bad=0`, **`R_pos_coef=0`**, `R_u1_pos=0`, `R_u2_pos=0` (`R_u3_pos=1,740`), `E_1<243: 0`, `mu<mu_hp: 0`, **`max_m3=5`**, **`max(m_3+m_4)=5`**. Total `Conjecture 55-A2`: **`0` counterexamples across `18,659` tight codes (`n=6,7,9,12,15`)!**
  - **`n=6` Exact Nonlinear Fiber-Twists:** **`20/20`** obey `bad_rem=0` AND **`all_q_nonpos=20/20`** (`max_q=0`).
- **`57-B` (`m57b_flux_identity_and_candidates_wick.py`, `2.1 s`, `FLUX_EXACT_ATTENUATION_EXPLAINED`):**
  - Exact `k=0 <-> k=1` flux balance identity (`n H_0 / H_1 = avg_w1 / (u_1 avg_d0)`) verified to **`<= 1.85e-15`** everywhere. Exact `C_5` controls give `avg_d0 === 2.0000` identically. On `C_7^{2..8}`, `avg_w1 < 1` decays faster than `2 u_1 avg_d0`, explaining `n H_0 / H_1 in [0.669, 0.888] < 0.901`.
- **`57-C` (5 User Candidate Numbers):**
  - **`IN_CORRIDOR` (numerically inside `[3.258841, 3.317667]`, no known graph-theoretic derivation):** `146097^(1/10) = 3.284461154495`, `23/7 = 3.285714285714`, `160/49 = 3.265306122449`, `343/104 = 3.298076923077`.
  - **`BELOW_LB` (unconditionally refuted):** `(28 + 2/7)^(1/3) = (198/7)^(1/3) = 3.046882572537 < sqrt(10) = 3.162278 < 3.258840`.

## Artifacts & Reproduce

- [`PROOF_NOTE_M57.md`](PROOF_NOTE_M57.md) · [`m57a_conj55a2_n15_macwilliams_lp_wick.py`](m57a_conj55a2_n15_macwilliams_lp_wick.py) · [`m57b_flux_identity_and_candidates_wick.py`](m57b_flux_identity_and_candidates_wick.py) · [`m57a_out.json`](m57a_out.json) · [`m57b_out.json`](m57b_out.json) · [`checks/verify_move57.py`](checks/verify_move57.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move57-conj55a2-n15-macwilliams-flux-and-candidate-audit/checks/verify_move57.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 + B50 = 51`._
