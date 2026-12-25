# Move 58 — `Thm 58-A1` Fiber-Tower Proof, Irreducible `wt3_perp==0` Hunt, `n=18, c=6` MITM, & Continuous $u_1$-Tight Cone

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `36.7 s`) · Zero-MM AST: **`12,790` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=33 failed=[]`**_

## Summary of Verified Results (Full Proofs in [`PROOF_NOTE_M58.md`](PROOF_NOTE_M58.md))

- **`58-A` (`m58a_fiber_tower_thm_irred_and_n18_wick.py`, `2.0 s`, `PASS`):**
  - **PROVED `Thm 58-A1` (All-$c$ Fiber-Tower Proof):** Exhaustive on `{-1,0,1}^3`: `C_0(s) = 1+2s^3`, `C_y(s) = s+2s^2+s^3 === (1+2s^3) - p(s)` for all `y = 1..6`. Inductively proves `q_k <= 0`, `E(1) >= 3^c`, and `mu >= mu_hp` for **every** linear or nonlinear iterated `H^\perp` fiber-twist tower for all `c >= 1` (`6/6` exact `n=9` nonlinear towers verified, `max_err = 4.44e-16`).
  - **Irreducible (`wt3_perp == 0`) Tight Linear Codes:** `n=6, c=2` has `82/207` irreducible; non-tight `m_1=m_2=0` violates `m_3+m_4<=2` `1,782/1,937` times (`max=10`). Adversarial SA hunt finds **`2,230` irreducible `n=9, c=3`** (`1,034` from random) & **`442` irreducible `n=12, c=4`** (`14` from random): **`0` violations** of `R_k <= 0`, `E_1 >= 3^c`, or `mu >= mu_hp`.
  - **`n=18, c=6` MITM (`3^9+3^9`, `0.15 s`, self-check `diff=0`):** **`1,636/1,636`** tight codes (`358` polys) obey `rem_bad=0`, **`R_pos_coef=0`**, `R_u1_pos=0`, `R_u2_pos=0`, `E_1>=729`, `max_m3=6`, `max(m_3+m_4)=6`, `min_mu=0.25474932`. **Cumulative `Conjecture 55-A2`: `0` counterexamples across `34,031` tight linear codes (`2,754` irreducible!) + `26` nonlinear towers!**
- **`58-B` (`m58b_continuous_u1_cone_and_avgd0_wick.py`, `34.7 s`):**
  - **`CONTINUOUS_CONE_HOLDS`:** Pure radix-7 FFT Dykstra/PGA on the full continuous $u_1$-tight cone gives **`C_7^3` (`32` starts): `min_mu = 0.25474932` (`diff=+0.000000`, `err=8.09e-16`, `supp=49`)** and **`C_7^6` (`8` starts): `min_mu = 0.25474932` (`diff=-0.000000`, `err=7.92e-16`, `supp=2,401`)**.
  - **`avg_d0` → `RETIRED_DC_PROXY`:** `89.3%–98.3%` pure DC share (`2(M/7^n)/H_0`), with product sets `I_10^3=1.0518, I_33^2=0.7839` far above `I_1120=0.3756`.

## Artifacts & Reproduce

- [`PROOF_NOTE_M58.md`](PROOF_NOTE_M58.md) · [`m58a_fiber_tower_thm_irred_and_n18_wick.py`](m58a_fiber_tower_thm_irred_and_n18_wick.py) · [`m58b_continuous_u1_cone_and_avgd0_wick.py`](m58b_continuous_u1_cone_and_avgd0_wick.py) · [`m58a_out.json`](m58a_out.json) · [`m58b_out.json`](m58b_out.json) · [`checks/verify_move58.py`](checks/verify_move58.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move58-fiber-tower-proof-irreducible-codes-and-continuous-u1-cone/checks/verify_move58.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 + B50 = 51`._
