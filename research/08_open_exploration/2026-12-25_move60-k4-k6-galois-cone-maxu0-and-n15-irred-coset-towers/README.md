# Move 60 — `Thm 60-A1` (3-Line Exact Proof), `C_7^4` LP `max u(0) = 5/1029 < 7^{-8/3}`, `n=15` Irreducible Gap, & `Thm 60-B1` (`56/56` `L_6`-Towers)

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `198.1 s`) · Zero-MM AST: **`10,345` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=15 failed=[]`**_

## Summary of Verified Results (Full Proofs in [`PROOF_NOTE_M60.md`](PROOF_NOTE_M60.md))

- **`60-A` (`m60a_k4_k6_gal_lp_milp_wick.py`, `194.6 s`):**
  - **`Thm 60-A1` (Exact Elementary Proof on `K_3^Gal`):** `S_1 = {(t,0,0)}` vanishes on all `48/48` Galois-good vectors ⇒ `u(0) <= 7/343 = 1/49` with zero LP/float tolerance! `dim(K_n^Gal) = 769/2,401 (n=4)`, `8,161/16,807 (n=5)`, `72,961/117,649 (n=6)`.
  - **`C_7^4` `K_4^Gal` Exact HiGHS LP (`111.95 s`, `err=1.98e-13`):** **`max u(0) = 0.0048590865 = 5/1029 = 1/205.80`** — strictly **below `7^{-8/3} = 0.005577` (`1/vt^4 = 0.008254`)**, proving unconditionally that **EVERY binary/rational $u_1$-tight set in $\mathbb{Z}_7^4$ has `|J| >= 206`**! 16-start PGA gives **`min_mu = 0.32257388 === mu(H^\perp x V_1)` exact** (`err=8.54e-16`). `MILP4` (`20s` limit) timed out at `M=147,196,245` (moot for `M<=205`!).
  - **`C_7^6` `K_6^Gal`:** `from_hp2` exact at `max_u0=1/2401, mu=0.25474932, err=8.26e-16` (`from_delta0` stopped unconverged at `err=0.473`, not a feasible point).
- **`60-B` (`m60b_n15_irred_and_n6_coset_towers_wick.py`, `3.5 s`, `PASS`):**
  - **`n=15, c=5` Irreducible (`wt3_perp==0`) Gap (`3^8+3^7` MITM, `2,495` evals):** **`min_mu = 0.338691` (`+0.0839` above `mu_hp`!, `min_E1=535` vs `243`, `max_m3=2 < 5`, `R_pos=0`)** — ladder `+0.020 -> +0.036 -> +0.056 -> +0.084`!
  - **`Thm 60-B1` (All `82` Irreducible `n=6` Codes):** **`56/56` `m_4=1` codes satisfy `48/48 all_q <= 0`** & `48/48 C_y(u_1) <= C_0(u_1)` (`26/26` `m_4=2` satisfy `48/48 C_y(u_1) <= C_0(u_1)`). `5/5` exact nonlinear `n=12` `L_6`-towers satisfy `all_q<=0, mu>=mu(L_6)=0.29506526, err=4.44e-16`!

## Artifacts & Reproduce

- [`PROOF_NOTE_M60.md`](PROOF_NOTE_M60.md) · [`m60a_k4_k6_gal_lp_milp_wick.py`](m60a_k4_k6_gal_lp_milp_wick.py) · [`m60b_n15_irred_and_n6_coset_towers_wick.py`](m60b_n15_irred_and_n6_coset_towers_wick.py) · [`m60a_out.json`](m60a_out.json) · [`m60b_out.json`](m60b_out.json) · [`checks/verify_move60.py`](checks/verify_move60.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move60-k4-k6-galois-cone-maxu0-and-n15-irred-coset-towers/checks/verify_move60.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 + B50 = 51`._
