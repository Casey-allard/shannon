# Move 59 — Move `58-B` Erratum, `Thm 59-A1` ($\mathcal{K}_3^{\mathrm{Gal}}$ Proof & `M=42` Infeasibility), $\mathcal{K}_6^{\mathrm{Gal}}$, & Irreducible Gap

_Date: 2026-12-25 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `31.2 s`) · Zero-MM AST: **`10,384` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=20 failed=[]`**_

## Summary of Verified Results (Full Proofs in [`PROOF_NOTE_M59.md`](PROOF_NOTE_M59.md))

- **Erratum to Move `58-B`:** Move `58-B`'s `CONTINUOUS_CONE_HOLDS` on the unconstrained continuous $u_1$-tight cone was a PGA local-minimum artifact: `p_1*^3` gives `mu = 0.23411318 < mu_hp = 0.25474932` (`u1_err = 1.17e-15`), **but** has `gal_bad_max = 0.554958 = u_1 > 0` (excluded from the Galois-closed cone $\mathcal{K}_n^{\mathrm{Gal}}$!).
- **`59-A` (`m59a_galois_u1_cone_and_milp_wick.py`, `29.7 s`, `PROVED_K3_GAL_MIN_EQ_HP`):**
  - **Exact `C_7^3` $\mathcal{K}_3^{\mathrm{Gal}}$ LP Dual Certificate:** `dim(K_n^Gal) = 1 (n=1), 1 (n=2), 49 (n=3), 72,961 (n=6)`. Exact affine identity `mu(u) = affine(||u||_2^2)` (`max_err = 4.44e-16`). HiGHS LP proves **`max_{u in K_3^Gal} u(0) = 1/49 = 0.020408163266` (`diff = +2.60e-13`, `dual_cert_ok = True`)** ⇒ **`||u||_2^2 <= 1/49` and `mu(u) >= mu_hp = 0.25474932` for EVERY rational/binary $u_1$-tight distribution on `C_7^3` (no linearity assumed!)**.
  - **Exact Binary MILP:** `M = 35 (k=5)`: **`INFEASIBLE` (`0.07 s`)**, `M = 42 (k=6)`: **`INFEASIBLE` (`0.07 s`)**, `M = 49 (k=7)`: **`FEASIBLE` (`0.04 s`)**.
  - **`K_6^Gal` on `C_7^6`:** `hp2/tw_eq = 0.25474932`, `proj_p1_6 = 0.526048`, `rand = 0.517`, `pert_hp2 = 0.261835` (`holds_hp = True`).
- **`59-B` (`m59b_irred_anatomy_and_cosets_wick.py`, `1.5 s`, `PASS`):**
  - **`n=6` cross-tab (`207` tight):** `wt3=0, m4=0`: **`0`**; `wt3=0, m4=1`: `56`; `wt3=0, m4=2`: `26`; `wt3=6, m4=0`: `16`; `wt3=6, m4=1`: `108`; `wt3=12, m4=0`: `1`.
  - **Growing irreducible (`wt3_perp == 0`) gap (`Conjecture 59-B1`):** `n=6: min_mu=0.274907 (+0.0202)` → `n=9: 0.291219 (+0.0365, E_1>=37, max_m3=2)` → `n=12: 0.310597 (+0.0558, E_1>=137, max_m3=3)` (`R_pos=0, mu<hp=0`).
  - **Coset polynomials on irreducible `n=6`:** `m4=1`: `48/48` div by `p(s)`, **`48/48` `all_q<=0`**, `48/48` `C_y(u1)<=C_0(u1)`. `m4=2`: `48/48` div & `C_y(u1)<=C_0(u1)`.

## Artifacts & Reproduce

- [`PROOF_NOTE_M59.md`](PROOF_NOTE_M59.md) · [`m59a_galois_u1_cone_and_milp_wick.py`](m59a_galois_u1_cone_and_milp_wick.py) · [`m59b_irred_anatomy_and_cosets_wick.py`](m59b_irred_anatomy_and_cosets_wick.py) · [`m59a_out.json`](m59a_out.json) · [`m59b_out.json`](m59b_out.json) · [`checks/verify_move59.py`](checks/verify_move59.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move59-galois-u1-cone-c7cube-milp-and-irred-anatomy/checks/verify_move59.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 + B50 = 51`._
