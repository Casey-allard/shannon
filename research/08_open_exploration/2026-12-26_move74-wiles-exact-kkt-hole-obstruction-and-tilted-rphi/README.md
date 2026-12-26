# Move 74 — Exact KKT Floor (`74-A1`), Hole-Plugging Obstruction (`74-A2`), KKT-Exact $s_0$-Tilted $R_\varphi$ (`Thm 74-1` / `74-B1`), & Exact $S_6$-Avg of `T*` (`74-B2`)

_Date: 2026-12-26 · Status: `closed` · Hardware: `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`) · Zero-MM AST: **`23,616` nodes / `0` violations** · Verifier: **`OVERALL: PASS | passed=23 failed=[]`**_

## Headline Verified Results (Full Details in [`PROOF_NOTE_M74.md`](PROOF_NOTE_M74.md))

- **`74-B2` (`T*` `-2.67%` is a pure ordering artifact):** Under exact **`720 / 720` $S_6$-averaging** at `u_1`, Move 73's `T*` (`{[1,0,0,0,2,3],[0,1,2,3,0,3]}`) has `avg_R_phi = 0.353781` (**`+16.00%` HIGHER** than `(H^\perp)^2 = 0.304981`) and `avg_R_2 = 0.207814` (`+27.88%` higher). At `s_0 = 0.580, 0.600`, `T*` loses to `(H^\perp)^2` in **every** permutation (`0.365104 > 0.353041`, `0.430003 > 0.394597`).
- **`74-B1` (`Thm 74-1` KKT-exact $s_0$-tilted $R_\varphi$ bridge):** Zero bound violations, zero `R_phi <= 0` (`43/43` KKT witnesses + `25/90` strict adversarial ALM runs). Collision tightness $\sum \varphi_3 / H(Y \mid X)$ hits **`0.9908` (`C_7^4@0.700`, `slack = 2.41e-4`)** and **`0.9804` (`C_7^5@0.650`, `slack = 1.37e-3`)**.
- **`74-A1` (Exact `rel_kkt <= 1e-9 AND rel_sp <= 1e-9` KKT floor):** Fixed Move 73-A2's `1e-3` penalty stall; `36/36` `C_7^{2..5}` cells + `11/11` calibration exact (`C_5^2, C_5^4 KF = √5, bm = 0`; `Cbar_7^2@1 = 2.0`; `G_27 = 9.0 → 6.0`). New strict minima below `0.618`: `C_7^2@0.580: 0.164687`, `C_7^3@0.580: 0.146500`, `C_7^4@0.580: 0.164687`, `C_7^5@0.580: 0.120373` (**`0` strict KKT points `< 0.05`**); sharp cliff above `0.618` (`C_7^5@0.650: 0.02110`, `C_7^4@0.700: 0.01867`).
- **`74-A2` (`Thm 74-2` linear hole-plugging threshold & dual witnesses):** Exact $s_0^{\mathrm{lin,crit}} = \frac{q M^{-1/n} - 1}{2}$ (`I_10: .6068, I_33: .5912, I_108: .5857, I_367: .5743, I_1120: .5861`); $\nu_{\mathrm{LSE}}^*$ captures **`41.1%–88.6%`** of $\tau_{\min}^{\mathrm{lin}}$ on feasible cells (`0.5384–0.5486` on `C_7^5@0.580`, `0.0429–0.0472@0.650`).

## Artifacts & Reproduce

- [`PROOF_NOTE_M74.md`](PROOF_NOTE_M74.md) · [`m74a_exact_kkt_floor_and_hole_obstruction.py`](m74a_exact_kkt_floor_and_hole_obstruction.py) · [`m74b_tilted_rphi_kkt_bridge_and_tstar_sn_avg.py`](m74b_tilted_rphi_kkt_bridge_and_tstar_sn_avg.py) · [`m74a_out.json`](m74a_out.json) · [`m74b_out.json`](m74b_out.json) · [`checks/verify_move74.py`](checks/verify_move74.py)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-26_move74-wiles-exact-kkt-hole-obstruction-and-tilted-rphi/checks/verify_move74.py
```

_Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open). Obstruction matrix: `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`._
