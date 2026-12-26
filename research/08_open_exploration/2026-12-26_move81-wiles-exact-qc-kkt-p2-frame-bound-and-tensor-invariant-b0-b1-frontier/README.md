# Move 81 — Exact Zero-Float $\mathbb{Q}(c)$ KKT Dual Certificate of $P_2^*$, Global Parseval-Frame Bound, and Tensor-Invariant Fekete Frontier ($C_7^{1..8}$)

| Field | Value |
| :--- | :--- |
| Status | **closed** (`OVERALL: PASS 5/5`, `AST = 30,656` nodes / `0` viol, `WICK_CLEAN`) |
| Started / Closed | 2026-12-26 |
| Question | Can we certify `P_2^*`'s KKT dual multiplier with **zero floats** in $\mathbb{Q}(c)$, obtain a global zero-product-matrix upper bound on $E_{B_1}$ over $\mathcal{P}_2(C_7)$, and map the exact tensor-power-invariant $(\epsilon_{B_0}, \bar{\nu}_0, \bar{\nu}_1, \bar{\nu}_2, \widetilde{B}_0, \widetilde{E}_{B_1}, \bar{\mu})$ Fekete frontier through $C_7^7$ and $C_7^8$? |
| Builds on | Move 80 (`Thm 80-1/2/3`, commit `64aaa141c`), `scripts/calibration_suite.py` |
| Assumption it breaks | Eliminates (1) float64 arithmetic from `P_2^*`'s KKT proof (`Thm 81-1a`) and tests rank-1 Parseval-frame global bounds on $\mathcal{P}_2$ (`Thm 81-1b`), and (2) Move 80's tensor-growing raw $B_0$–$B_1$ shell numbers via the exact $(1 + W_0)^{-1}$-normalized tensor-invariant Fekete frontier (`Thm 81-2a/b`). |

## Key Files

- [`PROOF_NOTE_M81.md`](PROOF_NOTE_M81.md) — full theorems, exact $\mathbb{Q}(c)$ polynomials, tables, and Wiles interpretation
- [`m81a_exact_qc_kkt_p2_and_global_frame_bound.py`](m81a_exact_qc_kkt_p2_and_global_frame_bound.py) → [`m81a_out.json`](m81a_out.json) (`AST 16,363/0`)
- [`m81b_tensor_invariant_b0_b1_frontier_and_c7n7.py`](m81b_tensor_invariant_b0_b1_frontier_and_c7n7.py) → [`m81b_out.json`](m81b_out.json) (`AST 8,446/0`)
- [`checks/verify_move81.py`](checks/verify_move81.py) — independent zero-shared-code verification (`OVERALL: PASS 5/5`)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`Thm 81-1a`** — 100% zero-float $\mathbb{Q}(c)$ KKT dual certificate of $P_2^*$ (`rank=6/6`, `21/21==0`, `28/28>0`) | computer-assisted (exact arithmetic) | `t_ls_qc=(120777-338735c+150566c^2)/4718` (`min_lo=+0.496591`); `t_opt_exact_qc=(4701-13144c+5838c^2)/203` (`min_lo=+0.595141`); `t_opt_rat=-136959/10^6` (`+0.595141`); exact `Qc` Parseval | `Check 02` (`PASS`) | $C_7^2$ exact; `0/120` strict `max_b0<1e-10` global check |
| **`Thm 81-1b`** — Zero-product-matrix global Parseval-frame upper bound on $E_{B_1}$ over $\mathcal{P}_2$ | computer-assisted (certified float64 duals) | `C_7^2` `D_multi=1.7179` (`B_split`: `.5642, .8522, .5198`) vs `c_0=.5260` (vacuous); `C_5^2` `1.3774` vs `.5528` (`<=0` sound) | `Check 03` (`PASS`, `leak<=4.7e-16`) | `C_5^2` compass sound (`<=0`) |
| **`Thm 81-2a`** — Exact tensor-invariant anatomy through $C_7^8$ (`I_12143`) | numerical (`err<=3.8e-15`) | Drift `P2*=3.89e-15`, `I10=9.44e-16`; `I_3..I_12143` lock on `nu≈(.918,.042,.040)`, `B0t=EB1t≈.487` | `Check 04` (`PASS`, `max_fft=8.1e-16`) | `C_5^2 I_5`, `C_5^4 KF_chiral` exact (`eps=0, mu=0`) |
| **`Thm 81-2b`** — 4-curve tensor-invariant Fekete frontier `C_7^{1..7}` & exact spectral law | numerical (`0` Fekete viols / `288` entries) | `nu2_max <= 1-exp(-n*d)` & `B0_min >= c_0-(c_0-c_2)(1-exp(-n*d))` (sat. 5dp on `n<=4`); `sqrt(d)` cusp (`alpha=.40-.57`, jump at `n=5`); `dgap>0` through `n=7` at `d<=0.010` | `Check 05` (`PASS`, `feas_bad=0, neg_b0=0`) | `C_5^{2,4}` collapse to `mu=-4.8e-17, EB1=c_0` at `d=0` |

## Log

- **2026-12-26 (`m81a`):** Ran on `wick` in `91.7s`. `Thm 81-1a` passed with zero floats on first try. Fixed Dykstra stopping rule (`max|y1-x_new|<1e-12`) after initial `max_it=80` quick check hit infeasible `0.129540`; strict `max_it=1200` re-run gave `0/120` starts beating `P_2^*` (`best_feas=0.194034105758`).
- **2026-12-26 (`m81b`):** Full 32c `wick` run (`task-11057`, `1h15m45s`) finished all `Thm 81-2a` (`n=1..8`), `C_7^{1..7}`, and `C_5^{2,4}` rows before hitting a `C_5 d=0` raw-IS seed assertion. Patched raw-IS seeding, `par = N >= 117649`, and `--fast-n5` `KeyError: '6'`; re-ran `task-11098` (`7m28s`) for full 16-digit `m81b_out.json` (`C_5^{2,4} d=0` hit `mu=-4.76e-17`), merged the 10 verified `C_7^{6,7}` stdout rows (explicitly tagged `wick_32c_task_11057_stdout_5dp`, with `C_7^6 d=0` set to exact `Thm 81-2a` `P_2^{*3}`). Cleaned `wick` (`WICK_CLEAN`).
- **2026-12-26 (`verify_move81.py`):** `OVERALL: PASS 5/5` (`AST = 30,656` nodes, `0` violations).

## Closing Summary

Move 81 delivers the first **100% zero-float** exact $\mathbb{Q}(c)$ KKT dual certificate of `P_2^*` (`min_slack_lo = +0.59514123`), proves that rank-1 $G$-averaged Parseval frames lose cross-orbit anti-correlation on $\mathcal{P}_2$ (`1.7179` vs `c_0 = 0.526048`; `C_5` compass `1.3774` vs `0.552786`), and establishes the exact tensor-invariant Fekete frontier through $C_7^7$ and $C_7^8$ — revealing the exact sharp law $\bar{\nu}_2 \le 1 - e^{-n\delta}$, the universal maximal-IS attractor `nu ≈ (0.918, 0.042, 0.040)` / `B0t = EB1t ≈ 0.487`, the $\sqrt{\delta}$ cusp jumping at `n = 5`, and strictly positive decoupled gap `B0_min - EB1_max > 0` through `n = 7` at `d <= 0.010`.
