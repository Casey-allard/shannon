# Move 140 — Weighted-Pentagon Primal/Dual Pinch (`P*`, `P_R`, `P_tiny`, `P_pair`) & `m = 4` Even-Parity `Conjecture 120.3` Ablation

**Date:** 2027-01-01  
**Status:** active (all three tracks PASS, single-threaded `-W error`, zero warnings)  
**Certified $\Theta(C_7)$ corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954`

> **Solver note:** `ortools` is not installed in the local macOS Python environment, so Track 1 ran single-threaded `highspy` (HiGHS, `threads = 1`, `random_seed = 14001`, `mip_rel_gap = mip_abs_gap = 1e-12`) with the exact same maximal $2^k$-clique constraints, `Z_k`-cyclic orbits, `highspy.setSolution` warm starts, exact pairwise circular-$L_\infty \ge 2$ conflict verification, and arbitrary-precision Python `int` weight summation.

---

## Executive Summary

1. **New exact `k = 4` weighted-pentagon records (`Track 1`):**
   - **`P* = C_5[359, 19, 8, 8, 348]`:**
     - `k = 4, sp <= 3`: **proven optimal (`kOptimal`, `17.89s`)** at **`18,172,109,761`** (`rate = 367.156599`, `c7 = 3.25814395`, `|IS| = 19`, histogram `{'0': 1, '1': 4, '2': 10, '3': 4}`).
     - `k = 4, full (625v)`: **`18,172,117,953`** (`rate = 367.156640`, `c7 = 3.25814402`, `|IS| = 21`, histogram `{'0': 1, '1': 4, '2': 10, '3': 4, '4': 2}`, `26.61%` of $\vartheta_w - \alpha_1$ closed, `kTimeLimit 30s`).
   - **`P_R = C_5[327, 316, 8, 8, 19]` (`32 + \vartheta_w = 367.590362`):**
     - `k = 4, sp <= 2`: **proven optimal (`kOptimal`, `4.60s`)** at **`12,619,324,481`** (`eff = 367.165283`, `c7 = 3.25815936`, `|IS| = 15`, `28.00%` of $\vartheta_w - \alpha_1$ closed — **higher `k=4` rate than `P*`!**).
   - **Asymmetry law:** All `Z_k`-cyclic rotational orbit optima (`k = 4..7`) collapse below `367.012` on `P*` and `367.010` on `P_R`. Every unweighted-optimal `25`-IS (`S_2 x S_2` and keyed-flat `C_5^4`, maximized over all `5^4 x 10` shifts and $D_5$ automorphisms) is strictly beaten by the asymmetric rare-spacer `k = 4` codes.
2. **Sharp `k = 2, 3` `N_+ + TH'` dual pinch across 5 pentagons (`Track 2`):**
   - At `k = 2`: `N_+ + TH'` matches exact $\alpha_w$ on all four weighted pentagons (`P* = 134,753.00`, `P_R = 112,289.00`, `P_tiny = 25.00`, `P_pair = 122.00`), dual-audited with gaps `1.2e-8`–`1.5e-7` and `dual_min_eig >= 4.1e-12`.
   - At `k = 3` (exact $S_3$ Schur–Weyl `[35, 40, 10]`, all `15,625` raw `u_1`/`u_2` inequalities verified on `X_full`): **`N_+ + TH'` kills `97.4%` of `TH' - \alpha_w` on `P*` (`49,480,411` vs `49,475,407`), `97.1%` on `P_R` (`37,640,399` vs `37,635,823`), `100%` on `P_tiny` (`129.0000`), and `85.0%` on `P_pair` (`1,356.8686` vs `1,351`)**, while speeding up `CLARABEL` by `5–8x`.
   - Because finite-level `N_+ + TH'` bounds $\alpha_w(P^{\boxtimes k})$ (not $\Theta_w(P)^k$), the per-letter gap to $\vartheta_w$ **shrinks monotonically** (`0.501 → 0.466` on `P*`, `0.495 → 0.457` on `P_R`, `0.131 → 0.105` on `P_pair`), and Track 1's `k = 4` primals already exceed the `k = 3` `N_+ + TH'` rates on `P*`, `P_R`, and `P_pair`.
3. **Refuted hypothesis on `m = 4` `Conjecture 120.3` (`Track 3A`):**
   - Dropping odd sectors `r in {1, 3}` **kills the entire jump**: `r in {0, 2, 4}` (`11` blocks) collapses back to `TH'+Gal = 0.293333` and `N_++TH'+Gal = 0.361598` (vs `0.364607` / `0.403046` with all `16` blocks). All four non-trivial sector groups (`r = 2`, `r = 4`, and odd `r in {1, 3}`) must act jointly; `u_2` is `0` active across all 12 subsets tested (`100%` `u_1`-driven).
4. **Constant-type `C_GV(C_5; p_opt)` vs Marton benchmark (`Track 3B`):**
   - Verified `C_GV(C_5; Unif) = 0.510826 == ln(5/3)`. On `P*`, `Marton = 0.141752`, `C_GV = 0.078808` (`M - GV = 0.062944`), `inj = 0.175626`, and `k = 4` primal gap to $\vartheta_w$ is `0.001176` nats/letter (`0.001267` on `P_R`).

---

## 1. Track 1 — Maximal-Clique HiGHS MILP & `Z_k`-Cyclic Orbits

Script: [`check_track1_pstar_clique_cpsat_and_cyclic_orbits.py`](checks/check_track1_pstar_clique_cpsat_and_cyclic_orbits.py) · Data: [`track1_results.json`](data/track1_results.json) · Runtime: `204.65s`

### Part 1A — Full-Grid & Rare-Spacer Maximal-Clique Optima

| Pentagon | `k` | Mode | Status | Exact $\alpha_w$ | Effective rate | $C_7^{1/5}$ root | `|IS|` | Gap closure | Time |
| :--- | ---: | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `P_star` | 1 | full | `kOptimal` | `367` | `367.000000` | `3.25786597` | — | `0.00%` | `0.01s` |
| `P_star` | 2 | full | `kOptimal` | `134,753` | `367.087183` | `3.25802074` | — | `14.81%` | `0.01s` |
| `P_star` | 3 | full | `kOptimal` | `49,475,407` | `367.110206` | `3.25806160` | — | `18.73%` | `0.65s` |
| `P_star` | 4 | `sp <= 2` | `kOptimal` | `18,171,374,529` | `367.152885` | `3.25813735` | `15` | `25.98%` | `4.08s` |
| `P_star` | 4 | `sp <= 3` | **`kOptimal`** | **`18,172,109,761`** | **`367.156599`** | **`3.25814395`** | `19` | `26.61%` | `17.89s` |
| `P_star` | 4 | full (`625`v) | `kTimeLimit` | **`18,172,117,953`** | **`367.156640`** | **`3.25814402`** | `21` | `26.61%` | `30.00s` |
| `P_R` | 1 | full | `kOptimal` | `335` | `367.000000` | `3.25786597` | — | `0.00%` | `0.01s` |
| `P_R` | 2 | full | `kOptimal` | `112,289` | `367.095509` | `3.25803552` | — | `16.18%` | `0.01s` |
| `P_R` | 3 | full | `kOptimal` | `37,635,823` | `367.120097` | `3.25807916` | — | `20.34%` | `0.74s` |
| `P_R` | 4 | `sp <= 2` | **`kOptimal`** | **`12,619,324,481`** | **`367.165283`** | **`3.25815936`** | `15` | `28.00%` | `4.60s` |
| `P_R` | 4 | full (`625`v) | `kTimeLimit` | `12,619,324,481` | `367.165283` | `3.25815936` | `15` | `28.00%` | `25.00s` |
| `P_tiny` | 3 | full | `kOptimal` | `129` | `5.052774` | — | — | `99.26%` of $\vartheta_w$ | `0.77s` |
| `P_tiny` | 4 | full | `kTimeLimit` | `637` | `5.023829` | — | — | `98.69%` of $\vartheta_w$ | `20.00s` |
| `P_pair` | 3 | full | `kOptimal` | `1,351` | `11.054823` | — | — | `98.92%` of $\vartheta_w$ | `0.78s` |
| `P_pair` | 4 | full | `kTimeLimit` | `15,043` | `11.074742` | — | — | `99.10%` of $\vartheta_w$ | `20.00s` |

- **Nested motif structure (`P_star k = 4`):** `sp <= 2` gives `{'0': 1, '1': 4, '2': 10}`, `sp <= 3` adds 4 words of spacer count 3 (`+735,232`), and `full` adds 2 words of weight `8^4` (`+8,192`), reaching `|IS| = 21`.
- **Type mismatch at `k = 4`:** `P_star`'s optimal empirical type is `[0.9268, 0.0026, 0.0108, 0.0107, 0.0490]` vs Lovász `p_opt = [0.7009, 0.0132, 0.0102, 0.0085, 0.2672]`; `(0,0,0,0)` alone carries `91.4%` of total weight (`16.61B / 18.17B`).

### Part 1B — `Z_k`-Cyclic Rotational Orbits (`k = 4..7`)

Every cyclic-shift orbit optimization collapsed to `<= 367.012` (`P_star`) and `<= 367.010` (`P_R`):
- `P_star`: `k=4 full: 367.008188 (opt)`, `k=5 sp<=2: 366.992643 (opt)`, `k=5 sp<=3: 367.011818 (opt)`, `k=6 sp<=2: 366.987939 (opt)`, `k=7 sp<=2: 366.982201 (TL)`.
- `P_R`: `k=4 full: 367.009731 (opt)`, `k=5 sp<=2: 366.991199 (opt)`, `k=6 sp<=2: 366.985593 (opt)`.
- `P_tiny k=5 full: 5.015266 (TL)`; `P_pair k=5,6 sp<=2: 10.985605, 10.977573 (opt)`.

### Part 1C — Unweighted-Optimal `25`-IS Comparison (`5^4 x 10` Transforms)

| Pentagon | `lin_S2xS2` max | `keyed_flat_C5_4` max | Track 1 best `k = 4` |
| :--- | ---: | ---: | ---: |
| `P_star` | `18,158,371,009` (`367.0872`) | `18,156,897,185` (`367.0797`) | **`18,172,117,953` (`367.1566`)** |
| `P_R` | `12,608,819,521` (`335.0955`) | `12,607,483,681` (`335.0866`) | **`12,619,324,481` (`335.1653`)** |
| `P_tiny` | `625` (`5.0000`) | `613` (`4.9758`) | **`637` (`5.0238`)** |
| `P_pair` | `14,884` (`11.0454`) | `14,884` (`11.0454`) | **`15,043` (`11.0747`)** |

---

## 2. Track 2 — Exact `k = 2` Dual Certificates & $S_3$-Reduced `k = 3` `N_+ + TH'`

Script: [`check_track2_pstar_s3_nplus_and_dual_cert.py`](checks/check_track2_pstar_s3_nplus_and_dual_cert.py) · Data: [`track2_results.json`](data/track2_results.json) · Runtime: `244.52s`

- **Part 2A (`k = 2` exact dual audit):**
  - `P_star`: `TH = 135,121.35`, `N_+(u1) = 134,752.9994`, `N_+(u1u2) = 134,752.9967` (`gap_rel = 1.51e-7`, `me = 5.4e-11`, `u1 = 476/525`, `u2 = 377/525`). Top `u2` cuts (all 5) and 4/5 top `u1` cuts anchor on clique `[4, 4]` (the four heavy corners `{(4,4),(4,0),(0,4),(0,0)}`).
  - `P_R`: `TH = 112,620.89`, `N_+(u1u2) = 112,288.9998` (`gap_rel = 1.15e-8`, `me = 4.1e-12`).
  - `P_tiny`: `TH = 25.9134`, `N_+(u1u2) = 25.0000` (`gap_rel = 8.62e-8`).
  - `P_pair`: `TH = 124.9002`, `N_+(u1u2) = 122.0000` (`gap_rel = 7.76e-8`).
- **Part 2B (`k = 3` $S_3$-reduced `[35, 40, 10]`, `n_orb = 1,170`, `n_u1 = n_u2 = 2,705`):**

| Pentagon | $\vartheta_w^3$ | Exact $\alpha_w$ | `TH'` | `N_+(u1)+TH'` | `N_+(u1u2)+TH'` | `TH' - \alpha_w` killed | `k=2 → k=3` per-letter gap |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_5_unw` | `11.1803` | `10` | `11.1803` | `11.1803` | `11.1803` | `0%` | `0.000 → 0.000` |
| `P_star` | `49,669,061` | `49,475,407` | `49,669,061` | `49,480,422` (`6.19s`) | `49,480,411` (`8.09s`) | **`97.4%`** | `0.5014 → 0.4660` |
| `P_R` | `37,794,484` | `37,635,823` | `37,794,484` | `37,640,410` (`6.51s`) | `37,640,399` (`7.75s`) | **`97.1%`** | `0.4949 → 0.4567` |
| `P_tiny` | `131.9127` | `129` | `131.9127` | **`129.0000`** (`6.17s`) | **`129.0000`** (`7.25s`) | **`100.0%`** | `0.0905 → 0.0377` |
| `P_pair` | `1,395.869` | `1,351` | `1,395.869` | `1,356.869` (`7.03s`) | `1,356.869` (`8.54s`) | **`85.0%`** | `0.1305 → 0.1051` |

Every `k = 3` solve passed the independent full `125 x 125` matrix audit (block PSDness, `X >= 0`, edge zeros, and all `15,625` raw `u_1`/`u_2` inequalities to `<= 1e-4`). Adding `u_1` cuts also cut `CLARABEL` runtime by **`5–8x`** (`39.3s → 6.2s` on `P_star`).

---

## 3. Track 3 — `m = 4` Even-Parity `Conjecture 120.3` Ablation & `C_GV` vs Marton

Script: [`check_track3_even_parity_c5_and_type_capacity.py`](checks/check_track3_even_parity_c5_and_type_capacity.py) · Data: [`track3_results.json`](data/track3_results.json) · Runtime: `68.44s`

- **Part 3A (`m = 4` Schur–Weyl block subsets, `u_2` active `= 0` in all 12 cases):**
  - `all (16 blks)`: `TH'+Gal = 0.364607`, `N_+(u1) = 0.403052`, `N_+(u1u2) = 0.403046` (matches Move 139).
  - `r in {0, 2, 4} (11 blks)`: `TH'+Gal = 0.293333`, `N_+ = 0.361598` (**odd `r in {1, 3}` are essential!**).
  - `r in {0, 2, 4} & mult==1 (2 blks)`: `TH'+Gal = 0.293333`, `N_+ = 0.349490`.
  - `r in {0, 1, 3, 4} (12 blks, drop r=2)`: `TH'+Gal = 0.313182`, `N_+ = 0.361167`.
  - `r in {0, 1, 2, 3} (13 blks, drop r=4)`: `TH'+Gal = 0.313182`, `N_+ = 0.367802`.
  - `r in {0, 4} (7 blks)`: `TH'+Gal = 0.293333`, `N_+ = 0.361167`.
  - **Implication:** No small symmetric or even-parity subset carries the `m = 4` jump; `r = 2`, `r = 4`, and odd `r in {1, 3}` couple jointly through the `u_1` upper clique cuts.
- **Part 3B (Constant-type `C_GV(C_5; p_opt)` vs Marton $\lambda(C_5, p_{\mathrm{opt}})$, nats/letter):**

| Pentagon | $\vartheta_w$ | Marton $\lambda$ | `C_GV` | `M - GV` | Spacer `inj` | Track 1 best rate | Gap to $\vartheta_w$ (nats) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_5_unw` | `2.236068` | `0.804719` | `0.510826` (`ln 5/3`) | `0.293893` | — | — | — |
| `P_star` | `367.588558` | `0.141752` | `0.078808` | `0.062944` | `0.175626` | `367.156640` | `0.001176` |
| `P_R` | `335.590362` | `0.152108` | `0.084915` | `0.067192` | `0.189237` | `335.165283` | `0.001267` |
| `P_tiny` | `5.090521` | `0.745977` | `0.580276` | `0.165701` | — | `5.052774` | `0.007443` |
| `P_pair` | `11.175875` | `0.354356` | `0.238016` | `0.116340` | `0.447813` | `11.074742` | `0.009090` |

---

## What Changes Next

1. **Corridor unchanged** (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`). No weighted-pentagon code reached Ocean (`367.55966`), and no finite-level dual bound is submultiplicative below $\vartheta_w$.
2. **Primal takeaway (`P_R` leads `P*` at `k = 4`!):** `P_R` (`367.1653`, `28.00%` closed) climbs faster than `P*` (`367.1566`, `26.61%` closed) and already beats `P*`'s `k = 3` `N_+ + TH'` rate. Because `Z_k`-cyclic symmetry kills the gain, pushing `k = 5, 6` requires **asymmetric** rare-spacer search (e.g., seeded from the nested `1 + 4 + 10 + 4 + 2` `k = 4` motif) or direct skewed-type constructions moving mass from `0^k` toward `p_opt`.
3. **Dual takeaway (`Conjecture 120.3`):** Since `r in {1, 3}` are essential even at `m = 4`, any `m = 6` attack on `Conjecture 120.3` must retain mixed-parity Schur–Weyl sectors (and can drop `u_2` completely, keeping only `u_1` upper clique cuts).
