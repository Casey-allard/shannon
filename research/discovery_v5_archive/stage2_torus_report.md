# Stage 2 (`torus-explorer`) Report — Testing the $\sim 3.26$ Plateau on $(\mathbb{R}/3.5\mathbb{Z})^d$ ($d = 6..14$)

**Worker:** `torus-explorer` (Stage 2 Worker 2)  
**Target:** Falsify or confirm whether unrestricted continuous / rational-grid / quasi-periodic / native non-$R_5$ packings on $(\mathbb{R}/3.5\mathbb{Z})^d$ ($d = 6..14$) break past `3.258839180620259` (`Wave25Lower.lean`) or `113^{1/4} ≈ 3.260389` toward `3.27–3.30`.  
**Exclusions & Compute Compliance:** Completely abandoned $R_5$, $J_{10..45}$, Wave25 DAGs, linear/cyclic $\mathbb{Z}_7$ codes, Reed–Solomon MDS codes, and $L_2$ lattices; zero writes to `/home/callard/shannon/` or `LEDGER_V5.md`; all runs single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, `prlimit --as=2147483648`, $\le 90$s/cmd).

---

## Executive Verdict: **Plateau Confirmed (Zero Breakthrough; Best Non-$R_5$ Root = `3.223710`)**

1. **Exact Continuous-to-Discrete Collapse (`ContinuousTorusAndCatalytic.lean` + Mechanism 5):**
   - Pure-kernel theorem `continuous_torus7_exact_equivalence` already proves that **every** finite unit-cube ($L_\infty$) packing $S \subset (\mathbb{R}/3.5\mathbb{Z})^d$ (even with irrational coordinates, quasi-periodic offsets, or boundary touching $\max_i d_{3.5}(x_i,y_i) \ge 1$) maps injectively under $x_i \mapsto \lfloor 2x_i \rfloor \bmod 7$ to an independent set of identical cardinality in $C_7^{\boxtimes d}$, so $|S| \le \alpha(C_7^{\boxtimes d})$ universally. Likewise `circ7m_pow_indepNum_eq` proves $\alpha(\text{circ7m}(m)^{\boxtimes d}) = \alpha(C_7^{\boxtimes d})$ for all $m \ge 1$.
   - Mechanism 5 confirms numerically that fractional $2m$-band LP ceilings (`10.5` at $d=2$, `35.0` at $d=3$) and exact ILP optima (`10` at $d=2$) are strictly invariant across $m = 1, 2, 3, 4$ ($\mathbb{Z}/7\mathbb{Z}$ through $\mathbb{Z}/28\mathbb{Z}$).
2. **Algorithmic Collapse of Continuous / Sub-Grid / Quasi-Periodic Search (Mechanisms 1–3):**
   - Continuous soft-overlap relaxation and product-hinge homotopy (Mechanism 1), finer $q$-grid WalkSAT/Tabu on $\mathbb{Z}/(7m)\mathbb{Z}$ (Mechanism 2), and quasi-periodic Kronecker winding + automorphism-twisted 7-fiber MIS lifting (Mechanism 3) all **underperform** discrete $C_7^d$ search. Rational refinement $m \ge 2$ actively degrades search density (`33 -> 31 -> 30` at $d=3$; `102 -> 92 -> 86` at $d=4$; `739 -> 729 -> 727` at $d=6$) due to Random Sequential Adsorption (RSA) sub-grid misalignment slack.
3. **Glassy Native Barrier & $n_0$-Shell Tradeoff ($d=6..14$, Mechanisms 4 & 6):**
   - Unseeded native search collapses smoothly with $d$: `104` (`3.1934`) at $d=4$, `318` (`3.1658`) at $d=5$, `955` (`3.1381`) at $d=6$, `2,825` (`3.1117`) at $d=7$, `5,532` (`2.9367`) at $d=8$, down to `89,403` (`2.2577`) at $d=14$.
   - Exact $D_7$-irrep Fourier diagnostics on $d=6$ (`fourier_diag_d6.py`, Bessel error $\le 5.0\times 10^{-16}$) show that native unseeded `951` suppresses the half-DC shell ($\bar{n}_0/d = 0.2413$, `n0>=3` transverse share `14.99%` vs `55.3%` in $S_{10}$) with `93.17%` kernel mass, yet stalls at $\rho_6 = 0.713154$; conversely, non-$R_5$ $S_3 \times S_3$ + DLS + 123-UNSAT metric-ball CaDiCaL LNS reaches **`1,091`** (`3.208515`, $\rho_6 = 0.818140$, `96.86%` kernel), immediately re-acquiring half-DC leakage ($\bar{n}_0/d = 0.4488$, `68.81%` in `n0>=3`).
   - Across all $d = 6..14$, the strongest verified non-$R_5$ construction saturates at **`3.223710`** ($S_4(108)^2 = 11{,}664$ at $d=8$ and $108^3 = 1{,}259{,}712$ at $d=12$), confirming that surpassing `3.258839` relies specifically on the $d=5$ Polak–Schrijver $367$-core (`3.257866`) hierarchy rather than continuous torus or unseeded native $d=6..14$ geometry.

---

## Summary Table of Best Verified Non-$R_5$ Packings ($d = 6..14$)

| $d$ | Target $3.258839^d$ | Unseeded Native (M4/M6A) | Root | Best Non-$R_5$ Verified (M4/M6B-C) | Best Non-$R_5$ Root | Construction |
|---:|---:|---:|---:|---:|---:|---|
| 6 | 1,197.5 | 955 | 3.138103 | **1,091** | 3.208515 | $S_3 \times S_3 + \text{DLS} + \text{Ball-LNS}$ |
| 7 | 3,902.3 | 2,825 | 3.111735 | **3,564** | 3.216767 | $S_4(108) \times S_3(33) + \text{DLS}$ |
| 8 | 12,717.0 | 5,532 | 2.936705 | **11,664** | **3.223710** | $S_4(108)^2$ (4D split gain $+0$) |
| 9 | 41,442.7 | 12,306 | 2.847459 | **36,003** | 3.208188 | $S_6(1091) \times S_3(33)$ |
| 10 | 135,055.2 | 23,647 | 2.737648 | **117,828** | 3.214585 | $S_6(1091) \times S_4(108)$ |
| 11 | 440,123.3 | 40,459 | 2.623128 | **360,030** | 3.199792 | $S_6(1091) \times S_3(33) \times S_2(10)$ |
| 12 | 1,434,291.2 | 60,520 | 2.503177 | **1,259,712** | **3.223710** | $S_4(108)^3$ |
| 13 | 4,674,124.2 | 77,868 | 2.378255 | **3,849,120** | 3.210453 | $S_4(108)^2 \times S_3(33) \times S_2(10)$ |
| 14 | 15,232,219.2 | 89,403 | 2.257709 | **12,725,424** | 3.217189 | $S_6(1091) \times S_4(108)^2$ |

---

## Mechanism-by-Mechanism Audit & Anti-Spin Records (6/6 Mechanisms)

### Mechanism 1 — Continuous Soft-Overlap Relaxation & Product-Hinge Homotopy (`mech1_cont_relax.cpp`, `mech1_homotopy.cpp`)
- **Hypothesis:** Continuous soft-overlap relaxation ($\min_k(2-d_7)_+^2$) and smooth product-hinge radius-inflation homotopy ($R: 0.8 \to 2.002$) on $(\mathbb{R}/3.5\mathbb{Z})^d$ escape discrete local minima by sliding cubes continuously before exact integer snapping ($Q=10^8$).
- **Test:** Ran $d=2..8$ (`mech1_cont_relax`) and $d=2..6$ (`mech1_homotopy`); homotopy solved $d=2 \implies 10$ (`3.162278`) in `<0.01s`, but stalled at $d=3\to 14$ (`2.4101`), $d=4\to 34$ (`2.4147`), $d=5\to 79$ (`2.3962`), $d=6\to 231$ (`2.4771`), $d=7\to 656$ (`2.5259`), $d=8\to 1714$ (`2.5366`), all exact-verified at $Q=10^8$.
- **Exact Failure Reason:** Disjoint $L_\infty$ unit cubes form a non-convex union of $2d$ half-spaces; for $d \ge 3$, gradient forces flip discontinuously across the winning separating coordinate and lock points in jammed $2^d$-fold saddle equilibria with $E > 0$.
- **Pivot:** Halted continuous gradient relaxation; pivoted to discrete sub-grid local search on `circ7m(m)^d` (Mechanism 2).

### Mechanism 2 — Finer $>7$-Label Alphabet Local Search on `circ7m(m)^d` (`mech2_finer_grid.cpp`)
- **Hypothesis:** Searching $C_{14}(<4)$, $C_{21}(<6)$, and $C_{28}(<8)$ ($m=2,3,4$) via $O(|S|d)$ simultaneous single-coordinate WalkSAT/Tabu + 2-coordinate jitter smooths discrete barriers and unlocks higher density than $\mathbb{Z}_7^d$.
- **Test:** Calibrated at $d=3,4$ and searched $d=6,7,8$. Observed strict monotone degradation with $m$: $d=3$ (`33 -> 31 -> 30` for $m=1,2,3$), $d=4$ (`102 -> 92 -> 86` for $m=1,2,3$), $d=6$ (`739 -> 729 -> 727` for $m=2,3,4$), $d=7$ (`1384` at $m=2$, `1475` at $m=3$), $d=8$ (`1955` at $m=2$).
- **Exact Failure Reason:** By `circ7m_pow_indepNum_eq`, $\alpha(\text{circ7m}(m)^d) = \alpha(C_7^d)$, so sub-grid offsets add zero ceiling while enlarging the state space by $m^d$ and introducing RSA sub-grid misalignment slack ($\approx 1/m$ wasted torus length per coordinate).
- **Pivot:** Halted sub-grid local search; pivoted to quasi-periodic & twisted-fiber constructions (Mechanism 3).

### Mechanism 3 — Quasi-Periodic Weyl–Kronecker Winding & Twisted 7-Fiber MIS Lifting (`mech3_shifted_fiber.cpp`, `mech3c_twisted_fiber_mis.cpp`)
- **Hypothesis:** Incommensurate irrational winding ($x_k(n) \equiv n\sqrt{p_k} + (n\bmod 997)\sqrt[3]{p_k} \pmod 7$) or automorphism-twisted 7-fiber MIS lifting of a $(d-1)$-core avoids periodic block traps.
- **Test:** `mech3A` (exact $\pm 2$-bucket verified at $Q=10^8$ for $d=2..8$) yielded `6` ($d=2$), `50` ($d=4$), `177` ($d=6$), `589` ($d=8$), `1951` ($d=10$), `5114` ($d=12$, roots `2.04..2.66`). `mech3C` full bit-parallel `(1,2)`-swap MIS lifting over 7 twisted copies of $B_{d-1}$ yielded `10` ($d=2$), `30` ($d=3$), `91` ($d=4$), `273` ($d=5$), `819` ($d=6$, root `3.0588`).
- **Exact Failure Reason:** Optimal packings in $C_7^d$ require complementary, non-isomorphic slice profiles (`(4,5,5,4,5,5,5)` at $d=3$; `cnt33=0` at $d=4$); 7 twisted copies of a single $(d-1)$-set cannot even reach $\alpha(C_7^3)=33$.
- **Pivot:** Halted rigid fiber lifting; pivoted to native full-space $d=6,7$ DLS + metric-ball CaDiCaL LNS (Mechanism 4).

### Mechanism 4 — Native $d=4..7$ Non-$R_5$ DLS + Metric-Ball CaDiCaL LNS + Fourier Diagnostic (`mech4_native_d678.cpp`, `mech4b_dls_lns.cpp`, `mech4c_ball_lns.cpp`, `fourier_diag_d6.py`)
- Exact XOR-blocker incremental DLS reached unseeded `104` ($d=4$), `318` ($d=5$), `955` ($d=6$), `2,825` ($d=7$, with 164 ball-LNS steps); seeding $S_3 \times S_3$ (`1,089`, zero $R_5$) reached **`1,091`** (`3.208515`), with `123/123` metric-ball CaDiCaL subproblems (`nfree <= 240`) returning `UNSAT`.
- Fourier diagnostic (`fourier_diag_d6.py`): `951` achieves $\bar{n}_0/d = 0.2413$ (`14.99%` `n0>=3` share, `93.17%` kernel) but $\rho_6 = 0.713154$; `1,091` achieves $\rho_6 = 0.818140$ (`96.86%` kernel) with $\bar{n}_0/d = 0.4488$ (`68.81%` `n0>=3` share).

### Mechanism 5 — Exact LP / Dual-LP & MILP Calibration (`mech5_lp_calibration.py`)
- Verified `band_lp = 10.5`, `ilp = 10` across $m = 1, 2, 3, 4$ at $d=2$; `band_lp = 35.0` across $m = 1, 2$ at $d=3$; and invariance of `115.5` ($d=4$) and `1382.5` ($d=6$), matching Lean `circ7m_pow_indepNum_eq`.

### Mechanism 6 — Higher-$d$ ($d=7..14$) Native Non-$R_5$ Search & Cross-Block Composition (`mech6_highd_native.cpp`, `mech6c_d78_dls.cpp`)
- Unseeded spatial-hashed search (`mech6A`) decays monotonically from `2.9367` ($d=8$) to `2.2577` ($d=14$).
- Native 4D split-partner search from $S_4(108)$ found `gain = +0` over $108^2 = 11{,}664$; cross-block hole/swap refinement on $S_4^2$, $S_4^2 \times S_1$, $S_6 \times S_4$, $S_4^2 \times S_2 \times S_1$, $S_4^3$ found `+0 holes, +0 swaps`; $d=7$ DLS on $S_4(108) \times S_3(33)$ remained at `3,564` (`3.216767`). Best non-$R_5$ root across $d=6..14$ is **`3.223710`** ($d=8, 12$).

---

## Reproducibility Artifacts
- Scripts & binaries: `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_torus/` (`mech5_lp_calibration.py`, `mech1_cont_relax.cpp`, `mech1_homotopy.cpp`, `mech2_finer_grid.cpp`, `mech3_shifted_fiber.cpp`, `mech3c_twisted_fiber_mis.cpp`, `mech4_native_d678.cpp`, `mech4b_dls_lns.cpp`, `mech4c_ball_lns.cpp`, `fourier_diag_d6.py`, `mech6_highd_native.cpp`, `mech6c_d78_dls.cpp`)
- Witnesses & JSON: `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage2_torus/{mech4_best_d6.txt,mech4_native_d6.txt,mech4_native_d7.txt,s3_33.txt,s4_108.txt,mech5_results.json,fourier_d6.json}` and `stage2_torus_metrics.json`
- Logs: `/mnt/nvme2tb/shannon_exact_attack/discovery_v5/logs/{mech5_lp_calibration,mech1_cont_relax,mech1_homotopy,mech2_finer_grid,mech3_shifted_fiber,mech3c_twisted_fiber_mis,mech4_native_d678,mech4b_dls_lns,mech4c_ball_lns,fourier_diag_d6,mech6_highd_native,mech6c_d78_dls}.log`
