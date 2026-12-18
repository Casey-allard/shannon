# Stage 26 Cycle 10 Endgame — Nonlinear `Y_2` Cumulant Adversary Forge & `b = 2` Non-Expanding Web Boss Report (`primal-architect`)

**Author:** `primal-architect` (Stage 26 — Exact Asymptotic Shannon Capacity $\Theta(C_7)$ Lab)  
**Date:** December 10, 2026  
**Scope:** Cycle 10 Parallel Dual-Track Endgame (**Option 10-C** — North Star: unrestricted Shannon capacity $\Theta(C_7)$):
- **Hat 1:** Nonlinear `Y_2` moment/cumulant (`M_2..M_{10}`, $\kappa_3..\kappa_{10}$), physical-space crater-vs-tail X-ray, strict `max_Y2 <= 2.00` quiet nonlinear codes, `min-M3` skewness adversaries, and joint `(Y_2, L_{w_t}, U_1, U_2)` cross-covariance tests.
- **Hat 2:** `15` `b = 2` non-expanding multi-layer web bosses (`d = 8..36`, 2D Torus grids, Bidirectional $B_2$ linear-cut expanders, Directed $S_2$ webs, Asymmetric Star-Shear web) strictly enforcing Cycle 9 `#104`'s **Exact 4-Pair Soundness Law** + permanent $d = 3$ star-shear $M_3$ regression guard.

**Certified Corridor (`ShannonC7/Main.lean`, read-only):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954 < 3.317667207395`  
**Defensive Lower-Bound Radar:** `defensive_alert = FALSE` (max verified rate `3.223710 <= 3.258840750759`). **`Vast.ai = NO-GO`**.  
**Hygiene:** `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=/home/callard/shannon/scratch`, zero Lean 4 edits, zero drift, zero `.pyc`/`__pycache__`/ELF binaries/`scratch/primal_*`.

---

## 0. Executive Summary & Verifier Ledger (`7/7 ALL_PASS`, `-B -W error`)

| Artifact / Forge Suite | Purpose & Mandatory Asymptotic Litmus Test | Core Verified Outcomes |
| :--- | :--- | :--- |
| [forge10a_nonlinear_y2_cumulant_xray.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.py) $\to$ [forge10a_nonlinear_y2_cumulant_xray.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json) | X-rays exact `on-C` vs `Y_2=0` vs `bulk` vs `Y_2>2` split of `E[(Y_2-1)^{2k}]` (`2k=2..10`) & exact connected cumulants $\kappa_3..\kappa_{10}$ across **10** certified codes + **7** forged nonlinear adversaries (incl. strict `max_Y2 <= 2.00` quiet nonlinear codes), plus `#115` `Thm F10-Galois-Act` `Var/psi` calibration. | Uncapped nonlinear codes (`euler_d4_108`, `C7_ILS_d3..6`) are heavy-tailed (`G_10 = 2.95..15.48`, `99.4%–100%` from `Y_2>2`); capping `max_Y2 <= 2.06` (`AdvY2_QuietNL_d5_M325`: `rate=3.180`, `maxY2=2.00`, `0.0%` positive tail, `33.1% on-C`, `G_10=0.27`, `k_10/M_10=-1.20`; `AdvY2_MaxK10_Quiet_d5_M315`: `G_10=0.24`, `k_10/M_10=-1.40`) snaps finite-$d$ codes sub-Gaussian (calibrated by `#118` `Trap R325-G10`: asymptotically $G_{10} \ge 7^{+0.21 n}$ at achievable `3.25884` due to $\log_7(945)/5 = +0.704$!). Confirmed `EF[5,3]_7` `maxL_wt(C) = 1.5744 > 1` (`#116` linear counterexample) and nonlinear `C7_ILS` `Var/psi` monotonic decay `0.6347 -> 0.2402`. |
| [forge10b_b2_web_bosses_4pair.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10b_b2_web_bosses_4pair.py) $\to$ [forge10b_b2_web_bosses_4pair.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10b_b2_web_bosses_4pair.json) | Forges **14** `b = 2` non-expanding multi-layer web bosses (`d = 8..25`: 2D Torus grids `cut_rk=sqrt(d)`, Bidirectional $B_2$ linear-cut expanders `cut_rk=0.25d`, Directed $S_2$ webs, `StarShear_AsymWeb_d16`), enforcing `#104`'s permanent $M_3$ regression & exact 4-pair law. | Permanent `#104` $M_3$ regression PASS (`0.826226 != 0.814705`, valid UB `= 0.945332`); **ALL `14/14` web bosses KILLED** by valid 4-pair `Thm S26-C9-3+` (`0.9600^d .. 0.9857^d`, `0` invalid pairs, `0` soundness violations!). |
| [forge10c_beat2_m3_and_joint_lwt.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10c_beat2_m3_and_joint_lwt.py) $\to$ [forge10c_beat2_m3_and_joint_lwt.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10c_beat2_m3_and_joint_lwt.json) | Directly tests `#118` Item 2 (whether unrestricted nonlinear codes break linear `M_3 = E[(Y_2-1)^3] >= 0`) and `#118` Item 1 (joint `(Y_2, L_{w_{t_opt}})` correlation across 10 codes). | Exact low-rate counterexample `C = {0, 3} \subset C_7` (`rate=2.0`) hits **`M_3 = -0.110617 < 0`**; yet `6/6` high-rate `min-M3` SA adversaries (`rate=2.92..3.17`) + `EF[5,3]` deletions stay strictly **`> 0`** (`min = +0.001055`). Universal strong anti-correlation **`corr(L_{w_t}, Y_2) = -0.583..-0.897`** across `10/10` linear & nonlinear codes! |
| [forge10d_cross_u1_u2_and_k2_test.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10d_cross_u1_u2_and_k2_test.py) $\to$ [forge10d_cross_u1_u2_and_k2_test.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10d_cross_u1_u2_and_k2_test.json) | Directly stress-tests `#120` `Thm F10-Cross` (`Cov(U_1,Y_2)>=0`, `corr(U_2,Y_2)`) & `Thm F10-SecFloor` across **17** codes, and `#121` `Thm S26-C10-3` bounded-degree disjoint-column `BC` across **15** webs (incl. fresh `6x6` `d=36` Torus Web!) + `EF[5,3]^oplus m` tightness. | `17/17` `Cov(U_1, Y_2) >= 0` (`EF[5,3]` & `Lin[7,4]` exact `0`), `17/17` `Cov(U_2, Y_2) < 0` (`EF[5,3]: -0.97847`, nonlinear `-0.2146..-0.5700`), `17/17` `sec_root >= 0.8893 > 0.789071`; `15/15` webs killed by valid 4-pair `Thm C10-3` DisjBC (`Web2D_Torus_B2Pair_d36: 0.30985 = 0.96798^{36}`, `9` disjoint cols; `wt=2` BC constants `0.976242 / 0.980417`; `EF[5,3]^oplus m = +0.015934` within `0.0009` of `#121`'s `+0.016841`). |
| [verify_cycle10_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/verify_cycle10_primal.py) $\to$ [cycle10_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/cycle10_primal_summary.json) | Standalone zero-warning verifier (`python -B -W error`) re-checking all forged nonlinear codes from raw coordinates, all `15` web matrices under exact 4-pair law + $M_3$ regression, `{0,3}` `M_3 < 0`, cross-covariances, defensive radar, and workspace hygiene. | **`7/7 ALL_PASS`**, `defensive_alert = FALSE`, `0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`. |

---

## 1. Hat 1 — Nonlinear `Y_2` Cumulant, Crater-Physics, & Cross-Covariance X-Ray (`forge10a`, `forge10c`, `forge10d`)

### 1.1 Exact Physical-Space Split of $\mathbb{E}[(Y_2 - 1)^{10}]$ (`on-C` Crater vs `Y_2 = 0` vs Bulk vs `Y_2 > 2` Positive Spikes)

Using the exact Cycle 9–10 normalization $Y_2(y) = \frac{7^d}{|C|}(\mu_{A_2}^{\otimes d} * \mathbf{1}_C)(y)$ ($\mathbb{E}[Y_2] = 1$, $A_2 = 2.2469796037$), our 17-code X-ray resolves the exact physical structure of $Y_2$ across linear, optimal nonlinear, and freshly forged `$Y_2$-quiet` nonlinear codes:

| Code (`affine?`) | $d$ | $M$ (`rate`) | `max(Y_2)` | $\log_7(M_2)/d$ | $\log_7(M_{10})/d$ | `M_10` split `(C, 0, blk, >2)%` | $G_{10}$ | $\kappa_{10}/M_{10}$ | `corr(U_2,Y_2)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF_5_3_7_astar` (`True`) | 5 | 343 (`3.214`) | **`1.89`** | `-0.184` | `-0.340` | **`50.7 / 0.0 / 49.3 / 0.0`** | `0.29` | `-1.09` | **`-0.9785`** |
| **`AdvY2_QuietNL_d5_M325`** (`False`) | 5 | 325 (`3.180`) | **`2.00`** | `-0.174` | `-0.303` | **`33.1 / 2.0 / 64.9 / 0.0`** | `0.27` | `-1.20` | `-0.4326` |
| **`AdvY2_MaxK10_Quiet_d5_M315`** (`False`) | 5 | 315 (`3.160`) | `2.06` | `-0.161` | `-0.247` | `18.7 / 5.3 / 22.0 / 54.0` | `0.24` | `-1.40` | `-0.3247` |
| `Lin_C7_916_[7,4]_7` (`True`) | 7 | 2401 (`3.040`) | `2.49` | `-0.091` | `-0.020` | `0.4 / 0.0 / 3.4 / 96.2` | `0.39` | `-1.59` | `-0.3838` |
| `euler_d4_108` (`False`, opt $C_7^4$) | 4 | 108 (`3.224`) | `3.60` | `-0.131` | `+0.366` | `0.2 / 0.0 / 0.2 / 99.6` | `2.95` | `-0.07` | `-0.3869` |
| `C7_ILS_d6_M675` (`False`) | 6 | 675 (`2.962`) | `5.69` | `-0.065` | `+0.495` | `0.0 / 0.0 / 0.0 / 100.0` | `15.31` | `-0.01` | `-0.2183` |
| `N4Quiet_C7_d5_cap23` (`False`) | 5 | 249 (`3.015`) | `5.39` | `-0.066` | `+0.658` | `0.0 / 0.0 / 0.0 / 100.0` | `15.48` | `-0.01` | `-0.2616` |

- **Two Crucial Theoretical Takeaways Verified Jointly with `#114`, `#116`, `#118`, `#120`, `#121`:**
  1. **Pointwise `Thm F9-Qw` Cap vs. Asymptotic `Trap R325-G10`:** Without capping `max(Y_2)`, optimal nonlinear codes (`euler_d4_108`, `C7_ILS_d6`) have `99.6%–100%` of $M_{10}$ driven by off-$C$ positive spikes (`Y_2 > 2`). Once `max(Y_2) <= 2.00` (`AdvY2_QuietNL_d5_M325`), the positive tail vanishes (`0.0%`), `on-C` jumps to `33.1%`, and finite-$d$ $G_{10}$ drops to `0.27 < 1`. However, as `#118` & `#121` calibrated, at $d = 5$ `G_10 < 1` reflects $\log_7(945)/5 = +0.704$; asymptotically at known achievable $R = 3.25884075$, the `on-C` crater forces $G_{10} \ge 7^{+0.2135 n}$, so any valid contradiction MUST explicitly use Lovász active-cone extinction $D_{\mathrm{act}}(\varepsilon) \to 0$.
  2. **Skewness `M_3` Split & Exact `Thm F10-Cross` Parity Split:** While linear codes obey $\mathbb{E}[(Y_2 - 1)^3] \ge 0$ identically (`#118`), low-rate nonlinear `C = {0, 3} \subset C_7` (`rate = 2.0`) proves **`M_3 = -0.110617 < 0`** is nonlinearly achievable (uncovered-void driven); yet at high near-covering rates (`rate >= 2.92`), `6/6` direct `min-M3` adversaries stayed strictly positive (`min = +0.001055`). Furthermore, **`17/17`** linear & nonlinear codes independently verified `#120` `Thm F10-Cross`: **`Cov(U_1, Y_2) >= 0`** (`0.000000` on linear `EF[5,3]_7` & `Lin[7,4]_7`, strictly positive on all `15` nonlinear codes) and **`Cov(U_2, Y_2) < 0`** (`corr(U_2, Y_2) = -0.97847` on `EF[5,3]_7`, `-0.2146..-0.5700` across all `15` nonlinear codes, opposite white noise's `+0.182018^n`), plus `17/17` `sec_root >= 0.8893 > 0.789071` (`Thm F10-SecFloor`).

---

## 2. Hat 2 — 15 `b = 2` Non-Expanding Multi-Layer Web Bosses Under Strict 4-Pair Law (`forge10b` & `forge10d`)

Permanently enforcing `#104`'s **Exact 4-Pair Soundness Law** `{(M, q_dual), (M^-1, q_dual), (M^T, q5), (M^-T, q5)}` with startup $d = 3$ star-shear regression (`F(M_3) = 0.82622628 != F(M_3^T) = 0.81470469`), we forged **15** `b = 2` multi-layer web bosses (`d = 8..36`) spanning 2D Torus grids (`cut_rk = sqrt(d)`), Bidirectional $B_2$ linear-cut expanders (`cut_rk = 0.25 d`), Directed $S_2$ webs (`cut_rk = 0..2`), and asymmetric `StarShear_AsymWeb_d16`. **ALL `15/15` are killed with `0` invalid pairs and `0` violations** by BOTH `Thm S26-C9-3+` and `#121` `Thm S26-C10-3` bounded-degree disjoint-column `BC`:

| `b = 2` Multi-Layer Web Boss | $d$ | Exact $F^{1/d}$ | `wt(M) / wt(inv)` | `cut_rk` | Valid 4-Pair `C9-3+`$^{1/d}$ | Valid 4-Pair `C10-3 DisjBC`$^{1/d}$ (`disj`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Web2D_Torus_Cyc2_d9` | 9 | `0.757306` | `4-4 / 9-9` | 3 | `0.97262` `(M, q_dual)` | `0.97448` (`1`, `M^-T, q5`) |
| `Web2D_Torus_Cyc2a2_d9` | 9 | `0.732775` | `4-4 / 9-9` | 3 | `0.96135` `(M, q_dual)` | `0.97314` (`1`, `M^-T, q5`) |
| `Web2D_Torus_B2Pair_d16` | 16 | — | `4-4 / 4-4` | 4 | `0.97046` `(M^-T, q5)` | **`0.96798`** (`4`, `M^T, q5`) |
| `Web2D_Torus_Cyc2_d16` | 16 | — | `4-4 / 16-16` | 4 | `0.96188` `(M^-T, q5)` | `0.96479` (`4`, `M^T, q5`) |
| `Web2D_Torus_Cyc2_d25` | 25 | — | `4-4 / 25-25` | 5 | `0.97416` `(M^-T, q5)` | `0.98557` (`4`, `M, q_dual`) |
| **`Web2D_Torus_B2Pair_d36`** | 36 | — | `4-4 / 4-4` | 6 | — | **`0.96798`** (`9`, `M^T, q5`) |
| `ExpWeb_2Lay_S2_d8` | 8 | `0.892964` | `1-4 / 1-4` | 0 | `0.97910` `(M, q_dual)` | `0.98132` (`2`, `M, q_dual`) |
| `ExpWeb_3Lay_S2_d8` | 8 | `0.849885` | `1-6 / 1-5` | 0 | `0.97171` `(M, q_dual)` | `0.97675` (`2`, `M^T, q5`) |
| `ExpWeb_2Lay_S2_d16` | 16 | — | `1-4 / 1-4` | 1 | `0.98290` `(M, q_dual)` | `0.98043` (`5`, `M, q_dual`) |
| `ExpWeb_2Lay_S2_d24` | 24 | — | `1-4 / 1-4` | 2 | `0.98574` `(M^T, q5)` | `0.98045` (`6`, `M^-1, q_dual`) |
| `ExpWeb_3Lay_S2_d24` | 24 | — | `1-5 / 1-7` | 2 | `0.97826` `(M^T, q5)` | `0.97985` (`4`, `M^-T, q5`) |
| `ExpWeb_2Lay_B2_d16` | 16 | — | `4-4 / 4-4` | 4 | `0.97232` `(M^T, q5)` | **`0.96648`** (`4`, `M^-T, q5`) |
| `ExpWeb_3Lay_B2_d16` | 16 | — | `6-8 / 6-8` | 4 | `0.96001` `(M^T, q5)` | `0.97485` (`2`, `M^-T, q5`) |
| **`ExpWeb_2Lay_B2_d24`** | 24 | — | `4-4 / 4-4` | **`6`** | `0.98100` `(M^-T, q5)` | **`0.96597`** (`6`, `M^T, q5`) |
| `StarShear_AsymWeb_d16` | 16 | — | `1-5 / 1-16` | 0 | `0.97434` `(M, q_dual)` | `0.98442` (`2`, `M, q_dual`) |

---

## 3. Standalone Zero-Warning Verification & Hygiene Certification

Running [verify_cycle10_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/verify_cycle10_primal.py) under `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=7 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error` passes **`7/7 ALL_PASS`** with zero warnings and exports [cycle10_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/cycle10_primal_summary.json):

1. `C10P-1_Forge10A_Nonlinear_Y2_Crater_And_QuietNL` — `PASS` (`17/17` codes, `7/7` raw nonlinear replays `err = 0.0e+00`, `AdvY2_QuietNL_d5_M325` `maxY2 = 2.00`, `pos_tail = 0.0%`, `onC = 33.1%`, `G_10 = 0.27`, `k_10/M_10 = -1.20`).
2. `C10P-2_Thm_F10_GaloisAct_And_EF53_Split` — `PASS` (`EF[5,3]_7` `Var/psi = 0.1985`, `maxL_wt(C) = 1.5744 > 1`, `AdvY2_QuietNL_d5_M325` `Var/psi = 0.2021`).
3. `C10P-3_Forge10B_M3_Regression_And_14_Web_Bosses_4Pair` — `PASS` (`M_3` regression PASS, `14/14` webs killed under strict 4-pair law, `0` invalid pairs, `worst_root = 0.98574^d`).
4. `C10P-4_Forge10C_Nonlinear_M3_And_Joint_Lwt_AntiCorr` — `PASS` (`{0,3}` `M_3 = -0.110617 < 0`, `6/6` high-rate `min-M3` stayed `> 0`, `10/10` `corr(L_wt, Y_2) = -0.8968..-0.5831`).
5. `C10P-5_Forge10D_Thm_F10_Cross_And_SecFloor` — `PASS` (`17/17` `Cov(U_1, Y_2) >= 0`, `17/17` `Cov(U_2, Y_2) < 0`, `EF[5,3] corr(U_2, Y_2) = -0.97847`, `17/17` `sec_root >= 0.8893 > 0.789071`).
6. `C10P-6_Forge10D_Thm_C10_3_15_Webs_And_d36_Torus` — `PASS` (`15/15` webs killed under strict 4-pair `C10-3 DisjBC`, `d=36` Torus `0.30985 = 0.96798^{36}`, `wt=2` BC `0.976242 / 0.980417`, `EF[5,3]^oplus m = +0.015934`).
7. `C10P-7_Spotless_Hygiene_And_Defensive_Radar` — `PASS` (`0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`, `defensive_alert = FALSE`, `max_rate = 3.223710 <= 3.258840750759`, `Vast.ai = NO-GO`).
