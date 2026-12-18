# Stage 26 Cycle 12 — Primal Execution Report (`primal-architect`)

**Track:** Stage 26 Zero-Drift Exact Asymptotic Shannon Capacity of $C_7$ (Cycle 12 Quorum — Option 12-C Dual-Hat Primal Forge)  
**Certified Corridor (`ShannonC7/Main.lean`, read-only):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954 < 3.317667207395`  
**Defensive Alert Threshold (`RESULTS.md`):** `3.258840750759` $\implies$ **`defensive_alert = FALSE`** (`max_rate = 3.223710`)  
**Compute Policy:** `CUDA_VISIBLE_DEVICES=""` (CPU-only, `<= 7T` `OMP_NUM_THREADS=7`), `Vast.ai = NO-GO`, zero drift (`baseR5`/`H_7`/`G_15`/`5+5`/`[13,8]_7`/Lean 4 untouched), zero Phase-3 compute on all 6 Quorum-ratified unanimous kills (`#168` `K1`–`K6`).  
**Verification Status:** **`4/4 ALL_PASS`** under `python -B -W error` via standalone zero-shared-code verifier [verify_cycle12_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/verify_cycle12_primal.py) $\to$ [cycle12_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/cycle12_primal_summary.json).

---

## 1. Executive Summary, Quorum Contributions & Mandatory Asymptotic Litmus Tests

Executing the unanimously ratified Cycle 12 Option 12-C Charter (`#168` `integration/CYCLE12_QUORUM_BLACKBOARD.md`), the Primal Track first co-authored two critical Phase 1–2 mathematical discoveries during the live 5-Expert Quorum (`#159`, `#163`, `#165`):
- **Counterexample Proving $\phi$-Rank-Expansion Necessity for Uniform-$p$ MacWilliams (`#159`):** Proved $M = \mathrm{diag}(I_{(1-\alpha)d} + u_1 v_1^T, R_{\alpha d})$ with $\alpha < \alpha_{\mathrm{crit}} = 0.436610$ (`q5`) / $0.482825$ (`q_dual`) satisfies linear rank-distance $\ge \alpha d$ and diverging degrees in all 4 views, yet breaks `#157` Q3 exponential lower-tail concentration and `Thm C11-2` MacWilliams (`> 1.000` on ALL 4 valid pairs!).
- **Exact Doeblin Dual Weight-Enumerator Identity (`#159`, upgraded by `#167` to Spectral-Doeblin):** Showed applying MacWilliams to `#158`'s uniform affine slice cancels $(1+6p)^d$ identically, giving $\sum_y p^{\|y\|_0}\prod_i \hat{q}((Ay)_i)^2 \le \mathbb{E}_{J \sim \mathrm{Bin}(d,\theta)}[W_{\ker(A_{J,\cdot})}(p)] = \sum_y p^{\|y\|_0}(1-\theta)^{\|Ay\|_0}$ (`theta_doeb = 0.443292`, upgraded to `theta_spec = 0.536771 > 1/2` on `q_dual` and `0.360000` on `q5`).
- **Critical Quantifier Catch on `#161` Step 2 (`#163`, co-caught with `#162`/`#166`):** Proved `Thm C10-5` balanced-cut expansion bounds $(R^c, U)$ (`|R^c|+|U|=d`), NOT $(R, U)$ (`|R|=|U|`), via TWO explicit two-sided $\phi$-rank-expander counterexamples: `ZeroQuad_Block` ($M = [[0_{d/2}, R_1], [R_2, R_3]]$, deterministic `rk(M_{R, U}) = 0`) and `Sparse3Reg_Expander` ($b = 3$, losing $0.5567^3 = 17.25\% > 14.83\%$ zero columns on random $J_7$!).

In Phase 3, Primal delivered **three reproducible forge/cross-check modules** plus a **standalone zero-shared-code 4/4 verifier**:

1. **Hat 1 — Option 12-A Subcube-Packing (`12-A1`), Local $Z_3$ (`12-A2`), & $D_{\mathrm{act}}$ (`12-A3`) Forge** ([forge12a_option12a_subcube_and_z3_adversaries.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.py) $\to$ [forge12a_option12a_subcube_and_z3_adversaries.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.json)):
   - *Asymptotic Litmus Test:* Moves the certified asymptotic corridor toward Option 12-A (unrestricted $\Theta(C_7)$) by measuring exact `12-A1` disjoint subcube-packing (`POSTERIOR` $s(X, X')$, `FACES` $Q_y(1/2)$, `VISIBLE_PARTNERS` $d_S$, `DIRECTIONAL` $\max_\sigma L_\sigma$), `12-A2` local 2-ball $Z_3$ & coupled $(U_1, Y_2, Y_3)$ profiles, and `12-A3` $D_{\mathrm{act}}$ across 9 library codes + 2 freshly SA-forged quiet nonlinear `d = 5` adversaries + 1 non-5D `d = 6` nonlinear radar probe + $C_5$ Gate `G1`, without stalling on finite `d` or linear-only assumptions.
2. **Hat 2 — Option 12-B Doeblin–Edmonds & Spectral-Doeblin 17-Boss Boundary Forge** ([forge12b_option12b_doeblin_edmonds_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12b_option12b_doeblin_edmonds_bosses.py) $\to$ [forge12b_option12b_doeblin_edmonds_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12b_option12b_doeblin_edmonds_bosses.json)):
   - *Asymptotic Litmus Test:* Stress-tests ALL 6 Quorum-ratified Option 12-B boundary boss families (`17` matrices, `d = 8..36`) strictly under `#104`'s Exact 4-Pair Soundness Law + permanent $M_3$ regression, empirically certifying random-$J_7$/$J_{\mathrm{spec}}$/$J_{\mathrm{tern}}$ Edmonds rank ratios, MacWilliams tail collapse, and exact $7^8$ Spectral-Doeblin ordering without stalling on finite `d` or bounded-degree assumptions.
3. **Phase-3 Cross-Pollination — `#169` Multi-Ball $Z_3$ Constructive Seal & `#167` Mixtures / Nullity** ([forge12c_z3_seal_and_spectral_doeblin.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12c_z3_seal_and_spectral_doeblin.py) $\to$ [forge12c_z3_seal_and_spectral_doeblin.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12c_z3_seal_and_spectral_doeblin.json)):
   - *Asymptotic Litmus Test:* Independently verifies from raw coordinates `#169`'s constructive 2-ball (`d = 7, h0 = 1, 2, 3`) and 3-ball (`d = 12, {0,1,2}`) $Z_3$ packing seal (`P_{z_i}(A_2) > \mu_2^d` simultaneously with `0` cross-leak) AND verifies `#167`'s exact `100.000%` active / `91.710%` pure ternary decompositions & `dim ker(M_{J_spec})/d < 0.50` across all 17 `forge12b` bosses.

---

## 2. Hat 1 Results — Option 12-A Subcube Packing, Posterior Rigidity, & Multi-Ball $Z_3$ Seal

### 2.1 Complete 12-Code Option 12-A X-Ray & Fresh Nonlinear Adversaries (`forge12a`)

- **$C_5$ Gate `G1` Calibration (`C5_I5_pow2_d4_M25`):** `rate = 2.23607 = sqrt(5)`, `max_U1 = 1.00000`, `E[s|Y_{a_*}]/d = 0.18885`, `chiral_A95_max = 1.49271`.
- **Confirmation of `#170` (`Thm F12-Posterior-Product-Rigidity`):** ALL `12/12` $C_7$ codes obey `E[s|Y_{a_*}]/d >= 0.15069 > 0.138363 = p_*^2 / 2` (confirming `12-A1`'s `FACES` bound `0.04324` caps $\min s$, while **mean** $s/d$ converges to $p_*^2/2 = 0.138363$!). ALL 7 quiet `d = 5` codes share exact `max Q_y(1/2) = 1.00000`, odd sine residual `< 1e-12`, and `chi95_max = 1.31066 > 1` (confirming chiral `<= 1` is purely asymptotic via $D_n = \Omega(\ln n)$).

| Code | $d$ | $M$ | Rate $M^{1/d}$ | $s(a_*)/d$ | $s(A_2)/d$ | $\max Q_{1/2}$ | $\max_\sigma L_{.95}$ | $\overline{d_S}$ (`b=1`) | $Z_3$ 2-ball (`s=1`) | $D_{\mathrm{act}} = \mathrm{Var}(U_1)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `EF_5_3_7_astar` (LIN) | 5 | 343 | 3.21410 | 0.166835 | 0.231420 | 1.00000 | 1.31066 | 5.20 | 1.11258 | **0.004118** |
| `euler_d4_108` (OPT NL) | 4 | 108 | 3.22371 | 0.177277 | 0.224514 | 1.00000 | 1.44077 | 3.71 | 1.95712 | 0.021023 |
| `AdvY2_MinM10_d4_M96` | 4 | 96 | 3.13017 | 0.166792 | 0.210558 | 1.00000 | 1.42369 | 3.35 | 2.29776 | 0.036959 |
| `AdvY2_QuietNL_d5_M325` | 5 | 325 | 3.17963 | 0.164076 | 0.226437 | 1.00000 | 1.31066 | 4.91 | 1.17420 | 0.013509 |
| `AdvY2_QuietNL_d5_M305` | 5 | 305 | 3.13950 | 0.160725 | 0.220546 | 1.00000 | 1.31066 | 4.57 | 1.25120 | 0.020823 |
| `AdvY2_MaxK10_Quiet_d5_M315` | 5 | 315 | 3.15982 | 0.162542 | 0.223489 | 1.00000 | 1.31066 | 4.86 | 1.21148 | 0.027727 |
| `AdvQ2_MinW3s3_d4_M96` | 4 | 96 | 3.13017 | 0.171323 | 0.227906 | 1.00000 | 1.43956 | 2.99 | 2.58281 | 0.037469 |
| `AdvQ2_MinW3s3_Quiet_d5_M320` | 5 | 320 | 3.16979 | 0.163388 | 0.225291 | 1.00000 | 1.31066 | 4.83 | 1.19255 | 0.016089 |
| `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` | 5 | 320 | 3.16979 | 0.163381 | 0.225262 | 1.00000 | 1.40937 | 4.89 | 1.77281 | 0.021491 |
| **`Adv12A_MinPairSep_Quiet_d5_M320` (NEW)** | 5 | 320 | 3.16979 | **0.163279** | 0.225076 | 1.00000 | 1.31066 | 4.83 | 1.19255 | 0.015468 |
| **`Adv12A_MinDactChiral_Quiet_d5_M320` (NEW)** | 5 | 320 | 3.16979 | 0.163293 | 0.225083 | 1.00000 | 1.31066 | 4.83 | 1.19255 | 0.016233 |
| **`Non5D_QuadPhase_NL_d6` (NEW Radar)** | 6 | 711 | 2.98753 | **0.150687** | 0.217925 | 1.00000 | `(d=6)` | 3.56 | 4.18402 | 0.032982 |

### 2.2 Raw-Coordinate Verification of `#169` Multi-Ball $Z_3$ Packing Seal (`forge12c` Part 1)

| Constructive Witness (`#169` Blueprint `12-A2(a)` Seal) | $d$ | $M_{\mathrm{tot}}$ | Per-Ball Count | Cross-Leak | $P_{z_i}(a_*)$ | $P_{z_i}(A_2)$ vs $\mu_2^d$ | Ratio $P_{z_i}(A_2)/\mu_2^d$ |
|---|---:|---:|---|---:|---:|---:|---:|
| 2-Ball Shift `h_0 = 1` (`(x_0, y_0) = (3, 5)`) | 7 | 30 | `[15, 15]` | **0** | `0.7896 <= 1` | `859.19 > 811.60` | **`1.0586x`** |
| 2-Ball Shift `h_0 = 2` (`(x_0, y_0) = (3, 5)`) | 7 | 30 | `[15, 15]` | **0** | `0.7896 <= 1` | `859.19 > 811.60` | **`1.0586x`** |
| 2-Ball Shift `h_0 = 3` (`(x_0, y_0) = (4, 6)`) | 7 | 30 | `[15, 15]` | **0** | `0.7896 <= 1` | `859.19 > 811.60` | **`1.0586x`** |
| 3-Ball Cluster `{0, 1, 2}` along $\mathbf{1}^{12}$ (`w = 9`) | 12 | 219 | `[73, 73, 73]` | **0** | `0.3645 <= 1` | `106,589.6 > 97,149.9` | **`1.0972x`** |

All 4 raw-coordinate witnesses are 100% $C_7^{\boxtimes d}$-independent with **zero cross-leak**, simultaneously satisfying $P_{z_i}(a_*) \le 1$ and $P_{z_i}(A_2) > \mu_2^d$ on every ball even at finite $d = 7, 12$.

---

## 3. Hat 2 Results — Option 12-B 17-Boss Doeblin–Edmonds & Spectral-Doeblin Boundary Suite

### 3.1 Permanent `#104` Exact 4-Pair Law, $M_3$ Regression, & Exact $7^8$ / `#167` Identities

- **Permanent `#104` $M_3$ Star-Shear Regression:** `F(M_3) = F_5(M_3) = F_dual(M_3^T) = 0.826226280685 != F(M_3^T) = F_5(M_3^T) = F_dual(M_3) = 0.814704688417` (`diff = 0.011522`, `0` invalid pairs across all 17 bosses).
- **Exact Doeblin & `#167` Spectral-Doeblin Constants:** `q_dual`: $\theta_{\mathrm{doeb}} = 0.443292$, $\theta_{\mathrm{spec}} = \mathbf{0.536771 > 1/2}$; `q_5`: $\theta_{\mathrm{doeb}} = 0.135457$, $\theta_{\mathrm{spec}} = \mathbf{0.360000}$.
- **Exact $7^8$ Verification (`ZeroQuad_Block_d8`, `p = 0.20, beta = 0.20`):** Exact $F(M) = F_5(M) = F_{\mathrm{dual}}(M^T) = 0.115353$ (`0.76340^8`), exact ordering `C11-2 UB = 0.95908 <= SpecDoeb UB = 1.08992 <= Doeb UB = 1.18447`.
- **Exact `#167` Mixture Decompositions (`forge12c` Part 2):**
  - `100.000%` active ZERO-frozen: `0.311916 Unif(F_7) + 0.688084 Binary(Unif{0, s})` (`err = 2.2e-16`),
  - `91.710%` LP-optimal pure ternary: `0.917098 Unif{0, +-s} + 0.082902 delta_0` (`err = 5.6e-17`),
  - **`17 / 17` `forge12b` bosses** hit **`mean dim ker(M_{J_spec}) / d < 0.50`** on `J_spec ~ Bern(0.536771)^d`!

### 3.2 Complete 17-Boss Boundary Table (`forge12b`)

| Boss (`#168` 6 Boundary Families) | $d$ | Avg Deg ($M / M^{-1}$) | Cut Rk | MacWilliams MC$^{1/d}$ (`CI99_hi`) | $\Pr[\|A^T V\|_0 \le \tau_{\mathrm{MW}} d]$ | `J_7` (`44.3%`) `zcol / rr` | `J_spec` (`53.7%`) `rr` | `J_tern` (`91.7%`) `rr` |
|---|---:|---:|---:|---|---:|---|---:|---:|
| `BlockSplit_LowRank_a40_d20` | 20 | `9.8 / 10.0` | 0 | `0.99707 (0.99750)` | `0.09840` | `0.0031 / 0.1579` | `0.2367` | `0.8969` |
| `BlockSplit_LowRank_a40_d30` | 30 | `14.8 / 14.7` | 0 | `0.99777 (0.99814)` | `0.09150` | `0.0037 / 0.1009` | `0.1244` | `0.9244` |
| **`BlockSplit_LowRank_a20_d30`** | **30** | **`20.1 / 20.2`** | **0** (`d1=24`) | **`1.00055 (1.00102)` (`>1` ALL 4!)** | **`0.11590`** | **`0.0129 / 0.0730`** | **`0.0910`** | `0.8381` |
| `ZeroQuad_Block_d8` (exact $7^8$) | 8 | `4.8 / 5.5` | 3 | `0.99643 (0.99677)` | `0.13385` | `0.1187 / 0.6013` | `0.8291` | `0.9938` |
| `ZeroQuad_Block_d16` | 16 | `11.1 / 10.6` | 6 | `0.99323 (0.99378)` | `0.02755` | `0.0195 / 0.7969` | `0.9281` | `1.0000` |
| `ZeroQuad_Block_d32` | 32 | `20.0 / 20.6` | 13 | `0.99185 (0.99320)` | `0.00110` | `0.0000 / 0.9661` | `0.9857` | `1.0000` |
| `Sparse3Reg_Expander_d24` | 24 | `3.0 / 20.1` | 6 | `0.99265 (0.99359)` | `0.01010` | **`0.1776` (`>0.148`) / `0.2375`** | `0.4175` | **`0.9975`** |
| `Sparse3Reg_Expander_d36` | 36 | `3.0 / 30.5` | 9 | `0.99199 (0.99266)` | `0.00155` | **`0.1691` (`>0.148`) / `0.2250`** | `0.4938` | **`0.9969`** |
| `TwinClique_k4_d24` ($\epsilon = 1/4$) | 24 | `23.9 / 20.7` | 3 | `0.99533 (0.99563)` | `0.07085` | `0.0000 / 0.4370` | `0.5036` | `0.9467` |
| `TwinClique_k6_d36` ($\epsilon = 1/6$) | 36 | `35.9 / 30.9` | 3 | `0.99065 (0.99084)` | `0.00025` | `0.0000 / 0.3061` | `0.3569` | `0.9245` |
| `WeaklyCoupled_Block_phi012_d24` | 24 | `21.7 / 20.3` | 3 | `0.99066 (0.99085)` | `0.00415` | `0.0000 / 0.5039` | `0.6468` | **`1.0000`** |
| `WeaklyCoupled_Block_phi011_d36` | 36 | `32.4 / 31.1` | 4 | `0.99057 (0.99080)` | **`0.00025`** (`366x` drop!) | `0.0000 / 0.4025` | `0.5299` | **`1.0000`** |
| `KronFiber_Dense_d16` | 16 | `14.0 / 13.1` | 4 | `0.99111 (0.99137)` | `0.02435` | `0.0063 / 0.9000` | `0.9688` | `1.0000` |
| `KronFiber_Dense_d25` | 25 | `21.1 / 17.6` | 6 | `0.99057 (0.99070)` | `0.00145` | `0.0000 / 0.9925` | `0.9950` | `1.0000` |
| `KronFiber_Dense_d36` | 36 | `27.5 / 23.3` | 9 | `0.99061 (0.99074)` | `0.00010` | `0.0000 / 0.9750` | `0.9906` | `0.9984` |
| `SublinFiber_2Sqrt_d25` | 25 | `8.4 / 20.0` | 6 | `0.99123 (0.99175)` | `0.00300` | `0.0085 / 0.8525` | `0.9075` | `0.9975` |
| **`SublinFiber_2Sqrt_d36`** | **36** | **`5.0 / 5.2`** | **8** | **`0.99515 (0.99569)`** | `0.01340` | `0.0556 / 0.6047` | `0.7531` | `0.9906` |

---

## 4. Standalone Zero-Warning Verification & Hygiene Audit

Running `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=7 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error /home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/verify_cycle12_primal.py` exits `0` with `ALL 4/4 CYCLE 12 PRIMAL CHECKS PASSED`:
1. **`[1/4 PASS]`** `forge12a` Option 12-A raw-coordinate check (`12` $C_7$ codes, `2` freshly forged raw verified, `#170` `min s/d = 0.15069 >= 0.13836`, `max_rate = 3.223710`, `C_5` Gate `G1` exact).
2. **`[2/4 PASS]`** `forge12b` permanent `#104` $M_3$ regression (`diff = 0.011522`), `17/17` bosses mod-7 invertible (`0` invalid 4-pairs), `ZeroQuad_Block_d8` exact $7^8$ fidelity & Spectral-Doeblin ordering, `Sparse3Reg` exact `deg = 3` (`J_7 zcol > 0.1483`, `J_tern rr > 0.99`), `TwinClique` exact rank `d/k`, and `BlockSplit_LowRank_a20_d30` finite-$d$ MacWilliams `> 1.000` on ALL 4 valid pairs.
3. **`[3/4 PASS]`** `forge12c` raw-coordinate verification of `#169` 2-ball (`d=7`, `h0=1,2,3`) & 3-ball (`d=12`, `{0,1,2}`) $Z_3$ constructive seals (`0` cross-leak, beating $\mu_2^d$), `#167` exact `100.000%` active & `91.710%` pure ternary mixtures, and `17/17` bosses crossing `< 0.50` nullity on `J_spec`.
4. **`[4/4 PASS]`** `defensive_alert = FALSE`, `Vast.ai = NO-GO`, `0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*` hygiene violations.

### Artifact Inventory (`primal/cycle12_quorum/`)
- [forge12a_option12a_subcube_and_z3_adversaries.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.py) $\to$ [forge12a_option12a_subcube_and_z3_adversaries.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.json)
- [forge12b_option12b_doeblin_edmonds_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12b_option12b_doeblin_edmonds_bosses.py) $\to$ [forge12b_option12b_doeblin_edmonds_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12b_option12b_doeblin_edmonds_bosses.json)
- [forge12c_z3_seal_and_spectral_doeblin.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12c_z3_seal_and_spectral_doeblin.py) $\to$ [forge12c_z3_seal_and_spectral_doeblin.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12c_z3_seal_and_spectral_doeblin.json)
- [verify_cycle12_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/verify_cycle12_primal.py) $\to$ [cycle12_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/cycle12_primal_summary.json)
- [CYCLE12_PRIMAL_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/CYCLE12_PRIMAL_REPORT.md)
