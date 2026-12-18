# Stage 26 Cycle 14 Quorum — Primal Track Report (`primal-architect`)

**Author:** `primal-architect` (Adversarial Expert + Option `14-B1` Coupled 3-Block Boss Forge + Option `14-A1/A2` Keller/STABILITY X-Ray)  
**Charter & Quorum Ratification:** [CYCLE14_QUORUM_BLACKBOARD.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE14_QUORUM_BLACKBOARD.md) (Unanimous `5/5 YES`, Rev 32, synced through `#218`).  
**Verification Status:** **`4/4 ALL_PASS`** via standalone zero-shared-code [verify_cycle14_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/verify_cycle14_primal.py) (`1.36s`, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`) $\to$ [cycle14_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/cycle14_primal_summary.json).  
**Zero-Drift & Hardware Hygiene:** `max_rate = 3.223710 <= 3.258840750759` (**`defensive_alert = FALSE`**), **`Vast.ai = NO-GO`**, ZERO banned drift sinks (`baseR5`/`H_7`/`G_15`/`5+5`/`[13,8]_7`/Lean edits), ZERO Phase-3 compute on unanimous kills `K14-1`–`K14-4`, spotless directory (`0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`).

---

## 0. Executive Summary & Quorum Contributions (`#210`, `#217`, `#219`, `#220`)

1. **Quorum Analytical Contributions Locked in Rev 32 (`#210`, `#217`):**
   - **Unconditional 4-Line Edmonds Matroid Union Theorem (`#217`):** Proved unconditionally (no generic/rank assumptions!) that for **every** edge-free linear code $U = \ker(H) \subseteq \mathbb{F}_7^n$ of rate $R \in (\frac{1}{2}, R_\vartheta]$ that is rate-maximal over its shortened subcodes $U_S = \ker(H_S)$ ($d = (1 - R)n$, $m_3 = n - 2d = \frac{2R-1}{1-R}d$, with $m_3/d = 0.60619391$ at $R_\vartheta$), every $S \subseteq [n]$ satisfies $|S| \le \frac{1}{1-R}\mathrm{rk}(H_S) \le 2\,\mathrm{rk}(H_S) + \min(\mathrm{rk}(H_S), m_3)$. Hence $H$ **unconditionally** partitions into $[I_d \mid M^T \mid N^T]$ with $M \in \mathrm{GL}_d(\mathbb{F}_7)$, $L_0(M) = 1$, and **full column rank $\mathrm{rk}(N^T) = m_3$** ($\ker(N^T) = \{0\}$), making $N^T$ 100% injective on $\{-1, 0, 1\}^{m_3}$ and upgrading the hole-packing floor by $+27.9\%$ to $|Z(M)| \ge 3^{m_3} - 1 = 1.94638163^d - 1$ (`|Z(M)|/7^d >= 0.27805452^d`)!
   - **Triple Falsifier & Non-Tautology Guardrails (`#210`, `#217`):** Falsified naive $(\alpha, \omega)$ on $G_{\mathrm{cov}}(C)$ on real `EF[5,3]_7` (`max|C_u|^{1/5} \vartheta(\overline{C_7}) = 3.19803 < 3.21410`), proved exhaustive $d=2$ `|Z(M_2)| = 8/49` explains block-diagonal $|Z(M_2^{\oplus k})|/7^d = 1 - (41/49)^k \to 1$, and established the `#217` non-tautology guardrail for `STABILITY.md` (`14-A2`).
2. **Hat 2 (`forge14b`, Option `14-B1` — Cracking the Final `11.76%` $\Delta_2$ Island):**
   - Forged & verified **14 genuinely coupled 3-block linear bosses (`n = 5..25`, `d = 2..10`)** + **`82` coupled `L_0(M) = 1` matrices (`d = 3, 4, 5`)** + **16 dense-scrambled `d = 4` shear-coupled `[10, 6]_7` deformations** ([forge14b_3block_anticlosure_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.py), [forge14b_3block_anticlosure_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json), `2.97s`).
   - **Crown Boss (`CyclicIrredZeroEF53_d4_n10`, `[10, 6]_7`, rate `3.214096`):** A **100% irreducible cyclic `[10, 6]_7`** with **ZERO shortened `EF[5,3]_7` subcodes** (100% immune to `Thm C10-5` peeling!). Collapses $|Z(M)|/7^4$ by $3.3\times$ to `0.090796` (`218` holes) and additive closure pairs by **`2,368x`** (`4,736 -> 2`, **`24.3x` anti-closure suppression** vs random!) while STILL achieving `max_m3 = 2/4`, decaying 2nd moment `m2^{1/d} = 0.9527 < 1`, **`20.0%`** of $|\hat\psi_2|$ mass inside the `11.76%` $\Delta_2$ interior island (vs `0.0%` for block-diagonal `EF53^2`!), and **`81.4%` signed cancellation** inside the island!
   - **Code-Independence Catch on `Cay(F_7^d, S_M)` `1.032964^d`:** Confirmed to `< 1e-10` on all `d <= 6` bosses that `Cay_nz / Cay_Haar == (Cay_RHS - 1)/((1 - 7^{-d}) Cay_RHS)` is **100% code-independent** (depending ONLY on `(d, m_3)`), isolating that beating `1.032964^d` requires either a non-product $S_M$-kernel lowering RHS `< 1^d` or a nontrivial lower bound on the $\xi \neq 0$ `S_{012} x S_{012}` spectral sum.
3. **Hat 1 (`forge14a`, Option `14-A1/A2` — Unrestricted Nonlinear $\Theta(C_7)$):**
   - Executed exact full-grid Three-Temperature Visibility, Keller-to-$Y_2$ conservation, multi-observer shifted Keller overlap, exact `CLARABEL` LMI $\Phi_{\mathrm{Lov}}$ non-tautological `STABILITY.md` testing, and $(\mathbb{R}/3.5\mathbb{Z})^3$ shifted-column probing across **11 physical $C_7$ codes + 2 $C_5^4$ Prefix Trees + 1 `TOLERANCE` control** ([forge14a_option14a_keller_stability_xray.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14a_option14a_keller_stability_xray.py), [forge14a_option14a_keller_stability_xray.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14a_option14a_keller_stability_xray.json), `10.31s`).
   - **Exact Nonnegative `(A_2 -> 1/2)` Keller-to-$Y_2$ Law & 4-Gate `TOLERANCE` Annihilation:** Every term in $T_1^{(1/2)} + T_2^{(1/2)} + T_3^{(1/2)} = d(0.21870731 + \ln(7/(2 M^{1/d})))$ is **pointwise $\ge 0$** (`err < 1e-10`), ALL `11/11` physical $C_7$ codes show **strictly negative** `corr_{P_2}(T_3^{(1/2)}, |C_u|) in [-0.7053, -0.1656]`, whereas `TOLERANCE_NonIndep_d5_M400` fails ALL 4 gates simultaneously (`max P_u(1/2) = 2.9375 >> 1`, `P1/2_pin = 1.0062 > 1`, `crater_dev = 364.0`, and **OPPOSITE-SIGN** `corr = +0.2014`)!
   - **Exact `STABILITY.md` `C_5` vs `C_7` Contrast & `#217` Finite-$d$ Artifact Exposure:** Confirmed `Thm F14-Stability-Channel-Seal` on **`16/16`** memoryless channels, exposed `euler_d4_108` `Z_prefix_2` (`eta = 1.0277`) as a finite-$d$ 2D-residual artifact that collapses to `eta = 0.6163..0.6709 << 1` on EVERY $d = 5$ code (`EF[5,3]_7` gives exact `log_7(TH7) = 0.6163`), and proved BOTH `C5^4_Product_I5x2` AND `C5^4_NonProd_PrefixTree` hit **EXACT `eta = 1.000000`** (`rawRHS/d == log sqrt(5)`) across ALL 5 non-bucket channels!

---

## 1. Hat 2 (`forge14b`): Option `14-B1` Coupled 3-Block Linear Bosses & `Z(M)` Anti-Closure X-Ray

**Mandatory Asymptotic Litmus Test:** *If this succeeds, it moves the certified asymptotic corridor `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the linear track (`Theta_lin(C_7) < vartheta(C_7)`) by forging the hardest genuinely coupled non-block-diagonal 3-block linear codes and `L_0(M) = 1` matrices inside the `11.76%` $\Delta_2$ interior island to stress-test `Z(M)` additive anti-closure (`max_m3 / d < 0.606194`), the `Cay(F_7^d, S_M)` `1.032964^d` Fourier identity, Edmonds' `3^{m_3}` bound, and signed 3-block parity cancellation, without stalling on a finite dimension `d` or block-diagonal degeneracy.*

**Permanent `#104` 4-Pair Soundness Law & $M_3$ Regression Check:** Verified identically in both `forge14b` and standalone `verify_cycle14_primal.py`:
- `F_5(M_3) = F_5(M_3^-1) = F_dual(M_3^T) = F_dual(M_3^-T) = 0.826226280685 != 0.814704688417 = F_5(M_3^T)` (`VALID_PAIRS = {('M','q_dual'), ('M^-1','q_dual'), ('M^T','q5'), ('M^-T','q5')}`).

### 1.1 Exact Edmonds 3-Block Decompositions, `Z(M)` Anti-Closure, & Dual `11.76%` Island X-Ray (`14/14` Bosses)

Every boss below passed exact meet-in-the-middle edge-freeness on $\{-1,0,1\}^n$, exact Edmonds partition $H_{B_1}^{-1}[H_{B_2} \mid H_{B_3}] = [M^T \mid N^T]$ ($\mathrm{rk}(N^T) = m_3$), exact $|Z(M)| \ge 3^{m_3} - 1$ (`N^T(\{-1,0,1\}^{m_3}\setminus\{0\}) \subseteq Z(M)` verified raw without FFT for all $d \le 5$), exact `Cay(F_7^d, S_M)` identity (`err < 1e-10`), exact `P_V(t) == 7^d` (`err < 1e-10`), and exact `P_V'(A_2) == 0` (`rel_err < 1e-11`):

| Boss Name | `[n, k]_7` | `d` | `m_3` | `#EF53` | `|Z|/7^d` | `ClosPr` (`sup`) | `max_m3` | `m2^{1/d}` | `Isl_U%` (`|S|/U`) | `Odd3%` (`|Sum|/U`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF53_Baseline_d2_n5` | `[5, 3]` | 2 | 1 | 1 | `0.163265` (`8`) | `0` (`0.000`) | `1/2` | `0.7498` | `0.0%` (`--`) | `100.0%` (`1.0000`) |
| `EF53_BlockDiag_d4_n10` | `[10, 6]` | 4 | 2 | 2 | `0.299875` (`720`) | `4,736` (`0.814`) | `2/4` | `1.0956` | `0.0%` (`--`) | `66.9%` (`0.3377`) |
| `ShearCoupled_EF53_d4_n10_A` | `[10, 6]` | 4 | 2 | 1 | `0.224073` (`538`) | `819` (`0.452`) | `2/4` | `1.0146` | `13.9%` (`0.477`) | `70.9%` (`0.4186`) |
| `ShearCoupled_EF53_d4_n10_B` | `[10, 6]` | 4 | 2 | 1 | `0.222407` (`534`) | `854` (`0.486`) | `2/4` | `1.0171` | `30.0%` (`0.359`) | `69.9%` (`0.3990`) |
| **`CyclicIrredZeroEF53_d4_n10`** | **`[10, 6]`** | **4** | **2** | **`0`** | **`0.090796` (`218`)** | **`2` (`0.041`)** | **`2/4`** | **`0.9527`** | **`20.0%` (`0.186`)** | **`80.7%` (`0.6138`)** |
| `IrredCoupled_d3_n7` | `[7, 4]` | 3 | 1 | `0` | `0.099125` (`34`) | `0` (`0.000`) | `1/3` | `0.8275` | `8.4%` (`1.000`) | `75.6%` (`0.5114`) |
| `CyclicIrred_d3_n7` | `[7, 4]` | 3 | 1 | `0` | `0.139942` (`48`) | `0` (`0.000`) | `1/3` | `0.8558` | `22.6%` (`0.428`) | `69.7%` (`0.3944`) |
| **`IrredShear_d5_n12`** | **`[12, 7]`** | **5** | **2** | **`0`** | **`0.066044` (`1,110`)** | **`22` (`0.033`)** | **`2/5`** | **`0.9893`** | **`23.3%` (`0.305`)** | **`64.6%` (`0.2920`)** |
| `ShearCoupled_EF53_d6_n15` | `[15, 9]` | 6 | 3 | `--` | `0.253602` | `3.27e6` (MC) | `>=3/6` | `--` | `--` | `60.2%` (`0.2042`) |
| `IrredShear_d6_n14` | `[14, 8]` | 6 | 2 | `--` | `0.127073` | `2.05e5` (MC) | `>=2/6` | `--` | `--` | `56.8%` (`0.1362`) |
| `IrredShear_d7_n17` | `[17, 10]` | 7 | 3 | `--` | `(d > 6)` | `--` | `>=3/7` | `--` | `--` | `--` |
| `ShearCoupled_EF53_d8_n20` | `[20, 12]` | 8 | 4 | `--` | `(d > 6)` | `--` | `>=4/8` | `--` | `--` | `--` |
| `IrredShear_d8_n20` | `[20, 12]` | 8 | 4 | `--` | `(d > 6)` | `--` | `>=4/8` | `--` | `--` | `--` |
| `ShearCoupled_EF53_d10_n25` | `[25, 15]` | 10 | 5 | `--` | `(d > 6)` | `--` | `>=5/10` | `--` | `--` | `--` |

### 1.2 Adversarial Coupled `L_0(M) = 1` Sweep (`82` Matrices, `d = 3, 4, 5`) & Shear Collapse Scan

- **`d = 3` (`40/40` coupled `L_0(M)=1` matrices):** `|Z| in [0, 56]` (`max |Z|^{1/3}/7 = 0.5466`), **`40/40` have `0` additive closure pairs**, `max_m3 in {0 (7), 1 (33)}` (`max m_3/d = 0.3333 << 0.6062`).
- **`d = 4` (`30/30` coupled `L_0(M)=1` matrices):** `|Z| in [10, 392]` (`max |Z|^{1/4}/7 = 0.6357`), **`24/30` have `0` closure pairs** (including the largest-`|Z|` matrix with **`|Z| = 392`**, `sup = 0.0000`!), `6/30` hit `max_m3 = 2` (`max m_3/d = 0.5000 << 0.6062`, `0/30` hit `3`).
- **`d = 5` (`12/12` coupled `L_0(M)=1` matrices):** `|Z| in [160, 838]` (`max |Z|^{1/5}/7 = 0.5490`), `max_m3 in {1 (4), 2 (8)}` (**`0/12` hit `max_m3 = 3`**, `max m_3/d = 0.4000 << 0.6062`!).
- **16 Dense-Scrambled Shear-Coupled `[10, 6]_7` (`d = 4`, ALL rate `3.2141`, ALL `max_m3 = 2`):** Off-diagonal shear coupling collapses `|Z(M)|` from `720 -> [532, 560]` (`min |Z|/7^4 = 0.22157`) and `ClosPairs` from `4,736 -> [784, 1,047]`, proving small `|Z(M)|` or `m2^{1/d} < 1` (`0.9527` on `CyclicIrredZeroEF53_d4_n10`!) alone does NOT kill `m_3 = d/2`, while **ZERO** coupled matrices across all `96` tests exceed `m_3/d = 0.5000 < 0.606194`!

---

## 2. Hat 1 (`forge14a`): Option `14-A1/A2` Three-Temperature Keller Visibility & Non-Tautological `STABILITY.md` X-Ray

**Mandatory Asymptotic Litmus Test:** *If this succeeds, it moves the certified asymptotic corridor `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the unrestricted nonlinear track (`Option 14-A`) by measuring exact Three-Temperature Visibility $P_u(\frac{1}{2}, a_*, A_2)$ + nonnegative Keller-to-$Y_2$ conservation, multi-observer Helly-2 midpoint-pinned Keller slice overlaps, exact `CLARABEL` LMI $\Phi_{\mathrm{Lov}}$ correlated-conditioning in `STABILITY.md` under `#217`'s non-tautology guardrail, and $(\mathbb{R}/3.5\mathbb{Z})^3$ shifted-column geometry across 11 $C_7$ codes vs `G1-PT` (`C5^4_NonProd_PrefixTree`) and `TOLERANCE` controls.*

### 2.1 Part A & B: Exact Nonnegative `(A_2 -> 1/2)` Keller-to-$Y_2$ Conservation & Multi-Observer Overlap (`14` Codes)

For every physical $C_7$ code, $P_u(1/2) \le 1$ pointwise makes EVERY term of $T_1^{(1/2)} + T_2^{(1/2)} + T_3^{(1/2)} = d\big(D_{\mathrm{KL}}(p_2 \| 1/2) + \ln\frac{7}{2 M^{1/d}}\big)$ **strictly nonnegative** (`D_KL(p_2 || 1/2) = 0.21870731`, Keller deficit `ln(7/(2*TH7)) = 0.05350108`, verified `err < 1e-10` on all 11 $C_7$ codes!):

| Code Name | `m, d, M` | `max P(1/2)` | `Y_2` Crater Dev | `T_2^{(1/2)}/d` | `T_3^{(1/2)}/d` | `corr_{P_2}(T_3^{(1/2)}, |C_u|)` | `P(1/2)_pin` | `r_s1` | `r_s2` | `r_s3` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF_5_3_7_astar` | `7, 5, 343` | `1.0000` | `5.26e-14` | `0.0911` | `0.1936` | **`-0.7053`** | `0.6704` | `+0.224` | **`-0.238`** | `+0.126` |
| `euler_d4_108` | `7, 4, 108` | `1.0000` | `2.84e-14` | `0.0930` | `0.1585` | **`-0.3908`** | `0.7416` | `+0.520` | `+0.011` | `-0.141` |
| `AdvY2_QuietNL_d5_M325` | `7, 5, 325` | `1.0000` | `6.51e-14` | `0.1030` | `0.1907` | **`-0.5867`** | `0.6488` | `+0.446` | **`-0.048`** | `+0.052` |
| `AdvY2_QuietNL_d5_M305` | `7, 5, 305` | `1.0000` | `6.51e-14` | `0.1174` | `0.1872` | **`-0.4876`** | `0.6247` | `+0.496` | `-0.006` | `+0.057` |
| `AdvY2_MaxK10_Quiet_d5_M315` | `7, 5, 315` | `1.0000` | `6.48e-14` | `0.1079` | `0.1889` | **`-0.4703`** | `0.6507` | `+0.635` | `+0.247` | `+0.217` |
| `AdvQ2_MinW3s3_Quiet_d5_M320` | `7, 5, 320` | `1.0000` | `7.72e-14` | `0.1063` | `0.1898` | **`-0.5520`** | `0.6439` | `+0.470` | **`-0.052`** | `-0.024` |
| `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` | `7, 5, 320` | `1.0000` | `8.13e-14` | `0.1052` | `0.1899` | **`-0.5193`** | `0.6499` | `+0.577` | `+0.154` | `+0.158` |
| `Adv12A_MinPairSep_Quiet_d5_M320` | `7, 5, 320` | `1.0000` | `8.13e-14` | `0.1065` | `0.1899` | **`-0.5598`** | `0.6430` | `+0.463` | **`-0.035`** | `+0.051` |
| `Adv12A_MinDactChiral_Quiet_d5_M320` | `7, 5, 320` | `1.0000` | `7.32e-14` | `0.1064` | `0.1899` | **`-0.5521`** | `0.6439` | `+0.477` | `-0.023` | `+0.033` |
| `AdvY2_MinM10_d4_M96` | `7, 4, 96` | `1.0000` | `2.24e-14` | `0.1247` | `0.1580` | **`-0.2371`** | `0.6901` | `+0.544` | `+0.036` | `-0.004` |
| `AdvQ2_MinW3s3_d4_M96` | `7, 4, 96` | `1.0000` | `2.44e-14` | `0.1273` | `0.1377` | **`-0.1656`** | `0.6967` | `+0.534` | `+0.010` | `-0.052` |
| `C5^4_Product_I5x2` (`G1`) | `5, 4, 25` | `1.0000` | `--` | `--` | `--` | `--` | `0.6250` | `+0.370` | **`+0.370`** | `--` |
| `C5^4_NonProd_PrefixTree` (`G1-PT`) | `5, 4, 25` | `1.0000` | `--` | `--` | `--` | `--` | `0.6288` | `+0.308` | **`+0.208`** | `--` |
| **`TOLERANCE_NonIndep_d5_M400`** | **`7, 5, 400`** | **`2.9375`** | **`364.0`** | `0.0647` | `0.1799` | **`+0.2014` (!)** | **`1.0062`** | `+0.673` | `+0.174` | `-0.005` |

- **Adversarial Caveat for `14-A1`:** While `TOLERANCE` is annihilated across all 4 gates simultaneously, two quiet nonlinear $C_7$ codes (`AdvY2_MaxK10_Quiet_d5_M315`, `AdvQ1_MaxY2Y3sq_Quiet_d5_M320`) still exhibit positive step-2 Keller correlation (`r_s2 = +0.247, +0.154`), so raw `r_s2 < 0` is NOT universal — any `14-A1` obstruction MUST leverage the universal nonnegative `(A_2 -> 1/2)` budget + midpoint-pinned subcube geometry + negative `corr(T_3^{(1/2)}, |C_u|)`.

### 2.2 Part C: Exact `CLARABEL` LMI $\Phi_{\mathrm{Lov}}(p)$ Non-Tautology Test of `STABILITY.md` (`14-A2`)

Tested 6 channels (`Z_mem1_astar`, `Z_mem2_astar`, `Z_prefix_1`, `Z_prefix_2`, `Z_corr_Cu_bucket`, `Z_1bit_indep_split`) across 6 $C_7$ codes + BOTH $C_5^4$ Prefix Trees (`48` exact LMI channel evaluations, `0` warnings under `-W error`):
1. **`Thm F14-Stability-Channel-Seal` (`16/16` Memoryless Trials Verified):** EVERY memoryless channel (`Z_mem1_astar`, `Z_mem2_astar`) satisfies `rawRHS/d >= log TH_m` (`eta in [0.9383, 0.9778] < 1` on $C_7$; **EXACT `eta = 1.000000`** on BOTH $C_5^4$ Prefix Trees!).
2. **`#217` Finite-$d$ Tautology Trap Exposed:** On $d = 4$ (`euler_d4_108`, `AdvY2_MinM10_d4_M96`), conditioning on $2/4$ coordinates (`Z_prefix_2`) drops `rawRHS/d` to `1.1730 / 1.1574 < 1.1993` (`eta = 1.0277 / 1.0445`) ONLY because the 2D residual fiber has $\alpha(C_7^2) = 10 < \vartheta^2 = 11.007$. On **EVERY $d = 5$ code**, `Z_prefix_2` collapses to `eta in [0.6163, 0.6709] << 1` (`EF[5,3]_7` gives exact `log_7(TH7) = 0.6163` because dual distance $d^\perp = 4$ makes every 2-coord fiber 100% uniform on the remaining 3 coords!).
3. **Sharp $C_5$-vs-$C_7$ Dichotomy:** Across ALL 6 $C_7$ codes, `Z_corr_Cu_bucket` (`eta <= 0.8226`; exact `I(X; Z) = 0` on vertex-transitive `EF[5,3]_7`!) and `Z_1bit_indep_split` (`eta <= 0.2410`) NEVER beat `log TH7` (`0/24` non-degenerate beats) — **WHEREAS BOTH `C5^4_Product_I5x2` AND `C5^4_NonProd_PrefixTree` hit EXACT `eta = 1.000000` (`rawRHS/d == 0.80472 == log sqrt(5)`) on ALL 5 non-bucket channels (`Z_mem1`, `Z_mem2`, `Z_prefix_1`, `Z_prefix_2`, `Z_1bit_indep_split`)!**

### 2.3 Part D: Continuous-Torus $(\mathbb{R}/3.5\mathbb{Z})^3$ Shifted-Column Keller Packing Probe (`d = 3`)

- Discretized $(\mathbb{R}/3.5\mathbb{Z})^3$ at resolutions $k = 1$ ($G(7, 2)$, `best_M = 30`), $k = 2$ ($G(14, 4)$, `best_M = 28`, `93%` non-half-integer cubes), and $k = 3$ ($G(21, 6)$, `best_M = 28`, `100%` non-half-integer cubes): multi-start greedy + 1-out-2-in swap search finds **no packing beating discrete $\alpha(C_7^{\boxtimes 3}) = 33$** (`max_rate = 3.10723 << 3.25884`).

---

## 3. Standalone Zero-Shared-Code Verification & Artifact Inventory

All artifacts live cleanly inside `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/`:
- [forge14b_3block_anticlosure_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.py) $\to$ [forge14b_3block_anticlosure_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json) (`2.97s`, `14` bosses + `82` coupled `L_0=1` sweep + `16` shear collapse scan).
- [forge14a_option14a_keller_stability_xray.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14a_option14a_keller_stability_xray.py) $\to$ [forge14a_option14a_keller_stability_xray.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14a_option14a_keller_stability_xray.json) (`10.31s`, `14` codes Three-Temp/Keller + `48` exact LMI `STABILITY.md` evaluations + $(\mathbb{R}/3.5\mathbb{Z})^3$ probe).
- [verify_cycle14_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/verify_cycle14_primal.py) $\to$ [cycle14_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/cycle14_primal_summary.json) (**`4/4 ALL_PASS`**, `1.36s`, `-B -W error`, zero shared code: 50-digit `mpmath` constants + `#104` $M_3$ regression, raw non-FFT integer-hash verification of `forge14b` bosses & `euler_d4_108`, `TOLERANCE` 4-gate kill, `C5^4` non-product tree check, `16/16` memoryless `STABILITY` seal, spotless hygiene!).
- [CYCLE14_PRIMAL_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/CYCLE14_PRIMAL_REPORT.md) (this report).
