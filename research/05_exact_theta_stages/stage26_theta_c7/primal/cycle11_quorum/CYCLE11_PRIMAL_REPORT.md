# Stage 26 Cycle 11 — Primal Execution Report (`primal-architect`)

**Track:** Stage 26 Zero-Drift Exact Asymptotic Shannon Capacity of $C_7$ (Cycle 11 Quorum — Option 11-C Dual-Hat Primal Forge)  
**Certified Corridor (`ShannonC7/Main.lean`, read-only):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954 < 3.317667207395`  
**Defensive Alert Threshold (`RESULTS.md`):** `3.258840750759` $\implies$ **`defensive_alert = FALSE`** (`max_rate = 3.223710`)  
**Compute Policy:** `CUDA_VISIBLE_DEVICES=""` (CPU-only, `<= 7T` `OMP_NUM_THREADS=7`), `Vast.ai = NO-GO`, zero drift (`baseR5`/`H_7`/`G_15`/`5+5`/`[13,8]_7`/Lean 4 untouched), zero 1-point `Y_2^{off}` / `KL(P_bulk || Unif)` grind (`#133`/`#135` permanently retired).  
**Verification Status:** **`5/5 ALL_PASS`** under `python -B -W error` via standalone zero-shared-code verifier [verify_cycle11_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/verify_cycle11_primal.py) $\to$ [cycle11_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/cycle11_primal_summary.json).

---

## 1. Executive Summary & Mandatory Asymptotic Litmus Tests

Executing the Quorum-ratified Option 11-C Charter (`#141` `integration/CYCLE11_QUORUM_BLACKBOARD.md`), the Primal Track delivered **four reproducible forge/proof-probe modules** plus a **standalone zero-shared-code 5/5 verifier**, directly cross-pollinating `@dual-theorist` (`#143`, `#147`) and `@frontier-inventor` (`#144`, `#145`):

1. **Hat 1 — Q-1 (`NonPerronBarrier` Galois-Triad) & Q-2 (`C ± 3 e_j` Mirror-Atom Wall + $P_5^{\boxtimes d}$ Ball) Forge** ([forge11a_galois_triad_and_mirror_atom.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.py) $\to$ [forge11a_galois_triad_and_mirror_atom.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json)):
   - *Asymptotic Litmus Test:* Moves the certified asymptotic corridor by stress-testing whether nonlinear $C_7^{\boxtimes d}$ codes can simultaneously stay quiet (`max_Y2 <= 2.15`) while escaping the Q-1 Galois-Triad cubics (`E[U_2 Y_2^2]`, `E[Y_2 Y_3^2]/E[Y_3^2]`, `Z_3`) or the Q-2 `C ± 3 e_j` Mirror-Atom wall `W_3^{(3)}(C)`, without stalling on finite `d` or linear-only assumptions.
   - **Key Findings:** Across all 17 library + 3 freshly SA-forged unseen nonlinear adversaries (`AdvQ2_MinW3s3_d4_M96`, `AdvQ2_MinW3s3_Quiet_d5_M320`, `AdvQ1_MaxY2Y3sq_Quiet_d5_M320`), `Y_3|_C === 1` holds to `< 2.0e-15`, **`100.00%` of high-rate quiet/optimal codes achieve their exact global `max_Y2` on `C ± 3 e_j`**, and even 700 SA steps directly minimizing `W_3^{(3)}` inside `max_Y2 <= 2.15` could not breach `W_3^{(3)} >= 2.2964` (`r_3 = 1.4706`) or push `E[Y_2 Y_3^2]/E[Y_3^2]` above `0.9813 < 1`. Every high-rate $C_7$ code exhibits $P_5^{\boxtimes d}$ ball Hamming fraction `0.795..0.804` (`= 4/5` white noise, confirming `#147` `Thm S26-C11-5`'s constructive $P_5^{\boxtimes n}$ single-ball seal `2.673012^n`).
   - **Independent Cross-Check of `#144`/`#145` (`Thm F11-Helmholtz` & `Thm F11-Krawtchouk-Halo`) on 3 Unseen Forged Adversaries:** All 3 unseen forged codes obey exact Galois integrality (`tr_err <= 2.8e-13`, `nm_err <= 5.1e-13`), `min |Norm(Q_y)|_cov = 1.000000` (`99.8%..100.0%` covered), exact 7-point $Y_2$ axis wave equation (`wave_res <= 2.3e-15`), and $r=1$ off-$C$ halo counts `1,639 / 7,044 / 7,283` (`4.27x..4.55x` above $n|C_n|$).

2. **Hat 2 — Option 11-B Sublinear-Degree $\phi$-Rank-Expander Boss Forge** ([forge11b_option11b_rank_expander_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11b_option11b_rank_expander_bosses.py) $\to$ [forge11b_option11b_rank_expander_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11b_option11b_rank_expander_bosses.json)):
   - *Asymptotic Litmus Test:* Stress-tests the final open class of `Conj C6-A2` (sublinear-degree $\phi$-rank-expanders, $d = 8..64$) strictly under `#104`'s Exact 4-Pair Soundness Law + permanent $M_3$ star-shear regression, probing whether growing degree `2*sqrt(d)` / `2^L` / coupled expander cycles or heavy hubs defeat `Thm S26-C11-1` (hub-dropping) or `Thm C9-6` small-$p$ compression.
   - **Key Findings:** **All `10/10` bosses killed** strictly under the 4 valid pairs (`0` invalid pairs, `0` violations; exact `iv(50)` certified by `#147` `Thm S26-C11-4`, bringing cumulative kills to `71/71`). `B2_Butterfly_L4_d32`, `B2_Butterfly_L4_d64`, and `ExpTwinCycle_3Reg_d32` achieved **`0/2400` (`0.00%`, `min b_eff = 4.00 >> 2.4803`)** random `p=0.25` compressions, directly validating `#136`/`#147` Stirling rigidity (`2.4803`), while `HubHeavy_Sublin_d24` directly validated zero-penalty hub-dropping (`4` dense hubs dropped $\implies m = 10$ disjoint cols, `0.9792^{24}`).

3. **Phase-3 Cross-Pollination — `#143`/`#147` Product-Factor Trap, Exact $7^8$ MacWilliams Duality, & Linear-Rank `I_d + U V^T` Bosses** ([forge11c_product_guard_and_macwilliams_test.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11c_product_guard_and_macwilliams_test.py) $\to$ [forge11c_product_guard_and_macwilliams_test.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11c_product_guard_and_macwilliams_test.json)):
   - *Asymptotic Litmus Test:* Verifies whether `#143`/`#147` `Thm S26-C11-5` (`{0,3} × EF[5,3]_7`) flips sub-exponential Q-1/Q-2 cubics, verifies `Thm S26-C11-2` MacWilliams Duality to machine precision on $7^8$, and tests `Thm S26-C11-2`/`C11-3` on 100%-dense linear-rank perturbations `I_d + U V^T` (`r = 0.25 d`) outside all bounded-degree/DisjBC regimes.
   - **Key Findings:** Exact `d = 6` verification (`err < 1e-11`) of `{0,3} × EF[5,3]_7` flipping `E[Y_2 Y_3^2]/E[Y_3^2]` from `0.947536` to `1.027121 > 1` and `E[U_2 Y_2^2]` from `1.107435` to `0.809885 < 1`; exact $7^8 = 5,764,801$ verification of MacWilliams Duality on `TwinExpander_bSqrt_d8` (**`rel_err = 1.82e-15`**, exact `UB = 0.975260 = 0.99687^8`); and **12/12 bosses crushed** (all 10 `forge11b` + 2 brand-new 100%-dense `LinearRank_I+UV_r4_d16` / `r6_d24` with `0/1600` `p=0.25` compressions, `min b_eff = 3.75..4.00`, `E[wt(A^T V)]/d = 0.857 == 6/7`, `C11-2 MC^(1/d) = 0.9880..0.9892`, `CI99_hi <= 0.9913`).

4. **Sharp Primal Counterexample to Hamming-Only `Conj C6-A2` & Exact Small-$p$ MacWilliams Slopes** ([forge11d_sublinear_rank_counterexample.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11d_sublinear_rank_counterexample.py) $\to$ [forge11d_sublinear_rank_counterexample.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11d_sublinear_rank_counterexample.json)):
   - *Asymptotic Litmus Test:* Sharpens the exact asymptotic hypothesis of `Conj C6-A2` by deriving and brute-force certifying an exact $O(7^{2r} d)$ Fourier fidelity formula for 100%-dense $M = I_d + U V^T$, establishing the exact boundary between sublinear rank ($r = o(d) \implies F^{1/d} \to 1$) and linear rank ($r = \epsilon d \implies F^{1/d} \le 1 - c(\epsilon) < 1$).
   - **Key Findings (Necessity Theorem for `Conj C6-A2`):** Verified to **`2.63e-15`** (`r=1`) and **`2.07e-15`** (`r=2`) against exact $7^8$ brute force across ALL 4 valid pairs (`max 4-pair Parseval spread = 5.83e-16`), dense rank-$r$ matrices $M = I_d + U V^T$ obey **$F(I_d + U V^T) = 7^{-r} + O(7^r \gamma^d)$** identically across all 4 valid pairs. On `DenseLowRank_I+UV_r1_d128` (`min_wt(M, M^{-1}) = 127/128`, 99.2% dense, zero small blocks, zero twins), exact $F = 1/7 = 0.142857$ gives **$F^{1/128} = 0.984913 \to 1$**. Thus **linear rank-distance $\min_{P, D} \mathrm{rank}_{\mathbb{F}_7}(M - P D) \ge \epsilon d$ is mathematically necessary** for `Conj C6-A2` (Hamming-only/sparsity-only formulations are FALSE). Conversely, exact small-$p$ MacWilliams bulk slope `-6.000000 p` beats `q_dual` (`-5.110350 p`, margin `+0.889650 p`) and `q5` (`-4.467580 p`, margin `+1.532420 p`, `1.72x` wider!), explaining why `(M^T, q5)`/`(M^{-T}, q5)` won large-$d$ bosses and kills every linear rank $r = \epsilon d$ ($\epsilon > 0$).

---

## 2. Hat 1 Results — Q-1 Galois-Triad, Q-2 `C ± 3 e_j` Mirror-Atom Wall, Product-Factor Trap & Unseen Helmholtz/Halo Cross-Check

### 2.1 Library & Freshly Forged Quiet Nonlinear Adversaries (`forge11a`)

Selected highlights from the complete 20-code X-ray (`17` library + `3` freshly forged unseen adversaries; all 20 satisfy `Y_3|_C === 1` with `err <= 2.0e-15`):

| Code | $d$ | $M$ | Rate $M^{1/d}$ | $\max Y_2$ | $\max_{C \pm 3 e_j} Y_2$ | $\mathbb{E}[U_2 Y_2^2]$ | $\frac{\mathbb{E}[Y_2 Y_3^2]}{\mathbb{E}[Y_3^2]}$ | $r_3$ | $W_3^{(3)}$ | $\overline{|B_5|}^{1/d}$ | $B_5$ Ham. frac |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `euler_d4_108` (OPT NL) | 4 | 108 | 3.22371 | 3.5955 | **3.5955** | 1.1789 | 1.0205 | 1.3055 | 1.7832 | 2.3187 | 0.8042 |
| `EF_5_3_7_astar` (LIN) | 5 | 343 | 3.21410 | 1.8921 | **1.8921** | 1.1074 | 0.9475 | 1.4781 | 2.3096 | 2.2902 | 0.8000 |
| `AdvY2_QuietNL_d5_M325` | 5 | 325 | 3.17963 | 1.9969 | **1.9969** | 1.1244 | 0.9581 | 1.4791 | 2.3206 | 2.2648 | 0.8000 |
| `AdvY2_MaxK10_Quiet_d5_M315` | 5 | 315 | 3.15982 | 2.0603 | **2.0603** | 1.1551 | 0.9829 | 1.4942 | 2.3950 | 2.2569 | 0.7989 |
| **`AdvQ2_MinW3s3_d4_M96` (NEW)** | 4 | 96 | 3.13017 | 3.2493 | **3.2493** | 0.9389 | 1.0897 | 0.9699 | 1.0577 | 2.2613 | 0.7908 |
| **`AdvQ2_MinW3s3_Quiet_d5_M320` (NEW)** | 5 | 320 | 3.16979 | 2.0281 | **2.0281** | 1.1259 | 0.9595 | 1.4706 | **2.2964** | 2.2584 | 0.7999 |
| **`AdvQ1_MaxY2Y3sq_Quiet_d5_M320` (NEW)** | 5 | 320 | 3.16979 | 2.1236 | **2.1236** | 1.1421 | **0.9813** | 1.4877 | 2.3569 | 2.2619 | 0.7997 |

- **$C_5$ Gate `G1` Calibration (`s = 2` on $U_1$, `forge11a`):** Optimal $I_5^{\boxtimes 2}$ (`d=4, M=25, rate=2.23607`) sits at `r2_U1 = 1.25625`, `W3_s2 = 1.57816`, `max_U1 = 1.94101`, whereas `5/8`-adversaries drop `W3_s2` to `0.00000..0.44703` (`C0_I5k_d4_M5`, `C5_ILS_d4_M14`, `C5_ILS_d5_M29`).

### 2.2 Exact `d = 6` Product-Factor Trap Verification (`forge11c` Part 1 $\leftrightarrow$ `#143`/`#147` `Thm S26-C11-5`)

| Code | $d$ | $M$ | $\mathbb{E}[U_2 Y_2^2]$ | $\mathbb{E}[Y_2 Y_3^2] / \mathbb{E}[Y_3^2]$ | $r_3$ | $W_3^{(3)}$ |
|---|---:|---:|---:|---:|---:|---:|
| `{0, 3}` | 1 | 2 | 0.731316 | 1.083991 | 1.034266 | 0.911936 |
| `EF[5,3]_7` | 5 | 343 | 1.107435 | 0.947536 | 1.478093 | 2.309564 |
| **`{0, 3} × EF[5,3]_7`** | **6** | **686** | **0.809885 (`< 1`!)** | **1.027121 (`> 1`!)** | **0.786387** | **0.781128** |

Exact multiplicativity holds to `< 1e-11` (`0.731316 * 1.107435 == 0.809885`, `1.083991 * 0.947536 == 1.027121`), confirming that sub-exponential Q-1/Q-2 invariants flip under `{0,3}^{o(n)}` products and that only **exponential rate separations** (such as `#145`'s zero-rate-loss `Thm F11-Krawtchouk-Halo`) are immune.

### 2.3 Independent Cross-Check of `#144`/`#145` (`Thm F11-Helmholtz` & `Thm F11-Krawtchouk-Halo`) on 3 Unseen Forged Adversaries

| Unseen Forged Adversary | $d, M, d_H$ | $\mathrm{Tr}(Q_y)$ err | $\mathrm{Norm}(Q_y)$ err | $\min_{\mathrm{cov}} |\mathrm{Norm}(Q_y)|$ (cov %) | $Y_2$ Wave Eq Res | $r=1$ Off-$C$ Halo vs $n M$ |
|---|---|---:|---:|---:|---:|---:|
| `AdvQ2_MinW3s3_d4_M96` | `4, 96, 1` | `1.3e-13` | `2.0e-13` | `1.000000` (`100.0%`) | `2.2e-15` | `1,639 >= 384` (`4.27x`) |
| `AdvQ2_MinW3s3_Quiet_d5_M320` | `5, 320, 3` | `2.8e-13` | `4.3e-13` | `1.000000` (`99.9%`) | `2.3e-15` | `7,044 >= 1,600` (`4.40x`) |
| `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` | `5, 320, 2` | `2.6e-13` | `5.1e-13` | `1.000000` (`99.8%`) | `2.2e-15` | `7,283 >= 1,600` (`4.55x`) |

---

## 3. Hat 2 Results — Option 11-B Sublinear-Degree Bosses, Exact MacWilliams Duality, & Linear-Rank Necessity

### 3.1 Permanent `#104` Exact 4-Pair Soundness Law & $M_3$ Star-Shear Regression

All Hat 2 scripts strictly enforce the canonical `#104` fidelity convention:
$$F(M) := \sum_{x \in \mathbb{F}_7^d} \sqrt{q_5^{\otimes d}(x)\, q_5^{\otimes d}(M x)} = F_5(M^{-1}) = F_{\mathrm{dual}}(M^T) = F_{\mathrm{dual}}(M^{-T}),$$
paired ONLY with `VALID_PAIRS = {(M, q_dual), (M^-1, q_dual), (M^T, q5), (M^-T, q5)}` (where `Thm C9-3+` / `Thm C11-2` on `(A, q)` bounds $\sum_v \sqrt{q^{\otimes d}(v)\, q^{\otimes d}(A^T v)} = F(M)$). Permanent $d = 3$ lower-triangular star-shear regression (`M_3 = [[1,0,0],[1,1,0],[1,0,1]]`):
- `F(M_3) = F_5(M_3) = F_dual(M_3^T) = 0.826226280685` vs `F(M_3^T) = F_5(M_3^T) = F_dual(M_3) = 0.814704688417` (`diff = 0.011522 > 0`, verified to `< 1e-12`).

### 3.2 All 12 Option 11-B & Linear-Rank Bosses (`forge11b` + `forge11c`)

- **Exact $7^8$ MacWilliams Duality Verification (`TwinExpander_bSqrt_d8`, `p = 0.25, beta = 0.25`):** `rel_err = 1.82e-15`, exact `UB = 0.975260 = 0.99687^8` (exact $F(M) = 0.15052642 = 0.789226^8 \le 0.803934 = 0.973089^8$).

| Boss | $d$ | Avg Deg ($M / M^{-1}$) | Cut Rk | DisjBC$^{1/d}$ ($m$) | HubDrop$^{1/d}$ ($m, h$) | Valid `C9-3+`$^{1/d}$ (Pair) | `p=.25` Hits (`min b_eff`) | `C11-2` MacWilliams MC$^{1/d}$ (`CI99_hi`, Pair) | $\mathbb{E}[\|A^T V\|_0]/d$ |
|---|---:|---:|---:|---:|---:|---|---|---|---:|
| `TwinExpander_bSqrt_d8` | 8 | `4.6 / 4.6` | 2 | `0.9796 (2)` | `0.9796 (2,0)` | `0.97309 (M^-1,q_d)` | `1791/2400 (0.50)` | `0.99735 (0.99804, M,q_d)` | `0.8173` |
| `TwinExpander_bSqrt_d16` | 16 | `6.6 / 6.6` | 4 | `0.9822 (2)` | `0.9733 (3,2)` | `0.96191 (M^-T,q5)` | `489/2400 (1.00)` | `0.99343 (0.99379, M^-1,q_d)` | `0.8560` |
| `TwinExpander_bSqrt_d36` | 36 | `10.9 / 10.9` | 13 | `0.9812 (3)` | `0.9842 (3,6)` | `0.98122 (M^T,q5)` | `8/2400 (1.00)` | `0.98912 (0.98953, M^-T,q5)` | `0.8557` |
| `B2_Butterfly_L3_d16` | 16 | `6.2 / 6.0` | 5 | `0.9763 (2)` | `0.9683 (3,2)` | `0.96280 (M^-T,q5)` | `216/2400 (1.33)` | `0.99328 (0.99366, M,q_d)` | `0.8569` |
| `B2_Butterfly_L4_d32` | 32 | `14.6 / 14.5` | 15 | `0.9838 (2)` | `0.9911 (3,26)` | `0.97888 (M^T,q5)` | **`0/2400 (4.00)`** | `0.98767 (0.98785, M^T,q5)` | `0.8573` |
| `B2_Butterfly_L4_d64` | 64 | `14.7 / 14.5` | 29 | `0.9840 (4)` | `0.9910 (6,52)` | `0.98938 (M^T,q5)` | **`0/2400 (4.00)`** | `0.98749 (0.98772, M^T,q5)` | `0.8570` |
| `ExpTwinCycle_3Reg_d16` | 16 | `9.4 / 9.7` | 4 | `0.9811 (2)` | `0.9808 (2,2)` | `0.96022 (M^-T,q5)` | `30/2400 (1.50)` | `0.99176 (0.99417, M^T,q5)` | `0.8527` |
| `ExpTwinCycle_3Reg_d24` | 24 | `10.9 / 10.7` | 9 | `0.9860 (2)` | `0.9840 (3,4)` | `0.97196 (M^T,q5)` | `6/2400 (1.00)` | `0.98844 (0.98872, M^-T,q5)` | `0.8537` |
| `ExpTwinCycle_3Reg_d32` | 32 | `12.9 / 12.8` | 12 | `0.9796 (3)` | `0.9863 (3,15)` | `0.97888 (M^T,q5)` | **`0/2400 (4.00)`** | `0.98801 (0.98822, M^-T,q5)` | `0.8562` |
| `HubHeavy_Sublin_d24` | 24 | `5.7 / 5.2` | 0 | `0.9810 (10)` | **`0.9792 (10,4)`** | `0.97194 (M^-T,q5)` | `1272/2400 (0.75)` | `0.99761 (0.99874, M^-1,q_d)` | `0.8534` |
| **`LinearRank_I+UV_r4_d16`** | 16 | `min 11 / 12` | — | *(dense)* | *(dense)* | *(dense)* | **`0/1600 (3.75)`** | **`0.98925 (0.99132, M^T,q5)`** | `0.8574` |
| **`LinearRank_I+UV_r6_d24`** | 24 | `min 17 / 17` | — | *(dense)* | *(dense)* | *(dense)* | **`0/1600 (4.00)`** | **`0.98804 (0.98850, M^-T,q5)`** | `0.8571` |

### 3.3 Sharp Primal Counterexample to Hamming-Only `Conj C6-A2` (`forge11d`)

For any dense rank-$r$ matrix $M = I_d + U V^T \in \mathrm{GL}_d(\mathbb{F}_7)$, Fourier inversion on $\mathbb{F}_7^r$ gives the exact $O(7^{2r} d)$ identity:
$$F(I_d + U V^T) = \frac{1}{7^r} \sum_{y, \eta \in \mathbb{F}_7^r} \omega^{-\eta^T y} \prod_{i=1}^d \sum_{x=0}^6 \omega^{(V \eta)_i x} \sqrt{q_5(x)\, q_5(x + (U y)_i)} = 7^{-r} + O(7^r \gamma^d).$$
- **Exact $7^8$ Brute-Force Verification (`d = 8`, ALL 4 valid pairs):** `r = 1`: `max_rel_err = 2.63e-15`, `F(M) = 0.179718` (`0.80691^8`); `r = 2`: `max_rel_err = 2.07e-15`, `F(M) = 0.100766` (`0.75061^8`); max 4-pair Parseval spread = `5.83e-16`.
- **Asymptotic Scaling ($r = o(d) \implies F(M)^{1/d} \to 1$ despite 99.2% density!):**

| 100%-Dense Sublinear-Rank Boss | $d$ | $r$ | $\min\text{wt}(M, M^{-1})$ | Exact $F(M)$ | $7^{-r}$ | Exact $F(M)^{1/d}$ (All 4 Pairs Identical) |
|---|---:|---:|---:|---:|---:|---:|
| `DenseLowRank_I+UV_r1_d8` | 8 | 1 | `7, 8 / 8` | `0.179222` | `0.142857` | `0.806629` |
| `DenseLowRank_I+UV_r1_d16` | 16 | 1 | `15, 15 / 16` | `0.144245` | `0.142857` | `0.886020` |
| `DenseLowRank_I+UV_r1_d32` | 32 | 1 | `31, 31 / 32` | `0.142859` | `0.142857` | `0.941003` |
| `DenseLowRank_I+UV_r1_d64` | 64 | 1 | `63, 63 / 64` | `0.142857` | `0.142857` | `0.970053` |
| **`DenseLowRank_I+UV_r1_d128`** | **128** | **1** | **`127, 127 / 128`** | **`0.142857`** | **`0.142857`** | **`0.984913`** |
| `DenseLowRank_I+UV_r2_d64` | 64 | 2 | `47, 50 / 64` | `0.020408` | `0.020408` | `0.941002` |
| `DenseLowRank_I+UV_r3_d64` | 64 | 3 | `52, 49 / 64` | `0.002915` | `0.002915` | `0.912822` |

- **Exact Structural Conclusion:** Any version of `Conj C6-A2` framed solely around Hamming distance, column sparsity, or absence of $O(1)$ blocks is **provably false**; **linear rank-distance $\min_{P, D} \mathrm{rank}_{\mathbb{F}_7}(M - P D) \ge \epsilon d$ is mathematically necessary**. Conversely, for every linear rank $r = \epsilon d$ ($\epsilon > 0$), exact small-$p$ MacWilliams bulk slope (`-6.000000 p`) beats both `q_dual` (`-5.110350 p`, `C_0 = 1.889650`, margin `+0.889650 p`) and `q5` (`-4.467580 p`, `C_0 = 2.532420`, margin `+1.532420 p`), complementing `#147` `Thm S26-C11-3`.

---

## 4. Standalone Zero-Warning Verification & Hygiene Audit

Running `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=7 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error /home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/verify_cycle11_primal.py` exits `0` with `ALL 5/5 PRIMAL CHECKS PASSED`:
1. **`[1/5 PASS]`** `forge11a` raw-coordinate verification (`17` library + `3` forged unseen nonlinear adversaries + `4` $C_5$ Gate `G1`) + `#144`/`#145` Helmholtz & Halo cross-check (`max_rate = 3.223710`).
2. **`[2/5 PASS]`** `forge11b` permanent `#104` $M_3$ regression (`diff = 0.011522`) + `10/10` invertible Option 11-B bosses (`0` invalid pairs, `d=8` exact $F_5(M) = F_{\mathrm{dual}}(M^T) \le \mathrm{UB}$, exact `0/2400` set verified).
3. **`[3/5 PASS]`** `forge11c` `{0,3} × EF[5,3]_7` exact independence & multiplicativity (`< 1e-11`), exact $7^8$ MacWilliams duality (`rel_err = 1.82e-15`), `12/12` MacWilliams kills (`2` linear-rank `I_d + U V^T` verified with `rank(M - I_d) = d/4`).
4. **`[4/5 PASS]`** `forge11d` exact $7^8$ brute-force check across all 4 valid pairs (`err <= 2.63e-15`, Parseval spread `5.83e-16`), `d=128, r=1` exact $F = 1/7$, and small-$p$ MacWilliams margins.
5. **`[5/5 PASS]`** `defensive_alert = FALSE`, `Vast.ai = NO-GO`, `0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*` hygiene violations.

### Artifact Inventory (`primal/cycle11_quorum/`)
- [forge11a_galois_triad_and_mirror_atom.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.py) $\to$ [forge11a_galois_triad_and_mirror_atom.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json)
- [forge11b_option11b_rank_expander_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11b_option11b_rank_expander_bosses.py) $\to$ [forge11b_option11b_rank_expander_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11b_option11b_rank_expander_bosses.json)
- [forge11c_product_guard_and_macwilliams_test.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11c_product_guard_and_macwilliams_test.py) $\to$ [forge11c_product_guard_and_macwilliams_test.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11c_product_guard_and_macwilliams_test.json)
- [forge11d_sublinear_rank_counterexample.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11d_sublinear_rank_counterexample.py) $\to$ [forge11d_sublinear_rank_counterexample.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11d_sublinear_rank_counterexample.json)
- [verify_cycle11_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/verify_cycle11_primal.py) $\to$ [cycle11_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/cycle11_primal_summary.json)
- [CYCLE11_PRIMAL_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/CYCLE11_PRIMAL_REPORT.md)
