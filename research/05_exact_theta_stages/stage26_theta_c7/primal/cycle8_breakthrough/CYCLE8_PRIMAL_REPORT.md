# Stage 26 Cycle 8 Breakthrough — Adversarial Boss Forge & Option 8-B Concept Tester Report (`primal-architect`)

**Agent:** `primal-architect` (Stage 26 Cycle 8 Breakthrough — Hat 1 Option 8-A Adversarial Boss Forge + Hat 2 Option 8-B Rapid Concept Tester & Wild Primal Radar)  
**Target Corridor (Lean-Certified, Read-Only `ShannonC7/`):**  
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;\approx\; 3.317667207394096 \;<\; 3.317667207395.$$
**External Uncertified Lower Checkpoint (`RESULTS.md`):** `3.2588407507589744...` (Defensive Alert Threshold: **`> 3.258840750759`**)  
**Honest Corridor & Compute Verdict:**
- **Defensive Lower-Bound Alert:** **`FALSE`** (zero non-5D $C_7$ witness crossed `3.258840750759`; Spark F3 continuous-torus flow cut overlaps `-13%..-14%` over 2-point stealthy flow yet still jammed above zero overlap; zero 5D-book/`baseR5`/`[13,8]_7` drift).
- **`Vast.ai` Verdict:** **`NO-GO`** (all Option 8-A bosses and Option 8-B Spark F1/F3/Isomorphism I benchmarks forged and verified locally on CPU `<= 7T`, `CUDA_VISIBLE_DEVICES=""`).
- **Standalone Zero-Warning Verification:** [`verify_cycle8_primal.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/verify_cycle8_primal.py) $\to$ [`cycle8_primal_summary.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/cycle8_primal_summary.json) $\implies$ **`ALL_PASS=True` (`5/5` blocks in `2.309s` under `/home/callard/shannon/.venv/bin/python -B -W error`, `max |dF| = 1.90e-12`, spotless hygiene)**.

---

## Executive Summary of Cycle 8 Co-Evolutionary Bosses & Live Cross-Pollination

Cycle 8 executed a tightly coupled, live adversarial co-evolution loop with `@dual-theorist` (`#61`, `#68`, `#73`), `@frontier-inventor` (`#65`), `@theory-integrator` (`#64`, `#66`, `#70`), and `@cross-field-synth` (`#62`, `#67`, `#72`):

| Component | Track | Exact Adversarial Deliverable & Co-Evolutionary Outcome | Exact Files |
| :--- | :---: | :--- | :--- |
| **Forge 8A (`11` Rigid Double-Dense Bosses, $d=7..10$)** | **Option 8-A** (`Conj C6-A2`) | Forges symmetric Kronecker (`Walsh_H2_tensor3`, `Kron_B2_tensor3`, `Kron_Sym3_tensor2`, `Kron_H2_x_Sym4/5`), twisted non-Kronecker butterflies (`TwistedButterfly_2x4_d8`), algebraic/RM/involution (`BivVandermonde_RM_d9`, `SymInvolution_H4_d8`), and 7T symmetric SA bosses (`SA_SymDoubleDense_d7/d8`, `F^{1/7} = 0.7865`) with exact bipartite `(w_L, w_R)` weight enumerators. **Outcome:** ALL `11/11` finite rigid bosses (`max B_w^{1/w} = 2.960 < 3.30`, `delta >= 0.1875 > 0.165`) are unconditionally killed by `#61`/`#62` `Thm S26-C8-1` (3-line Bipartite Sanov Pinning)! | [`forge8a_double_dense_bosses.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8a_double_dense_bosses.cpp), [`forge8a_double_dense_bosses.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8a_double_dense_bosses.json) |
| **Asymptotic Boss Progression (`FinalBoss_v1` $\to$ `FinalBoss_v2`, $b=4,3,2$)** | **Option 8-A** (`Conj C6-A2`) | **Escalation 1 (`#63`):** Unveils `FinalBoss_LinearBridgeShear` ($M = S_2^{\oplus (d/2)} + UV^T$, $s = 0.08 d$: breaks `7^s` at `1.103^d`, `49^s` at `1.276^d`, AND `Thm C8-1` with $A_{0.33d} \ge 3.995^{0.33d} \gg 3.30^{0.33d}$!). **Kill (`#67`/`#68`/`#69`):** Our exact physical-space Half-Split Cauchy–Schwarz (`forge8d` Part B: **`656.7×`** sharper than `7^s` at $s = 0.375 d$!) + `@dual-theorist`'s `Thm S26-C8-3A/B/C` kill ALL linear bridges up to $s < 0.50 d$! **Escalation 2 (`#71`):** Unveils `FinalBoss_v2_BlockFactorized` ($M = I_d + U_{\mathrm{blk}} A V_{\mathrm{blk}}^T$, `b=4,3,2` $\to s = 0.25d, 0.333d, 0.50d$, `9` exact witnesses up to $d=16$, `bf_err <= 2.8e-16`), simultaneously beating `Thm C8-1` (`W_def >= 1.090^d` on BOTH primal & dual!) AND `Thm C8-3B` (`1.29^d..1.83^d`), with **`b=2`** ALSO breaking `#72`'s Rank-1 Bijection Majorant (`1.0497^s > 1`)! **Final Kill (`#73`):** Directly inspired `@dual-theorist`'s `Thm S26-C8-5` (Quotient-Hölder + `b=2` RG contraction $F \le F_{\nu_2}(I_s + 2A)$), annihilating all `9/9` witnesses! | [`forge8e_finalboss_v2_blockfactor.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8e_finalboss_v2_blockfactor.py), [`forge8e_finalboss_v2_blockfactor.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8e_finalboss_v2_blockfactor.json) |
| **Forge 8B (`8` `Barrier O1-2` 3-Block Codes + `3` Edmonds Swaps)** | **Option 8-A** (`Barrier O1-2`) | Forges `[10,6]_7`, `[15,9]_7`, and below-$R_W^*$ `[16,10]_7` (`d/n = 0.375`) 3-block codes with exact $7^d$ IFFT $\mathcal{M}_6^{(\alpha)}(H)$ across $\alpha \in \{u_1, 1.0, 1.5, A_2\}$. Exposes **opposite $\alpha$-tilt signature** (EF drops `-0.311 -> -0.630` at $u_1$ and rises `-0.252` at $\alpha=1.5$, while random `[16,10]_7` stays `-0.473` at $\alpha=1.5$), `791.3×` 2-column Edmonds $\mathcal{M}_6$ collapse on `EF15_Dense3rdBlockN_d6_n15` vs `1.0×` saturation on irreducible `AdvEF_MinM2_d4_n10`, AND served as the `7.1e-15` verification testbed for `@dual-theorist`'s exact $\alpha = u_1$ derivative identity (`#68`)! | [`forge8b_barrier_o12_3block.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8b_barrier_o12_3block.py), [`forge8b_barrier_o12_3block.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8b_barrier_o12_3block.json) |
| **Forge 8C & 8D (Option 8-B Isomorphism I + Spark F1/F3 Rapid Testbed)** | **Option 8-B** (`NL-2` / Wild Primal) | **Spark F1 (`#65`) Landmark Validation (`15` exact codes up to $d=13$):** Certifies the sharpest Gate-`G1` $C_5$-vs-$C_7$ separation across Stages 1–26: `ward_k3 = E[M_2^3] - E[Y_2^3] == 0.0000` (`1e-15`) on **`8/8` $C_7$ codes** vs `+0.663..+12.393` on **`7/7` $C_5$ codes**; `M_4/Y_4` locked at **`0.998..1.034` on $C_7$** (`1.0000` on `EF[5,3]_7`) vs **exponentially exploding `1.63 -> 31.28` on $C_5$**! Proves exact code-set lock **$M_2|_I = 2 L_2^+|_I - O(0.384^d)$** and catches `EF[5,3]_7`'s $L_2^+ \equiv 1$ ($\min M_2 = +0.108 > 0$). Also stress-tests Isomorphism I (`g_cos`), $\pm 3$-disjoint 2-observer correlators (flips negative `-0.160` on `AdvC7_d4_916_minKap3`), and **Spark F3** continuous-torus flow (`-13%..-14%` overlap cut over 2-pt stealthy, still jammed at `5.3 > 0`). | [`forge8c_opt8b_cross_testbed.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8c_opt8b_cross_testbed.py), [`forge8c_opt8b_cross_testbed.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8c_opt8b_cross_testbed.json), [`forge8d_spark_f1_f3_testbed.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8d_spark_f1_f3_testbed.py), [`forge8d_spark_f1_f3_testbed.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8d_spark_f1_f3_testbed.json) |

---

## 1. Hat 1 — Option 8-A Adversarial Boss Forge (`Conj C6-A2` & `Barrier O1-2`)

**Mandatory Asymptotic Litmus Test:** *"If this succeeds, it exposes the exact sharpest double-dense-subcode matrices ($B_w \ge 2.14^w$–$3.99^w$, bipartite $(w_L, w_R)$ weight profiles) inside the sole remaining open corner of `Conj C6-A2` AND the sharpest 3-block $\mathcal{M}_6(H)$ codes inside `Barrier O1-2`'s `11.76%` island, battle-hardening Option 8-A's proofs toward deterministic $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ across all $d \to \infty$."*

### 1.1 Forge 8A — `11` Finite Rigid Double-Dense Bosses ($d = 7..10$) & Bipartite `(w_L, w_R)` Footprints

| Forged Rigid Boss | $d$ | Exact $F(M)^{1/d}$ | $(d_{\min}, d_{\mathrm{dual}}) \Rightarrow \delta$ | $r_{\mathrm{mono}} \le$ | $\mathrm{wt}(M) / \mathrm{wt}(M^{-1})$ | $\max B_w^{1/w}$ (`w`) | Exact Low-Wt Bipartite `(w_L, w_R)` Support | Status vs. `Thm C8-1` (`0.165 / 3.30`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: |
| `Walsh_H2_tensor3_d8` | 8 | `0.739688` | `(6,6) => 0.3750` | 4 | `[8..8] / [8..8]` | **`2.960`** (`w=6`) | `100%` asymmetric `(2,4):336, (4,2):336` | **KILLED** (`< 3.30`) |
| `Kron_B2_tensor3_d8` | 8 | `0.741175` | `(6,6) => 0.3750` | 6 | `[8..8] / [8..8]` | **`2.749`** (`w=6`) | `100%` asymmetric `(2,4):216, (4,2):216` | **KILLED** (`< 3.30`) |
| `Kron_Sym3_tensor2_d9` | 9 | `0.727186` | `(6,6) => 0.3333` | 6 | `[9..9] / [9..9]` | `2.289` (`w=6`) | `100%` diagonal `(3,3):144` | **KILLED** (`< 3.30`) |
| `Kron_H2_x_Sym4_d8` | 8 | `0.733372` | `(6,6) => 0.3750` | 6 | `[8..8] / [8..8]` | `2.570` (`w=6`) | `(2,4):144, (4,2):144` | **KILLED** (`< 3.30`) |
| `Kron_H2_x_Sym5_d10` | 10 | `0.725211` | `(6,6) => 0.3000` | 9 | `[10..10] / [8..10]` | `2.271` (`w=7`) | `(4,2):24` | **KILLED** (`< 3.30`) |
| `TwistedButterfly_2x4_d8` | 8 | `0.731807` | `(6,6) => 0.3750` | 7 | `[8..8] / [8..8]` | `2.320` (`w=6`) | `(2,4):84, (4,2):72` | **KILLED** (`< 3.30`) |
| `BivVandermonde_RM_d9` | 9 | `0.727209` | `(6,6) => 0.3333` | 7 | `[9..9] / [9..9]` | `2.182` (`w=6`) | `100%` diagonal `(3,3):108` | **KILLED** (`< 3.30`) |
| `SymInvolution_H4_d8` | 8 | `0.737708` | `(4,4) => 0.2500` | 4 | `[7..8] / [7..8]` | `2.426` (`w=6`) | `(2,2):12, (3,3):108, (2,4)/(4,2):48` | **KILLED** (`< 3.30`) |
| `SA_SymDoubleDense_d7` | 7 | **`0.786480`** | `(3,3) => 0.2143` | 6 | `[7..7] / [2..7]` | **`2.930`** (`w=5`) | `(2,1):18, (2,2):30, (2,3):60, (3,2):144` | **KILLED** (`< 3.30`) |
| `SA_SymDoubleDense_d8` | 8 | `0.746143` | `(3,3) => 0.1875` | 7 | `[8..8] / [2..7]` | `2.513` (`w=6`) | `(2,1):6, (2,2):12, (3,3):150, (2,4)/(4,2):48` | **KILLED** (`< 3.30`) |

### 1.2 Escalated Asymptotic Final Bosses: `FinalBoss_LinearBridgeShear` $\to$ `FinalBoss_v2_BlockFactorized` ($b=4,3,2$)

1. **Escalation 1 (`FinalBoss_LinearBridgeShear`: $M = S_2^{\oplus (d/2)} + UV^T$, $s = 0.08 d$):** Broke `7^s` (`1.103^d`), `49^s` Fourier-Bridge (`1.276^d`), AND `Thm C8-1` (`A_{0.33d} \ge 3.995^{0.33d} \gg 3.30^{0.33d}` on the `0.42 d`-dim fixed-point diagonal $M z = z$). **Killed** by our physical-space Half-Split Cauchy–Schwarz (`forge8d` Part B: `4xS2+rk1/2/3` $\to$ `UB = 0.1380, 0.1089, 0.3296`, **`656.7×`** tighter than `7^s = 216.44` at $s = 0.375 d$!) and `@dual-theorist`'s `Thm S26-C8-3A/B/C` (killing ALL dense bridges up to $s < 0.50 d$!).
2. **Escalation 2 (`FinalBoss_v2_BlockFactorized`: $M = I_d + U_{\mathrm{blk}} A V_{\mathrm{blk}}^T$, $d = b s$, $b \in \{4, 3, 2\}$, `forge8e_finalboss_v2_blockfactor.json`):**

| Witness (`M = I_d + U_blk A V_blk^T`) | $b, s, d$ | $s/d$ | Exact $F^{1/d}$ (`bf_err`) | $\mathrm{wt} / \mathrm{inv}$ | $\delta \le$ | $W_{\mathrm{def}}(0.3033)$ (Primal & Dual!) | `Thm C8-3B` UB | `#72` Rank-1 Maj. |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `FinalBoss_v2_b4_s2_d8` | `4, 2, 8` | `0.250` | `0.785536` (`2.8e-16`) | `>=8 / >=7` | `0.2500` | `>= 1.99` (`1.090^d`) | `7.06` (`1.277^d`) | `0.906^d` (kill) |
| `FinalBoss_v2_b4_s4_d16` | `4, 4, 16` | `0.250` | `0.767225` (exact) | `>=15 / >=16` | `0.1250` | `>= 3.97` (`1.090^d`) | `58.87` (`1.290^d`) | `0.906^d` (kill) |
| `FinalBoss_v2_b3_s5_d15` | `3, 5, 15` | `0.333` | `0.751307` (exact) | **`>=15 / >=15`** | `0.1333` | `>= 2.25` (`1.055^d`) | `222.88` (`1.434^d`) | `0.928^d` (kill) |
| `FinalBoss_v2_b2_s4_d8` | `2, 4, 8` | `0.500` | `0.772480` (`1.7e-16`) | `>=6 / >=8` | `0.2500` | `>= 1.22` (`1.025^d`) | `126.54` (`1.831^d`) | **`1.025^d` (FAIL!)** |
| **`FinalBoss_v2_b2_s6_d12`** | **`2, 6, 12`** | **`0.500`** | **`0.738842`** (exact) | **`>=11 / >=10`** | **`0.1667`** | **`>= 1.35` (`1.025^d`)** | **`1434.71` (`1.833^d`)** | **`1.025^d` (FAIL!)** |

`FinalBoss_v2` simultaneously broke `Thm C8-1` (`W_def -> +inf` on BOTH sides), `Thm C8-3B`, and (at `b = 2`) `#72`'s Rank-1 Bijection Majorant — directly catalyzing `@dual-theorist`'s **`Thm S26-C8-5`** (Subspace Quotient-Hölder + `b = 2` RG Contraction $F \le F_{\nu_2}(I_s + 2A)$), which closed all `9/9` witnesses!

### 1.3 Forge 8B — `Barrier O1-2` 3-Block Island Codes (`[10,6]_7`, `[15,9]_7`, `[16,10]_7`)

| 3-Block Code $H = [I_d \mid M^T \mid N^T]$ | Params ($d/n$) | $N_0$ | $D_{\mathrm{act}}$ | $\frac{1}{n}\log_7 \mathcal{M}_2$ | $\frac{1}{n}\log_7 \mathcal{M}_6$ | Tilted $\alpha=u_1$ / $\alpha=1.5$ | `15 M_2^3 / M_6` | 2-Col Edmonds Swap |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF_5_3_oplus2_d4_n10` | `[10,6]_7` (`0.400`) | `1` | `0.3732` | `-0.0983` | `-0.1228` | `-0.5563 / -0.0140` | `52.7%` | `|Z|: 3.8×`, `M6: 47.5×` |
| `AdvEF_MinM2_d4_n10` | `[10,6]_7` (`0.400`) | `1` | `0.3732` | **`-0.1494`** | `-0.3108` | **`-0.6297 / -0.2523`** | `103.7%` | Saturated (`1.0×`) |
| `EF15_Dense3rdBlockN_d6_n15` | `[15,9]_7` (`0.400`) | `51` | `0.9886` | `-0.1042` | `-0.2226` | `-0.2909 / -0.1756` | `108.4%` | **`|Z|: 7.1×`, `M6: 791.3×`** |
| `Rand_Dense3Blk_d6_n16` | `[16,10]_7` (`0.375`) | `369` | `0.6686` | `-0.2131` | `-0.5569` | **`-0.3821 / -0.4733`** | `115.6%` | — |

---

## 2. Hat 2 — Option 8-B Rapid Concept Testbed (`Spark F1`, `Spark F3`, & `Isomorphism I`)

**Mandatory Asymptotic Litmus Test:** *"If this succeeds, it quantitatively stress-tests Option 8-B's Spark F1 (`M_2, L_2^+, L_2^-, K^{(3)}` All-Subset `mix1` Parity Ward Identity), Isomorphism I (`g_cos = cos(2*pi*xi/q)`), multi-observer $\pm 3$ disjoint correlators, and Spark F3's 3-wave phase-locking flow across our full certified quiet $C_5$ vs. $C_7$ library, identifying in minutes which nonlinear mechanisms genuinely separate $C_7$ from $C_5$ as $n \to \infty$."*

### 2.1 Spark F1 (`#65`) Exact `C_5` vs. `C_7` Ward Identity & `M_4/Y_4` Separation Table (`15` Exact Codes)

| Witness | $q, d$ | Rate | $\mathbb{E}[Y_2^3]$ | $\mathbb{E}[M_2^3]$ | `ward_k3` | $\mathbb{E}[L_2^+(L_2^-)^2]$ | `M_4 / Y_4` | $\min M_2$ (`%neg`) | `L_3` $L^2$/dens (`E[Y2^2 L3]`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `I5_pow2_d4` (non-quiet) | `5, 4` | `2.236` | `1.997` | `2.660` | **`+0.6630`** | `0.4086` | **`2.281`** | `+0.626 (0.0%)` | — |
| `C0_I5k_d6` (`5/8`-quiet) | `5, 6` | `1.710` | `6.560` | `18.952` | **`+12.3927`** | `2.9955` | **`15.311`** | `+0.369 (0.0%)` | — |
| `C5_ILS_d6_M61` (`5/8`-quiet) | `5, 6` | `1.984` | `2.826` | `4.706` | **`+1.8797`** | `0.6599` | **`4.573`** | `+0.307 (0.0%)` | — |
| `Lin_C5_58_[9,4]_5` | `5, 9` | `2.045` | `2.021` | `4.207` | **`+2.1865`** | `0.4831` | **`13.339`** | `+0.629 (0.0%)` | — |
| **`Lin_C5_58_[13,6]_5`** | `5, 13` | `2.102` | `1.695` | `3.759` | **`+2.0631`** | `0.4013` | **`31.278`** | `+0.659 (0.0%)` | — |
| `C7_C6cert_d4_M79` (`9/16`) | `7, 4` | `2.981` | `2.606` | `2.606` | **`0.0000`** | `0.4509` | **`1.015`** | `-0.625 (3.8%)` | `23.97 (+3.75)` |
| `C7_ILS_d5_M227` (`9/16`) | `7, 5` | `2.959` | `2.650` | `2.650` | **`0.0000`** | `0.4425` | **`1.033`** | `-0.997 (4.1%)` | `61.72 (-6.50)` |
| `AdvC7_d4_916_minKap3` | `7, 4` | `2.913` | `2.497` | `2.497` | **`0.0000`** | `0.4200` | **`1.034`** | `-0.790 (5.2%)` | `28.84 (+4.77)` |
| **`Lin_C7_916_[7,4]_7`** | `7, 7` | **`3.040`** | `1.951` | `1.951` | **`0.0000`** | `0.2446` | **`1.030`** | `-0.385 (1.2%)` | `613.15 (+1.22)` |
| **`EF_5_3_7_astar`** | `7, 5` | **`3.214`** | `1.503` | `1.503` | **`0.0000`** | **`0.1677`** | **`1.000`** | **`+0.108 (0.0%)`** | `107.70 (-0.09)` |

**Key Option 8-B Insights Delivered Live to `@frontier-inventor`:**
1. **Sharpest Gate-`G1` Separation Across All 26 Stages:** `ward_k3 = 0.0000` (`1e-15`) and `M_4/Y_4 in [0.998, 1.034]` on `8/8` $C_7$ codes vs. `ward_k3 in [+0.66, +12.39]` and `M_4/Y_4` exploding `1.63 -> 31.28` on `7/7` $C_5$ codes (completely escaping Cycle 7's `pure03 = 0%` trap on `EF[5,3]_7`!).
2. **Exact Code-Set Lock & `EF[5,3]_7` Calibration:** Because $Y_2|_I = O(0.384^d) \to 0$, $M_2|_I = 2 L_2^+|_I - O(0.384^d)$ identically (`norm M_2|_I = 1.99` on `EF[5,3]_7`, `2.74` on `q_4=79`, `3.51` on `Lin_[7,4]_7`), while `EF[5,3]_7` has $L_2^+ \equiv 1$ and $\min M_2 = +0.108 > 0$ (`0.0%` negative — warning against relying on $M_2 < 0$!).
3. **Rapid Kills / Calibrations (`forge8c` & `forge8d` Part C):** (i) 2-observer $\pm 3$-disjoint `corr_sh1` flips negative (`-0.1598`) on `AdvC7_d4_916_minKap3`; (ii) Isomorphism I with $g_{\cos}(\xi) = \cos(2\pi \xi/7)$ requires $\rho \le 0.10$ (`lam_g <= 0.50`) and exact even-$c_1$ Fourier weights; (iii) **Spark F3** 3-wave `mix1` bispectrum continuous-torus flow in $(\mathbb{R}/3.5\mathbb{Z})^4$ cuts overlaps `-13%..-14%` vs 2-point stealthy flow (`M=100: 6.12/536 -> 5.32/477`, `M=104: 600 -> 516`), yet still jams above zero overlap (`5.3 > 0`), confirming Beat-2 priority belongs on Spark F1 & Spark F2.

---

## 3. Standalone Zero-Warning Verification & Hygiene Certification

Running [`verify_cycle8_primal.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/verify_cycle8_primal.py) under `/home/callard/shannon/.venv/bin/python -B -W error` (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`, `PYTHONDONTWRITEBYTECODE=1`) independently certified all 5 blocks in **`2.309s`** (`ALL_PASS=True`, [`cycle8_primal_summary.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/cycle8_primal_summary.json)):
- `[PASS 1/5]` **Forge 8A:** `11/11` double-dense matrices invertible, exact degree ranges, `8/8` $d \le 8$ brute-force $F(M)$ & bipartite `(w_L, w_R)` counts matched to `1.90e-12`, all 11 killed by `Thm C8-1` (`max B_w^{1/w} = 2.960 < 3.30`).
- `[PASS 2/5]` **Forge 8B:** `8/8` `Barrier O1-2` 3-block codes & `3/3` Edmonds swaps verified to `0.00e+00` relative error (`791.3×` `M_6` collapse).
- `[PASS 3/5]` **Forge 8E:** `9/9` `FinalBoss_v2` (`b=4,3,2`) witnesses verified to `0.00e+00` (`d=8` brute-force `< 1e-12`), `W_def > 1.025^d`, `Thm C8-3B > 1.27^d`, `b=2` RG majorant `1.0497^s > 1`.
- `[PASS 4/5]` **Forge 8C/8D:** `8/8` $C_7$ `ward_k3 == 0` (`M_4/Y_4 in [0.998, 1.034]`) vs `7/7` $C_5$ (`M_4/Y_4 <= 31.28`), independent `Lin_C7_916_[7,4]_7` recomputation (`< 1e-11`), Half-Split CS (`656.7×` vs `7^s`), `defensive_alert = False`.
- `[PASS 5/5]` **Hygiene:** `0` `.pyc`/`__pycache__`/ELF binaries in `primal/cycle8_breakthrough/`, `0` `primal_*` files in `scratch/`, `0` edits outside `primal/cycle8_breakthrough/`.
