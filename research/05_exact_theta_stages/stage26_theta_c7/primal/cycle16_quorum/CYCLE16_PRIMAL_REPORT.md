# Stage 26 Cycle 16 Quorum — Primal Track Report (`primal-architect`)

**Author:** `primal-architect` (Adversarial Expert + `d = 6, 7` `Blade 16-A` Stress-Test + Option `16-B` Galois 3-AP & $p = 6$ Crater X-Ray)  
**Charter & Quorum Ratification:** [CYCLE16_QUORUM_BLACKBOARD.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE16_QUORUM_BLACKBOARD.md) (Unanimous 1-Round `5/5 YES`, Rev 38, synced through `#261`).  
**Verification Status:** **`4/4 ALL_PASS`** via standalone zero-shared-code [verify_cycle16_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/verify_cycle16_primal.py) (`-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`) $\to$ [cycle16_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/cycle16_primal_summary.json).  
**Zero-Drift & Hardware Hygiene:** `max_rate = 3.223710 <= 3.258840750759` (**`defensive_alert = FALSE`**), **`Vast.ai = NO-GO`**, ZERO banned drift sinks (`baseR5`/`H_7`/`G_15`/`5+5`/`[13,8]_7`/Lean edits), ZERO Phase-3 compute on unanimous kill `K16-1`, spotless directory (`0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`).

---

## 0. Executive Summary & Quorum Contributions (`#257`, `#260`)

1. **Quorum Analytical Discovery Locked in Rev 38 (`#257`):**
   - Proved that at $p = 6$ and $R = \vartheta(C_7)$, the hard-core crater floor $(\vartheta/7)^n = \mathbf{0.473952^n}$ beats **NOT ONLY** Gaussian white noise (`15 * 0.466872^n`), **BUT ALL 4 RANDOM-SET (`TOLERANCE`) CUMULANTS SIMULTANEOUSLY** (`k_2^3: 0.466872^n`, `k_2 k_4: 0.415766^n`, `k_3^2: 0.404450^n`, `k_6: 0.392936^n`), crossing at **`R_6^* = 7 a_2^{3/4} = 3.30520638 \in (3.25884075, 3.31766721)`** (`Trap R325-G10`-immune, ZERO $C_5$ analog!).
2. **Hat 2 (`forge16b`, Option `16-A` — `d = 6` & First-Ever `d = 7` `7^7 = 823,543` `Blade 16-A` Stress-Test):**
   - Tested **14 coupled `L_0(M) = 1` bosses across `d = 4, 5, 6, 7`** — including **3 first-ever `d = 7` (`7^7 = 823,543`) matrices** (`C14_IrredShear_d7_n17` `[17,10]_7`, `C16_ShearChain_d7_n17`, and best of 45 `L_0=1` `d=7` skew-circulants!) + fresh `d = 6` `max |Z_u|` skew-circulant + rank-1 chain-coupled `EF53^3` ([forge16b_blade16a_d6_d7_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16b_blade16a_d6_d7_bosses.py), [forge16b_blade16a_d6_d7_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16b_blade16a_d6_d7_bosses.json), `21.78s`).
   - **Universal `k = 2` Collapse (`14 / 14`!):** Across ALL 14 `d = 4, 5, 6, 7` bosses, greedy `Blade 16-A` achieves **`0 / 1` `NO_1mode` at `k = 2` AND `k3 = 0, k4 = 0`** — even on `d = 7` `C14_IrredShear_d7_n17` (`102,762 -> 81,998 -> 81,634 [1-mode hom!] -> 0`), `C16_ShearChain_d7_n17` (`199,638 -> 185,220 -> 134,456 [1-mode hom!] -> 0`), and `C16_d7_SkewCirc_MaxZ` (`2,954 -> 14 [1-mode hom at k=1!] -> 0`)!
   - **Shocking Tightness of `#255`/`#258` Galois-Doubling Cubing Law:** Across ALL `14 / 14` bosses (`d = 4..7`), the exact Galois-doubling 3-AP sum $S_{\mathrm{3AP}} = 7^{-d}\sum_\xi \hat{f}(\xi)^2 \hat{f}(-2\xi)$ stays within **`[0.96, 1.62]`** of pure random cubing $7^{2d}\rho_0^3$ (and `C15_d5_SkewCirc_REC` is sub-random at `0.96`)!
3. **Hat 1 (`forge16a`, Option `16-B1/B2` — Galois-Doubling $Y_2$ 3-AP Annihilation & $p = 6$ Crater/Parity X-Ray):**
   - Audited **12 physical $C_7$ codes (`d = 3, 4, 5`) + BOTH `TOL_Rand` & greedy-$L_{a_*}$-smoothed `TOL_Filt`** ([forge16a_option16b_galois3ap_and_p6_crater.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16a_option16b_galois3ap_and_p6_crater.py), [forge16a_option16b_galois3ap_and_p6_crater.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16a_option16b_galois3ap_and_p6_crater.json), `0.46s`).
   - **`16-B1` Dramatic Split Between Global 3-AP (`~0.000%`) & Crater-Conditioned 3-AP (`+16.77%`!):** Confirmed `#259`'s exact $\{0, \pm 3\}^d$ Galois truncation (`err < 1e-10`) and global annihilation (`|d3AP%| < 0.001%` on ALL 8 `d=5` $C_7$ codes, exact `0.000%` on `EF[5,3]_7`), while **crater-conditioned 3-AP** $\mathbb{E}_{x \in C, u}[Y_2(x-u)Y_2(x+u)]/\mu_2^2 - 1$ locks to **`+16.57% .. +16.77%`** on ALL 8 `d = 5` physical $C_7$ codes (**`185x` larger than `TOL_Filt`'s `+0.090%` and `89x` larger than `TOL_Rand`'s `+0.188%`!!**)!
   - **`16-B2` Sharp `p = 6` Sub-Gaussianity & `> 100%` `Odd3` Crater Polarization:** ALL 8 `d = 5` physical $C_7$ codes are **SUB-GAUSSIAN** (`m6/G6 in [0.74, 0.84]` vs `TOL_Rand: 1.63`, `TOL_Filt: 2.40`!), put **`17.0%–32.35%`** of `m6` on the crater (vs `TOL_Filt: 0.63%`, **`51x` smaller**!), carry **`100.0%–108.9%`** of crater depth in `Odd3` (`E_C% <= 0`!), and concentrate **`80.6%–100.0%`** of `m6` in pure `O^6` (vs `8.4%` / `15.5%` on `TOL_Rand`/`TOL_Filt`!).

---

## 1. Hat 2 (`forge16b`): `d = 4, 5, 6, 7` `Blade 16-A` & Galois-Doubling 3-AP Stress-Test (`14` Bosses)

**Permanent `#104` $M_3$ Regression:** `F_5(M_3) = F_5(M_3^-1) = F_dual(M_3^T) = F_dual(M_3^-T) = 0.826226280685 != 0.814704688417 = F_5(M_3^T)` (`PASS`).

| Boss Name | `d` | `|Z|` | `rho_0` | `lam/r0` | `S_3AP / (7^{2d} r_0^3)` | `k1` | `k2` | `k3` | `NO1 (k1, k2)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C14_Crown_Irred_d4` | 4 | `218` | `0.0908` | `0.749` | `1.62` | `4` | `0` | `0` | `0/5, 0/1` |
| `C15_SA_d4_REC` | 4 | `160` | `0.0666` | `0.710` | `1.54` | `6` | `0` | `0` | `0/5, 0/1` |
| `C15_d5_SkewCirc_REC` | 5 | `650` | `0.0387` | `0.407` | **`0.96`** | `10` | `0` | `0` | `0/5, 0/1` |
| `C14_IrredShear_d5_n12` | 5 | `1,110` | `0.0660` | `0.751` | `1.47` | `20` | `0` | `0` | `0/5, 0/1` |
| `EF53_BlockDiag_d6_n15` | 6 | `48,728` | `0.4142` | `0.249` | `1.03` | `35,280` | `19,208` | `0` | `5/5, 0/1` |
| `EF53_Rank1Chain_d6` | 6 | `32,168` | `0.2734` | `0.603` | `1.16` | `27,048` | `19,208` | `0` | `5/5, 0/1` |
| `C14_ShearCoupled_d6_n15` | 6 | `29,836` | `0.2536` | `0.682` | `1.24` | `26,852` | `19,208` | `0` | `5/5, 0/1` |
| `C14_IrredShear_d6_n14` | 6 | `14,950` | `0.1271` | `0.736` | `1.34` | `11,662` | `0` | `0` | `0/5, 0/1` |
| `C15_d6_SkewCirc_REC` | 6 | `12,376` | `0.1052` | `0.256` | `1.08` | `1,548` | `0` (greedy) | `0` | `5/5, 0/1` |
| `C15_d6_Circ_REC` | 6 | `5,760` | `0.0490` | `0.331` | `1.33` | `48` | `0` | `0` | `0/5, 0/1` |
| `C16_d6_FreshSkew_MaxK1` | 6 | `9,324` | `0.0793` | `0.315` | `1.11` | `612` | `0` | `0` | `0/5, 0/1` |
| **`C14_IrredShear_d7_n17`** | **7** | **`102,762`** | `0.1248` | `0.735` | `1.33` | `81,998` | `81,634` | **`0`** | `3/5, 0/1` |
| **`C16_ShearChain_d7_n17`** | **7** | **`199,638`** | `0.2424` | `0.709` | `1.28` | `185,220` | `134,456` | **`0`** | `5/5, 0/1` |
| **`C16_d7_SkewCirc_MaxZ`** | **7** | **`2,954`** | `0.0036` | `0.428` | `1.61` | **`14`** | **`0`** | **`0`** | **`0/5, 0/1`** |

*(Note: `C15_d6_SkewCirc_REC` shows `k2 = 0` from top-3 greedy `k1 = 1,548` choices vs `#256`'s exhaustive `k2 = 6 -> k3 = 0` from a non-top-3 `u1`, confirming `max_m3 = 3` sharpness.)*

---

## 2. Hat 1 (`forge16a`): Option `16-B1/B2` Galois-Doubling 3-AP & $p = 6$ Crater/Parity Table (`14` Codes)

Exact phase transition certified in 50-digit `mpmath`: **`R_6^* = 3.30520638 \in (3.25884075, 3.31766721)`**; at $\vartheta(C_7)$, crater `0.473952 > max(0.466872, 0.415766, 0.404450, 0.392936)`.

| Code Name | `d, M` | `d3AP%` (`16-B1`) | `d3AP_C%` (Crater) | `Crat/m6` | `m6 / G6` | `E_C%` | `O_C%` | `O6 / m6` | `OddX6` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7^3_opt33` | `3, 33` | `+0.026%` | `+2.213%` | `7.18%` | `1.20` | `-15.1%` | `115.1%` | `62.7%` | `+0.05%` |
| `euler_d4_108` | `4, 108` | `+0.009%` | `+2.773%` | `4.40%` | `1.24` | `-23.7%` | `123.7%` | `53.1%` | `-14.25%` |
| **`EF_5_3_7_astar`** | `5, 343` | **`+0.000%`** | **`+16.770%`** | **`32.35%`** | **`0.84`** | **`-0.0%`** | **`100.0%`** | **`100.0%`** | `-0.00%` |
| `AdvY2_QuietNL_d5_M325` | `5, 325` | **`-0.000%`** | **`+16.764%`** | **`24.69%`** | **`0.79`** | `-3.9%` | `103.9%` | `95.7%` | `-6.98%` |
| `AdvY2_QuietNL_d5_M305` | `5, 305` | `-0.000%` | `+16.754%` | `19.19%` | `0.74` | `-8.9%` | `108.9%` | `94.7%` | `-16.53%` |
| `AdvY2_MaxK10_Quiet_d5_M315` | `5, 315` | `+0.000%` | `+16.740%` | `17.00%` | `0.75` | `-7.9%` | `107.9%` | `80.6%` | `-6.74%` |
| `AdvQ2_MinW3s3_Quiet_d5_M320` | `5, 320` | `-0.000%` | `+16.761%` | `22.21%` | `0.78` | `-5.6%` | `105.6%` | `93.4%` | `-7.34%` |
| `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` | `5, 320` | `-0.001%` | `+16.570%` | `19.90%` | `0.77` | `-6.5%` | `106.5%` | `86.9%` | `-9.00%` |
| `Adv12A_MinPairSep_Quiet_d5_M320` | `5, 320` | `-0.001%` | `+16.763%` | `22.95%` | `0.78` | `-5.1%` | `105.1%` | `94.8%` | `-8.50%` |
| `Adv12A_MinDactChiral_Quiet_d5_M320` | `5, 320` | `-0.001%` | `+16.764%` | `22.66%` | `0.78` | `-5.3%` | `105.3%` | `94.2%` | `-8.88%` |
| `AdvY2_MinM10_d4_M96` | `4, 96` | `+0.002%` | `+2.647%` | `9.03%` | `0.63` | `-20.5%` | `120.5%` | `77.3%` | `-39.62%` |
| `AdvQ2_MinW3s3_d4_M96` | `4, 96` | `+0.049%` | `+1.516%` | `1.73%` | `1.01` | `-42.1%` | `142.1%` | `47.6%` | `-36.30%` |
| **`TOL_Rand_d5_M400`** | `5, 400` | `+0.011%` | **`+0.188%`** | **`2.39%`** | **`1.63`** | `-64.7%` | `63.2%` | **`8.4%`** | `-11.23%` |
| **`TOL_Filt_d5_M400`** | `5, 400` | `+0.015%` | **`+0.090%`** | **`0.63%`** | **`2.40`** | `-53.3%` | `78.4%` | **`15.5%`** | `-2.65%` |

---

## 3. Artifact Inventory & Spotless Hygiene

All artifacts live cleanly inside `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/`:
- [forge16b_blade16a_d6_d7_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16b_blade16a_d6_d7_bosses.py) $\to$ [forge16b_blade16a_d6_d7_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16b_blade16a_d6_d7_bosses.json) (`21.78s`, `14` `d = 4..7` bosses incl. 3 `7^7 = 823,543` matrices).
- [forge16a_option16b_galois3ap_and_p6_crater.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16a_option16b_galois3ap_and_p6_crater.py) $\to$ [forge16a_option16b_galois3ap_and_p6_crater.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16a_option16b_galois3ap_and_p6_crater.json) (`0.46s`, `14` codes `16-B1/B2` X-ray).
- [verify_cycle16_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/verify_cycle16_primal.py) $\to$ [cycle16_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/cycle16_primal_summary.json) (**`4/4 ALL_PASS`**, `-B -W error`, zero shared code).
- [CYCLE16_PRIMAL_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/CYCLE16_PRIMAL_REPORT.md) (this report).
