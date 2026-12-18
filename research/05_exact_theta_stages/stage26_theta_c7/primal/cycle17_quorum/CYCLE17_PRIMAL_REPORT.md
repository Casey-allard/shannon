# Stage 26 Cycle 17 Quorum — Primal Track Report (`primal-architect`)

**Author:** `primal-architect` (Adversarial Expert + Option `17-A` Min-Sumset/`F_{q_3}`/`GL_4` Boss Forge + Option `17-B2/B3` Tensor-Stable & `U-B2b` Red-Team)  
**Charter & Quorum Ratification:** [CYCLE17_QUORUM_BLACKBOARD.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE17_QUORUM_BLACKBOARD.md) (Unanimous 1-Round `5/5 YES`, Rev 41 at `3c5bd34`, synced through `#276`).  
**Verification Status:** **`4/4 ALL_PASS`** via standalone zero-shared-code [verify_cycle17_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/verify_cycle17_primal.py) (`-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`) $\to$ [cycle17_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/cycle17_primal_summary.json).  
**Zero-Drift & Hardware Hygiene:** `max_rate = 3.223710 <= 3.258840750759` (**`defensive_alert = FALSE`**), **`Vast.ai = NO-GO`**, ZERO banned drift sinks (`baseR5`/`H_7`/`G_15`/`5+5`/`[13,8]_7`/Lean edits), ZERO Phase-3 compute on `K17-1`, `K17-2`, or bare 1-point `U-B2b`, spotless directory (`0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`).

---

## 0. Executive Summary & Key Findings

1. **Hat 2 (`forge17b`, Option `17-A` — Minimum-Sumset Irreducible `d = 4, 5, 6` Bosses, `F_{q_3}(M)` Dichotomy, Regime III, & `GL_4(F_7)` Ceiling):**
   - Ran `875` dedicated SA evaluations strictly over bipartite-connected (non-block-diagonal!) `L_0(M) = 1` matrices in `d = 4, 5, 6` targeting BOTH minimum `|S_M|^{1/d}` (max `|Z|`) AND Regime III (max `rho_0 / (F_{q_3} - 1)`), audited alongside `EF53^{\oplus k}` and Cycle 14/15 records ([forge17b_minsumset_fq3_and_gl4_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17b_minsumset_fq3_and_gl4_bosses.py), [forge17b_minsumset_fq3_and_gl4_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17b_minsumset_fq3_and_gl4_bosses.json), `2.44s`).
   - **Irreducible Sumset Floor Holds Firm:** ZERO irreducible `d = 4..6` matrices approach block-diagonal `EF53^{\oplus k}`'s `|S_M|^{1/d} = 41^{1/2} = 6.4031` (`F_{q_3}^{1/d} = 1.2130`, `F_{q_3}(M_2) = 1.471270` matching `#275`!). Tightest irreducible matrices: `C17_Irred_MaxZ_d4` (`|Z| = 434`, `|S|^{1/4} = 6.6596`, `F_{q_3}^{1/4} = 1.1513`), `C17_Irred_MaxZ_d5` (`|Z| = 2,310`, `|S|^{1/5} = 6.7960`, `F_{q_3}^{1/5} = 1.1014`), and `EF53_Rank1Chain_d6` (`|Z| = 32,168`, `|S|^{1/6} = 6.6371`, `F_{q_3}^{1/6} = 1.1654`).
   - **`GL_4(F_7)` Block-Seal Target (`< 6.113225`) Holds by `-14.7%`:** Across all 5 `d = 4` bosses (replayed scratch in `verify_cycle17_primal.py`), peak exact $\vartheta'(G_M) = \mathbf{5.216755}$ (`1.511298^4`), with `C17_Irred_MaxZ_d4 = 4.8024` and `C17_Irred_RegimeIII_d4 = 5.1784` (`-15.3%` below `6.113225`).
   - **Regime III Forensic Audit:** Cauchy–Schwarz product `(|S_M|/7^d) * F_{q_3}(M)` stays tightly in **`[1.206, 1.866]`** across ALL 15 bosses; BOTH Regime-III SA adversaries (`d=4: rho_0=0.1466, beta=0.687`; `d=5: rho_0=0.0589, beta=0.577`) stay deep inside low-$\rho_0$ (`<< 0.7875`) + high Roth bias!
2. **Hat 1 (`forge17a`, Option `17-B2` & `17-B3` — Tensor-Stable Nonlinear X-Ray & 2-Line Subcube-Kraft `U-B2b` Seal):**
   - Audited **12 physical $C_7$ codes + 3 $C_5$ controls (`I_5`, `I_5^{\boxtimes 2}`, `C5^4_NonProd_PrefixTree`) + `TOL_Rand` & `TOL_Filt`** ([forge17a_option17b_tensor_stable_xray.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17a_option17b_tensor_stable_xray.py), [forge17a_option17b_tensor_stable_xray.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17a_option17b_tensor_stable_xray.json), `0.19s`).
   - **2-Line Constructive Seal of 1-Point Subcube-Kraft $P_x(1/2) \le 1$ + `U-B2b` (`#276`):** Greedy binary $\beta$-expansion of $1$ in base $t_1^{-1} = 2\cos(\pi/7)$ (`c_k in {0, 1}`, $c_1=c_2=1, c_3=0$) obeys **exact Subcube-Kraft $P_x(1/2) < 7/8 < 1$** while achieving **$0 < 1 - P_x(t_1) < t_1^n = 0.554958^n \to 0$** (verified to $n = 40$ in 50-digit `mpmath` in `verify_cycle17_primal.py`!), AND real `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` ALREADY hits exact unit-norm Liouville floor `|N| == 1` (`min|Y_Lov - 1| = 0.00206 == floor`). Proves 1-point Subcube-Kraft does NOT break Cycle 1's `U-B2b` slack!
   - **Exact `17-B2` Tensor-Invariant Separation:** Verified exact tensor invariance `I_5 == I_5^2` (`Phi_{q_3} = 1.02439`, `E(C) = 2.2361`, `Phi_Lov = 1.00000`), `C5^4_NonProd_PrefixTree` `Phi_Lov = 1.00000`, AND clean separation on $C_7$ (`EF53`: `Phi_{q_3} = 1.01387`, `E(C) = 2.1779`, `A_3AP = 0.9750 < 1`, `Phi_Lov = 1.00113`; quiet NL `d = 5`: `Phi_{q_3} = 1.0155..1.0199`, `A_3AP = 0.9750` vs `TOL_Rand`/`TOL_Filt` `E(C) = 1.037`, `A_3AP = 1.0000`, `Phi_Lov = 1.0171..1.0508`).

---

## 1. Hat 2 (`forge17b`): `d = 2, 4, 5, 6` Minimum-Sumset / `F_{q_3}(M)` / `GL_4` Table (`15` Bosses)

**Permanent `#104` $M_3$ Regression:** `F_5(M_3) = F_5(M_3^-1) = F_dual(M_3^T) = F_dual(M_3^-T) = 0.826226280685 != 0.814704688417 = F_5(M_3^T)` (`PASS`).

| Boss Name | `d` | Con | `|Z|` | `rho_0` | `|S|^{1/d}` | `F_{q_3}^{1/d}` | `(|S|/7^d)F_{q_3}` | `|2S|/|S|` | `beta(Z)` | `theta'(G_M)` (`d=4`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF53_Block_d2` | 2 | YES | `8` | `0.1633` | `6.4031` | `1.2130` | `1.231` | `1.195` | `0.901` | `--` |
| `EF53_BlockDiag_d4` | 4 | BLK | `720` | `0.2999` | `6.4031` | `1.2130` | `1.516` | `1.428` | `0.410` | `4.4517` |
| `C14_Crown_Irred_d4` | 4 | YES | `218` | `0.0908` | `6.8354` | `1.1020` | `1.341` | `1.100` | `0.749` | `4.4517` |
| `C15_SA_d4_REC` | 4 | YES | `160` | `0.0666` | `6.8803` | `1.0661` | `1.206` | `1.071` | `0.710` | **`5.2168`** |
| **`C17_Irred_MaxZ_d4`** | **4** | **YES** | **`434`** | `0.1808` | **`6.6596`** | `1.1513` | `1.439` | `1.221` | `0.721` | `4.8024` |
| **`C17_Irred_RegimeIII_d4`** | **4** | **YES** | **`352`** | `0.1466` | `6.7280` | `1.0979` | `1.240` | `1.172` | `0.687` | `5.1784` |
| `C15_d5_SkewCirc_REC` | 5 | YES | `650` | `0.0387` | `6.9450` | `1.0510` | `1.233` | `1.040` | `0.407` | `--` |
| `C14_IrredShear_d5_n12` | 5 | YES | `1,110` | `0.0660` | `6.9050` | `1.0875` | `1.421` | `1.071` | `0.751` | `--` |
| **`C17_Irred_MaxZ_d5`** | **5** | **YES** | **`2,310`** | `0.1374` | **`6.7960`** | `1.1014` | `1.398` | `1.159` | `0.682` | `--` |
| **`C17_Irred_RegimeIII_d5`** | **5** | **YES** | **`990`** | `0.0589` | `6.9155` | `1.0573` | `1.244` | `1.063` | `0.577` | `--` |
| `EF53_BlockDiag_d6` | 6 | BLK | `48,728` | `0.4142` | `6.4031` | `1.2130` | `1.866` | `1.707` | `0.249` | `--` |
| `EF53_Rank1Chain_d6` | 6 | YES | `32,168` | `0.2734` | `6.6371` | `1.1654` | `1.820` | `1.376` | `0.603` | `--` |
| `C14_ShearCoupled_d6` | 6 | YES | `29,836` | `0.2536` | `6.6669` | `1.1144` | `1.429` | `1.340` | `0.682` | `--` |
| `C15_d6_SkewCirc_REC` | 6 | YES | `12,376` | `0.1052` | `6.8715` | `1.0605` | `1.273` | `1.118` | `0.256` | `--` |
| `C17_Irred_MaxZ_d6` | 6 | YES | `2,306` | `0.0196` | `6.9769` | `1.0364` | `1.215` | `1.020` | `0.746` | `--` |

---

## 2. Hat 1 (`forge17a`): Option `17-B2/B3` Tensor-Stable & Liouville-Norm Table (`17` Codes)

| Code Name | `m, d, M` | `Phi_{q_3}` | `E(C)` | `A_3AP` | `Phi_Lov` | `KL/d` | `min|Y_Lov-1|` | `LiouvFlr` | `N_4^{1/d}` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7^3_opt33` | `7, 3, 33` | `1.03726` | `1.3535` | `0.9966` | `1.00999` | `0.00520` | `0.00836` | `0.00836` | `2.0000` |
| `euler_d4_108` | `7, 4, 108` | `1.02859` | `1.4623` | `0.9949` | `1.00655` | `0.00341` | `0.00836` | `0.00836` | `2.0000` |
| **`EF_5_3_7_astar`** | `7, 5, 343` | **`1.01387`** | **`2.1779`** | **`0.9750`** | `1.00113` | `0.00057` | `0.03179` | `0.00454` | `1.8882` |
| `AdvY2_QuietNL_d5_M325` | `7, 5, 325` | `1.01549` | `2.1779` | `0.9750` | `1.00410` | `0.00237` | `0.03179` | `0.00454` | `1.8882` |
| `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` | `7, 5, 320` | `1.01794` | `2.1617` | `0.9750` | `1.00669` | `0.00418` | **`0.00206`** | **`0.00206`** | `1.8882` |
| `AdvQ2_MinW3s3_d4_M96` | `7, 4, 96` | `1.03642` | `1.2028` | `0.9976` | `1.01460` | `0.00782` | `0.00464` | `0.00464` | `2.0000` |
| *(6 other quiet $C_7$ codes)* | `7, 4..5` | `1.0158..1.0302` | `1.407..2.178` | `0.9748..0.9959` | `1.0048..1.0144` | `0.0028..0.0080` | `0.0084..0.0318` | `0.0045..0.0084` | `1.888..2.000` |
| **`C5^2_I5_base`** | `5, 2, 5` | **`1.02439`** | **`2.2361`** | `0.9375` | **`1.00000`** | **`0.00000`** | `--` | `--` | `1.4142` |
| **`C5^4_Product_I5x2`** | `5, 4, 25` | **`1.02439`** | **`2.2361`** | `0.8789` | **`1.00000`** | **`0.00000`** | `--` | `--` | `1.4142` |
| **`C5^4_NonProd_PrefixTree`** | `5, 4, 25` | `1.01882` | `1.6922` | `0.9338` | **`1.00000`** | **`0.00000`** | `--` | `--` | `1.4142` |
| `TOL_Rand_d5_M400` | `7, 5, 400` | `1.03414` | `1.0373` | `1.0001` | `1.05077` | `0.02848` | `--` | `--` | `2.1315` |
| `TOL_Filt_d5_M400` | `7, 5, 400` | `1.01709` | `1.0376` | `0.9999` | `1.01714` | `0.00894` | `--` | `--` | `2.0589` |

---

## 3. Artifact Inventory & Spotless Hygiene

All Cycle 17 Primal artifacts live cleanly inside `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/`:
- [forge17b_minsumset_fq3_and_gl4_bosses.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17b_minsumset_fq3_and_gl4_bosses.py) $\to$ [forge17b_minsumset_fq3_and_gl4_bosses.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17b_minsumset_fq3_and_gl4_bosses.json) (`2.44s`, `15` bosses + `875` irreducible SA evals).
- [forge17a_option17b_tensor_stable_xray.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17a_option17b_tensor_stable_xray.py) $\to$ [forge17a_option17b_tensor_stable_xray.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/forge17a_option17b_tensor_stable_xray.json) (`0.19s`, `17` codes tensor-stable + Liouville X-ray).
- [verify_cycle17_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/verify_cycle17_primal.py) $\to$ [cycle17_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/cycle17_primal_summary.json) (**`4/4 ALL_PASS`**, `-B -W error`, zero shared code).
- [CYCLE17_PRIMAL_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum/CYCLE17_PRIMAL_REPORT.md) (this report).
