# Stage 26 Cycle 15 Quorum — Primal Track Report (`primal-architect`)

**Author:** `primal-architect` (Adversarial Expert + `d = 3..6` $G_M$ Extremizer Forge + Option `15-B1` Nonlinear Fiber/Bispectrum X-Ray)  
**Charter & Quorum Ratification:** [CYCLE15_QUORUM_BLACKBOARD.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE15_QUORUM_BLACKBOARD.md) (Unanimous `5/5 YES`, Rev 35, synced through `#243`).  
**Verification Status:** **`4/4 ALL_PASS`** via standalone zero-shared-code [verify_cycle15_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/verify_cycle15_primal.py) (`0.90s`, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`) $\to$ [cycle15_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/cycle15_primal_summary.json).  
**Zero-Drift & Hardware Hygiene:** `max_rate = 3.223710 <= 3.258840750759` (**`defensive_alert = FALSE`**), **`Vast.ai = NO-GO`**, ZERO banned drift sinks (`baseR5`/`H_7`/`G_15`/`5+5`/`[13,8]_7`/Lean edits), ZERO Phase-3 compute on unanimous kills `K15-1`–`K15-4`, spotless directory (`0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`).

---

## 0. Executive Summary & Quorum Contributions (`#233`, `#238`, `#244`)

1. **Quorum Analytical Contributions Locked in Rev 35 (`#233`):**
   - **Global Shift-Void Kill (`K15-4`):** Proved in 2 lines that for any linear code $U$, $U - U = U$, so $Z_{\mathrm{nl}}(U) := \mathbb{Z}_7^n \setminus ((U - U) + \{-1, 0, 1\}^n) \equiv K(U) = \emptyset$ ALREADY on `EF[5,3]_7` — routing `15-B1a` directly to coordinate-split fiber space $[n] = A \sqcup B$.
   - **`t = a_* + \varepsilon` Odd-`#(±3)` Repair Insight for `15-A1`:** Showed that $f_{a_*+\varepsilon} = \mu_{a_*+\varepsilon} * M^T \mu_{a_*+\varepsilon}$ still vanishes on $Z(M)$, strictly beats `1.572417^d` on its $0$-mode, and loses PSD **exclusively on odd-`#(±3)` `HAS3` modes**, directly illuminating `#232`'s `HAS3` dual spectra.
2. **Hat 2 (`forge15b`, Option `15-A` — Symmetry-Reduced `d = 3..6` $G_M$ Schrijver $\vartheta'(G_M)^{1/d}$ Extremizer Forge):**
   - Scanned **`8,798` canonical structured matrices (`2,552` with `L_0(M) = 1, |Z| > 0`)** across `d = 3, 4, 5, 6` (exhaustive circulant & skew-circulant for `d = 3, 4, 5`; exhaustive symmetric circulant + `4,182` canonical circulant/skew-circulant for `d = 6`) PLUS **`195` general non-circulant `GL_d(F_7)` SA exact LPs** (`d = 4, 5`) via dual-certified FFT cutting-plane Schrijver LPs ([forge15b_gm_extremizer_and_cube_forge.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.py), [forge15b_gm_extremizer_and_cube_forge.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.json), `156.67s`).
   - **New All-Time `d = 5` Record (`d5_circ_exh` & `d5_skew_exh`):** Beat Cycle 14's `SA_d5` (`8.202911 = 1.523329^5`) with **$\vartheta'(G_M) = 8.302658 \implies \vartheta'(G_M)^{1/5} = 1.527015$** (`-2.89%` below `F_0 = 1.572417`, `|Z| = 650`, `HAS3 = 13.8%`, `ClosPr = 105`), **YET STILL ONLY `max_m3 = 2/5` (`0` ternary cubes of dim 3!)**!
   - **First-Ever Exact `d = 6` (`7^6 = 117,649`) Schrijver Scan:** Across `5,383` canonical `d = 6` matrices (`|Z|` up to `12,376`), peak exact $\vartheta'(G_M)$ reached **`10.556675 = 1.481112^6` (`-5.81%` below `F_0 = 1.572417`)** on `d6_skew_3000`, `7.144875 = 1.387818^6` (`-11.74%`) on `d6_circ_3000`, and `3.996655 = 1.259745^6` (`-19.88%`, `HAS3 = 100.0%`) on exhaustive `d6_sym_circ_exh`.
   - **Verdict:** Across ALL `8,993` `d = 3..6` matrices, **ZERO** approach within `2.88%` of `1.572417`, AND every `d <= 5` record-breaker remains locked at `max_m3 <= 2` (`m_3/d <= 0.5000 << 0.606194`)!
3. **Hat 1 (`forge15a`, Option `15-B1` — Nonlinear Fiber-Exclusion Gram & Unfiltered `±3` 3-Wave Bispectrum):**
   - Audited **12 physical $C_7$ codes (`d = 3, 4, 5`) + 2 $C_5^4$ `G1-PT` controls + BOTH `TOL_Rand` & greedy-$L_{a_*}$-smoothed `TOL_Filt`** ([forge15a_option15b_fiber_and_bispectrum.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15a_option15b_fiber_and_bispectrum.py), [forge15a_option15b_fiber_and_bispectrum.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15a_option15b_fiber_and_bispectrum.json), `0.24s`).
   - **`15-B1a` Sharp Dichotomy:** Exact neighboring-fiber exclusion annihilates **BOTH** `TOL_Rand` (`AdjViol = 2.1506`) AND greedy-smoothed `TOL_Filt` (`1.0285`, vs `0.0000` on ALL 14 physical codes!). BOTH `C5^4_Product_I5x2` AND `C5^4_NonProd_PrefixTree` hit **EXACT `R_G == 2.236068 == sqrt(5)`** AND **`K*Perr% == 100.00%`**, whereas ALL 12 physical $C_7$ codes show strictly positive `S_{012}` pushforward surplus above $|C|/\vartheta^{d-1}$ (`EF53: R_G = 2.9137 > 2.8311`) AND `9%–21%` non-Perron fiber-Gram leakage (`K*Perr% in [79.32%, 91.00%]`).
   - **`15-B1b` Urgent Red-Team Catch:** Pure-shell `(3,3,1)` / `(3,2,2)` / `(3,2,1)` triads vanish (`<= 0.0002`, EXACT `0.0000` on `EF[5,3]_7`) across all quiet `d = 5` codes because `86.5%–91.8%` of energy lives inside `S_mix` (`M`), AND raw `T_MMM` is dominated by `C5^4_NonProd_PrefixTree` (`+0.8832 > C_7`'s `+0.456..+0.666`)!

---

## 1. Hat 2 (`forge15b`): Symmetry-Reduced `d = 3..6` $G_M$ Extremizer Ladder

**Mandatory Asymptotic Litmus Test:** *If this succeeds, it moves the certified asymptotic corridor `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the linear track (`Option 15-A`) by exhaustively testing symmetry-reduced `d = 3..6` circulant/skew-circulant/symmetric-circulant `L_0(M) = 1` matrices and general `GL_d(F_7)` SA extremizers against the zero-slack Schrijver threshold `F_0 = 1.57241653`, directly determining whether any family approaches `1.572417` or whether `HAS3` Schrijver duals + 3-point ternary-cube bounds uniformly contract below `F_0`.*

**Permanent `#104` $M_3$ Regression & Solver Cross-Check:**
- `F_5(M_3) = F_5(M_3^-1) = F_dual(M_3^T) = F_dual(M_3^-T) = 0.826226280685 != 0.814704688417 = F_5(M_3^T)` (`PASS`).
- Cycle 14 Crown Boss `CyclicIrredZeroEF53_d4_n10` (`d = 4, |Z| = 218`): exact LP hits `theta'(G_M) = 4.45174664 == vartheta(C_7^c)^2` (`HAS3 = 25.9%`, `minZ/f0 = -0.258`).

### 1.1 Structured Symmetry-Reduced Scans & Multi-Start General SA (`d = 3, 4, 5, 6`)

| Scan / Hunt | `d` | Checked | `L_0=1, |Z|>0` | `max |Z|` | Best `theta'(G_M)` | `theta'^{1/d}` | Gap vs `F_0` | `HAS3%` | `max_m3` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `d3_circ_exh` | 3 | 44 | 4 | 12 | `2.588336` | `1.373010` | `-12.68%` | `0.0%` | `1/3` |
| `d3_skew_exh` | 3 | 60 | 8 | 12 | `2.588336` | `1.373010` | `-12.68%` | `0.0%` | `1/3` |
| `d4_circ_exh` | 4 | 214 | 20 | 112 | `4.451747` | `1.452555` | `-7.62%` | `6.4%` | `2/4` |
| `d4_skew_exh` | 4 | 301 | 212 | 376 | `5.021889` | `1.496983` | `-4.80%` | `0.0%` | `2/4` |
| `SA_general_d4` (`142` LPs) | 4 | 142 | 142 | 160 | **`5.216755`** | **`1.511298`** | **`-3.89%`** | `31.3%` | `2/4` (`ClosPr=3`) |
| `d5_sym_circ_exh` | 5 | 172 | 8 | 60 | `2.962189` | `1.242575` | `-20.98%` | `5.8%` | `1/5` |
| **`d5_circ_exh`** | **5** | **940** | **332** | **1,290** | **`8.302658`** | **`1.527015`** | **`-2.89%`** | **`13.8%`** | **`2/5` (`ClosPr=105`)** |
| **`d5_skew_exh`** | **5** | **1,684** | **656** | **1,290** | **`8.302658`** | **`1.527015`** | **`-2.89%`** | **`13.8%`** | **`2/5` (`ClosPr=105`)** |
| `SA_general_d5` (`53` LPs) | 5 | 53 | 53 | 1,356 | `7.610178` | `1.500648` | `-4.56%` | `17.4%` | `2/5` (`ClosPr=701`) |
| `d6_sym_circ_exh` | 6 | 1,201 | 28 | 672 | `3.996655` | `1.259745` | `-19.88%` | `100.0%` | `1/6` |
| `d6_circ_3000` | 6 | 1,977 | 140 | 8,088 | `7.144875` | `1.387818` | `-11.74%` | `16.0%` | `--` |
| **`d6_skew_3000`** | **6** | **2,205** | **1,144** | **12,376** | **`10.556675`** | **`1.481112`** | **`-5.81%`** | **`3.9%`** | `--` (`ClosPr~1.39e5`) |

- **All `d = 3, 4, 5` global extremizers were independently re-solved from scratch WITHOUT symmetry assumptions in [verify_cycle15_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/verify_cycle15_primal.py) (`< 1e-4` exact match!)**, and all `d = 3..6` dual-certified upper bounds lie strictly below `F_0 = 1.57241653`.

---

## 2. Hat 1 (`forge15a`): Option `15-B1a/b` Nonlinear Fiber-Exclusion & Unfiltered 3-Wave Bispectrum

**Mandatory Asymptotic Litmus Test:** *If this succeeds, it moves the certified asymptotic corridor `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the unrestricted nonlinear track (`Option 15-B1`) by measuring exact coordinate-split fiber-exclusion Gram/Schrijver pushforwards and exact unfiltered `1_C^3 = 1_C` 3-wave bispectra across 12 physical $C_7$ codes vs `G1-PT` (`C5^4_NonProd_PrefixTree`) and BOTH `TOL_Rand` & greedy-smoothed `TOL_Filt`.*

| Code Name | `m, d, M` | `AdjViol` | `R_G` Mean | `K*Perr%` | `E_M%` | `T_MMM` | `T_PMM` | `T_PPN` | `T_322` (`C_7`-excl) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C7^3_opt33` | `7, 3, 33` | `0.0000` | `3.0384` | `89.55%` | `86.1%` | `+0.4558` | `+0.1279` | `-0.0003` | `-0.0002` |
| `euler_d4_108` | `7, 4, 108` | `0.0000` | `3.0216` | `90.71%` | `91.8%` | `+0.6660` | `+0.0190` | `+0.0000` | `+0.0001` |
| `EF_5_3_7_astar` | `7, 5, 343` | `0.0000` | `2.9137` | `91.00%` | `87.5%` | `+0.6247` | `+0.0000` | `-0.0000` | `-0.0000` |
| `AdvY2_QuietNL_d5_M325` | `7, 5, 325` | `0.0000` | `2.8120` | `85.14%` | `87.0%` | `+0.6173` | `+0.0022` | `-0.0000` | `-0.0000` |
| `AdvY2_QuietNL_d5_M305` | `7, 5, 305` | `0.0000` | `2.6998` | `79.32%` | `86.5%` | `+0.6080` | `+0.0043` | `-0.0000` | `-0.0000` |
| `AdvY2_MaxK10_Quiet_d5_M315` | `7, 5, 315` | `0.0000` | `2.7853` | `83.35%` | `87.0%` | `+0.6179` | `+0.0025` | `-0.0000` | `-0.0000` |
| `AdvQ2_MinW3s3_Quiet_d5_M320` | `7, 5, 320` | `0.0000` | `2.7769` | `83.69%` | `86.9%` | `+0.6157` | `+0.0021` | `-0.0000` | `-0.0000` |
| `AdvQ1_MaxY2Y3sq_Quiet_d5_M320` | `7, 5, 320` | `0.0000` | `2.7988` | `84.53%` | `87.0%` | `+0.6175` | `+0.0039` | `-0.0000` | `-0.0000` |
| `Adv12A_MinPairSep_Quiet_d5_M320` | `7, 5, 320` | `0.0000` | `2.7838` | `83.62%` | `86.9%` | `+0.6152` | `+0.0027` | `-0.0000` | `-0.0000` |
| `Adv12A_MinDactChiral_Quiet_d5_M320` | `7, 5, 320` | `0.0000` | `2.7832` | `83.65%` | `86.9%` | `+0.6155` | `+0.0027` | `-0.0000` | `-0.0000` |
| `AdvY2_MinM10_d4_M96` | `7, 4, 96` | `0.0000` | `2.7805` | `81.00%` | `87.7%` | `+0.5916` | `+0.0330` | `+0.0000` | `+0.0000` |
| `AdvQ2_MinW3s3_d4_M96` | `7, 4, 96` | `0.0000` | `2.7811` | `82.15%` | `87.1%` | `+0.5796` | `+0.0791` | `-0.0000` | `+0.0001` |
| **`C5^4_Product_I5x2` (`G1`)** | `5, 4, 25` | `0.0000` | **`2.2361`** | **`100.00%`** | **`100.0%`** | **`+0.8832`** | `+0.0000` | `-0.0000` | `--` |
| **`C5^4_NonProd_PrefixTree` (`G1-PT`)** | `5, 4, 25` | `0.0000` | **`2.2361`** | **`100.00%`** | **`100.0%`** | **`+0.8832`** | `+0.0000` | `-0.0000` | `--` |
| `TOL_Rand_d5_M400` | `7, 5, 400` | **`2.1506`** | `2.9372` | `32.03%` | `79.7%` | `+0.4675` | `+0.0230` | `+0.0001` | `+0.0000` |
| **`TOL_Filt_d5_M400`** | `7, 5, 400` | **`1.0285`** | `3.1391` | `57.17%` | `84.9%` | `+0.5696` | `+0.0328` | `-0.0000` | `+0.0000` |

---

## 3. Artifact Inventory & Spotless Hygiene Verification

All Cycle 15 Primal artifacts live cleanly inside `/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/`:
- [forge15b_gm_extremizer_and_cube_forge.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.py) $\to$ [forge15b_gm_extremizer_and_cube_forge.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.json) (`156.67s`, `d = 3..6` symmetry-reduced + SA $G_M$ extremizers).
- [forge15a_option15b_fiber_and_bispectrum.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15a_option15b_fiber_and_bispectrum.py) $\to$ [forge15a_option15b_fiber_and_bispectrum.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15a_option15b_fiber_and_bispectrum.json) (`0.24s`, `16` codes `15-B1a` + `15-B1b` X-ray).
- [verify_cycle15_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/verify_cycle15_primal.py) $\to$ [cycle15_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/cycle15_primal_summary.json) (**`4/4 ALL_PASS`**, `0.90s`, `-B -W error`, zero shared code).
- [CYCLE15_PRIMAL_REPORT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/CYCLE15_PRIMAL_REPORT.md) (this report).
