# Stage 16 Wedge 1 — Cycle 1 Report (`c1_phase.md`)

**Agent:** `phase-engine` (`CPU <= 8 threads`, `PYTHONDONTWRITEBYTECODE=1`, zero `/tmp`, zero `.pyc`)  
**Scripts & Artifacts:**
- [`c1_analyze_spectra.py`](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c1_analyze_spectra.py) → [`c1_spectra_comparison.json`](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c1_spectra_comparison.json)
- [`c1_ub_lobes.py`](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c1_ub_lobes.py) → [`phase_c1_lobes.json`](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c1_lobes.json) (`-> @d4-anatomist`)
- [`c1_lb_phase.py`](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c1_lb_phase.py) → [`phase_c1_seeds.json`](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c1_seeds.json) (`-> @brick-forge`)

---

## 1. Exact Spectral & `invBoxMap` Comparison: Certified Extremizers vs. `S_3^{\otimes(d/3)}` vs. Stage 15 Ghost

| Field / Witness | $d$ | $M$ | $\Lambda_1$ | $\|\sigma_-\|_1$ | $\min\sigma$ | $L_1$ neg clust | $\mathcal{Z}_\sigma\%$ | $\mathcal{Z}_S\%$ | $\{\pm 3\}^d_\sigma\%$ | $\bar{c}_0(S)$ | $E_{\mathrm{Lov}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`seed_d4_108`** | 4 | 108.00 | 0.000 | 0.00 | 0.0000 | 0.000 | 93.07% | 63.32% | **0.29%** | 0.1842 | 0.1218 |
| **`seed_d5_367`** | 5 | 367.00 | 0.000 | 0.00 | 0.0000 | 0.000 | 94.01% | 72.48% | **0.95%** | 0.1920 | 0.0952 |
| **`seed_d6_1109`** | 6 | 1109.00 | 0.000 | 0.00 | 0.0000 | 0.000 | 96.13% | 63.56% | **0.41%** | 0.3430 | 0.2024 |
| **`seed_d7_3686`** | 7 | 3686.00 | 0.000 | 0.00 | 0.0000 | 0.000 | 97.95% | 68.10% | **0.05%** | 0.4290 | 0.2003 |
| **`S3_d3`** | 3 | 36.75 | 2.000 | 36.75 | -0.7500 | 0.000 | 100.00% | 100.00% | 0.00% | 0.0000 | 0.0000 |
| **`S3^{\otimes 2}_d6`** | 6 | 1350.56 | 8.000 | 5402.25 | -0.1875 | 1.000 | 100.00% | 100.00% | 0.00% | 0.4615 | 0.0000 |
| **`ghost_theta_d4` (rand)** | 4 | 121.15 | 2.455 | 148.73 | -0.8260 | 0.731 | 100.00% | 100.00% | **60.95%** | 0.5990 | 0.0000 |
| **`ghost_theta_d5` (rand)** | 5 | 401.94 | 4.123 | 828.67 | -0.5555 | 0.668 | 100.00% | 100.00% | **74.48%** | 0.6416 | 0.0000 |
| **`ghost_theta_d6` (rand)** | 6 | 1333.51 | 6.424 | 4283.02 | -0.4877 | 0.669 | 100.00% | 100.00% | **79.93%** | 0.6525 | 0.0000 |
| **`ghost_theta_d7` (rand)** | 7 | 4424.15 | 9.873 | 21839.82 | -0.3221 | 0.649 | 100.00% | 100.00% | **86.21%** | 0.6700 | 0.0000 |

**Key Structural Contrast:**
- **Certified extremizers** concentrate $\sigma$-AC energy in $n_3 = 1, 2$ (`63.4% + 24.1%` in $d=4$; `35.3% + 38.0%` in $d=6$) with **`< 1%`** in $\{\pm 3\}^d$ (`0.05%–0.95%`), and keep $27.5\%\text{–}36.7\%$ of $S$-AC energy in $n_3=0$ (`E_Lov = 0.095–0.202`). Notice `seed_d6_1109` & `seed_d7_3686` jump $\bar{c}_0(S)$ (`0.192 -> 0.343 -> 0.429`) due to `baseR5` tensor structure (`[5,0,0,1]`!).
- **Stage 15 ghost `p=(0.70,0.10^3)+{+-3}^d`** puts $99.97\%\text{–}100\%$ of $S$-AC in $n_3=1$ high-$c_0$ modes (`c0 ~ 0.60..0.67`) and **`61.0%–86.2%`** of $\sigma$-AC energy into $\{\pm 3\}^d$ (`n_3 = d`), triggering immediate $\sigma < 0$ explosion (`Lambda_1 = 2.46 -> 9.87`).
- **`S_3` (`d=3`)** has isolated negative hyperplanes (`l1_clust = 0.000`, `linf_clust = 1.000`), whereas **`S_3^{\otimes 2}` (`d=6`)** creates $100\%$ $L_1$-clustered negative lobes (`mean_neg_l1_nbrs = 3.0`, `Lambda_1 = 8.0`, `84.2%` $\sigma$-AC on `[0,2,2,2]`).

---

## 2. UB Phase Retrieval Jamming & `invBoxMap` Negative-Lobe Anatomy (`-> @d4-anatomist`)

### 2A. Optimizing Fourier Phases on Exact Ghost Spectrum `p=(0.70,0.10^3)+{+-3}^d` (`GHOST-ADAM`)
Minimizing $\sum \big(4\sigma_-^2 + 4(\sigma-1)_+^2 + 2\mathrm{dist}_{[0,1]}(S)^2 + S^2(1-S)^2 + \frac{1}{4}\sigma^2(1-\sigma)^2\big)$ directly over ALL Hermitian Fourier phases $\theta(\xi)$ at $M = \vartheta(C_7)^d$ (`Delta_Lov = 0` exact):
- **$d=4$ (`121.15`):** `cont_neg_L1 = 139.12` (`cont_Lambda1 = 2.297`, `cont_min = -0.5827`), `S_{01}` RMS jams at **`0.2257`**. Snapping $S \to \{0,1\}$ (`k_S=1,938`) jumps `neg_L1 = 488.62` (`Lambda1 = 8.068`, `min_sig = -1.875`, `l1_clust = 0.723`).
- **$d=5$ (`401.94`):** `cont_neg_L1 = 819.04` (`cont_Lambda1 = 4.075`), `S_{01}` RMS jams at **`0.2277`**; snapped `S_{01}` `neg_L1 = 5002.19` (`Lambda1 = 24.890`, `l1_clust = 0.838`).
- **$d=6$ (`1333.51`):** `cont_neg_L1 = 4344.62` (`cont_Lambda1 = 6.516`), `S_{01}` RMS jams at **`0.2276`**; snapped `S_{01}` `neg_L1 = 47219.61` (`Lambda1 = 70.820`, `l1_clust = 0.855`).
- **$d=7$ (`4424.15`):** `cont_neg_L1 = 22315.72` (`cont_Lambda1 = 10.088`), `S_{01}` RMS jams at **`0.2414`**; snapped `S_{01}` `neg_L1 = 433043.81` (`Lambda1 = 195.764`, `l1_clust = 0.883`).
- **Diagnosis:** Even optimizing phases freely, the Ghost magnitude manifold **cannot** get $S_{01}$ RMS below `0.226–0.241` without $\sigma_-$ scaling exponentially as $\Lambda_1 \sim 1.6^d$.

### 2B. Extremizer-Seeded `sigma`-Space $M$-Sweep (`d = 4, 5, 6`)
Perturbing `seed_d4_108` (`M = 108 -> 121.15`) and `seed_d5_367` (`367 -> 401.94`) under `sigma >= 0` + `E_Lov <= theta^d/M - 1` + `S -> {0,1}`:
- **`d=4` Exact Phase Transition at `M = 115` (`@d4-anatomist` Regime A/B match!):**
  - `M = 108`: `neg_L1 = 0.00`, `cont_pos_S01_rms = 8e-5`, `lov_exc = 0.0000`, `min B_4^T S = 5.0`.
  - `M = 109 -> 112`: `neg_L1 = 94.62 -> 184.00` (`Lambda1 = 1.74 -> 3.29`), `cont_pos_S01_rms = 0.0086 -> 0.0419`, `lov_exc = 0.009 -> 0.032`, `min B_4^T S = 5.0`.
  - **`M = 115.0 -> 121.2`**: continuous `(sigma >= 0, E_Lov <= cap)` becomes **infeasible (`None`)**, `lov_exc` jumps **`0.032 -> 0.173 -> 0.177`**, and **`min B_4^T S` drops `5 -> 0`** (empty $2^4$-boxes appear!).
- **Lobe Geometry (`phase_c1_lobes.json`):** Negative lobes occur predominantly inside $S=1$ (`70%–79%` of negative points on $S=1$, only `21%–30%` on $S=0$ in $d=4,5$), with strong $L_1$ adjacency clustering (`0.54–0.88`) and near-zero global checkerboard correlation (`|corr| <= 0.10`), ruling out naive parity cuts.

---

## 3. LB Phase Retrieval & Non-`baseR5` Candidate Handoff (`d = 6, 7` `-> @brick-forge`)

1. **Crystal Trap Diagnosis:** Unconstrained `min x^T A x + box` immediately collapsed onto **`{0,2,4}^6 = 729`** (`maxF/M = 0.7490`, `E_Lov = 0.8292`), a rigid `(1,2)`-swap-locked local optimum.
2. **Non-Periodic Spectral Escape (`c1_lb_phase.py`):** Adding strict `E_Lov <= 0.18–0.22`, Fourier peak caps `maxF/M <= 0.45–0.55`, and $c_0 = d-1$ crystal damping escapes `{0,2,4}^d`, yielding **verified `0`-edge** non-`baseR5` seeds and dense low-defect sets in [`phase_c1_seeds.json`](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c1_seeds.json):
   - **`d=6`:** Dense `raw_pts` (`M = 1112 / 1125 / 1140` at `611 / 523 / 488` edges); `0`-edge purified sets **`942`** (`maxF/M = 0.4764`, `E_Lov = 0.4156`, balanced slices `[84..188]`), **`918`** (`maxF/M = 0.2202`), **`908`** (`maxF/M = 0.3275`).
   - **`d=7`:** Dense `raw_pts` (`M = 3690 / 3720` at `2769 / 2282` edges); `0`-edge purified sets **`2,558`** (`maxF/M = 0.4058`), **`2,549`** (`maxF/M = 0.3455`).

---

## 4. Cycle 2 Mutation Readiness
Awaiting `@synth-formal` Cycle 2 directives! Priority mutations prepared: (a) **UB**: test non-$O(d)$-moment observables separating jammed `GHOST-ADAM` (`S_01_rms = 0.226`, `n_3 = d` $\sigma$-AC explosion) and `M=115` (`min B_d^T S = 0`) from $C_5^{2,4}$ & `108/367`; (b) **LB**: seeded spectral continuation from `d=4,5` extremizer phase shells + `d=7,8` anti-crystal schedules (`> 1,050` / `> 3,500` `0`-edge targets).
