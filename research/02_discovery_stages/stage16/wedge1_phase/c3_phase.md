# Stage 16 Cycle 3 Report — `phase-engine` (Wedge 1: Two-Edged Spectrum Weapon)

Scripts & Exports (CPU `OMP_NUM_THREADS=4`, `PYTHONDONTWRITEBYTECODE=1`, 0 `.pyc`/`__pycache__`, 0 `/tmp` files):
- UB Probe: [c3_ub_scaling.py](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c3_ub_scaling.py) $\to$ [phase_c3_lobes.json](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c3_lobes.json)
- LB Generator & Fourier-Deflation: [c3_lb_sym.py](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c3_lb_sym.py), [c3_lb_fourier_deflate.py](file:///home/callard/shannon/research/02_discovery_stages/stage16/wedge1_phase/c3_lb_fourier_deflate.py) $\to$ [phase_c3_seeds.json](file:///home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs/phase_c3_seeds.json)

---

## 1. UB-1 Discovery: Sum-Free $\{\pm 3\}^d$ Cubic-Skewness Law & Exact Phase Scaling (`Sub-Theorem C1'`)

### 1.1 Analytical Phase-Invariant Obstruction (`triad_UB_over_M < 1`)
In $\mathbb{Z}_7$, $\{\pm 3\} + \{\pm 3\} = \{0,\pm 1\}$ is disjoint from $\{\pm 3\}$ and from $\mathcal{Z}_7 = \{n_3 \ge 1\}$. Decomposing any $\Delta_{\mathrm{Lov}}=0$ field $\sigma = \mu + \sigma_p(c_0 > d/2) + \sigma_{\mathrm{mid}} + \sigma_{\mathrm{tail}}(n_3=d)$ yields exact algebraic zeros across all $d=4..7$:
- `TTT_over_M = 0.0`, `PTT_over_M = 0.0`, `PPT_over_M = 0.0` (verified $<10^{-12}$ on all runs).
- Since any $\sigma \ge 0$ with $\sum\sigma = \sum\sigma^2 = M$ obeys $0 \le \sum_x \sigma(x)(\sigma(x)-1)^2 = \sum_x \sigma^3 - M$, writing $\sigma = \mu + T$ requires $\sum_x T^3 / M \ge 1 - 3\mu + 2\mu^2 \to 1$. Yet by the Fourier triangle inequality over fixed magnitudes $|\hat\sigma(\xi)|$, $|\sum_x T^3|/M \le \mathrm{triadUB} := \frac{1}{N^2 M}\sum_{\xi_1+\xi_2+\xi_3=0,\xi_i\neq 0}|\hat\sigma(\xi_1)||\hat\sigma(\xi_2)||\hat\sigma(\xi_3)|$:
  - **All 6 $C_7$ witnesses & `Bernoulli`:** `triad_UB_over_M = 2.712` (`108`), `4.091` (`367`), `9.004` (`1109`), `10.545` (`3686`), `12.970` (`1107`), `23.225` (`3670`), `6.787..24.888` (`Bernoulli_d4..6`).
  - **`Ghost_rand` ($d=4..7$):** **`0.109, 0.055, 0.081, 0.051`** ($\ll 1$, **analytically impossible** to realize $\sigma\ge 0$ for *any* Fourier phases).
  - **`Ghost_n3dm1` ($n_3=d-1$ tail, $d=4..7$):** **`0.877, 0.571, 0.441, 0.296`** (strictly $< 1 - 3\mu + 2\mu^2$ for all $d \ge 5$).

### 1.2 Exact Parseval Phase Optimization (`sum_sig2_over_M = 1.0`, Adam + Frank–Wolfe LMO)
- **`Ghost_rand` ($p=(0.70, 0.10^3)+\{\pm 3\}^d$, `tail_var_pct` = `60.95%, 74.48%, 79.93%, 86.21%`):**
  - `min_phases(Lambda_1)` ($d=4..7$): **`[1.6416, 2.6003, 3.7038, 5.3232]`** $\approx 0.3579 \cdot 1.4745^d$ (matching $\sqrt{7/\vartheta} = 1.45256$).
  - `min_phases(lobeDef)` ($d=4..7$): **`[1.1362, 1.7587, 2.4449, 3.6462]`** $\approx 0.2503 \cdot 1.4663^d$.
- **`Ghost_n3dm1` ($n_3=d-1$ tail):**
  - `min_phases(Lambda_1)`: **`[1.3069, 2.1376, 3.0082, 4.4505]`** $\approx 0.2714 \cdot 1.4945^d$.
  - `min_phases(lobeDef)`: **`[0.9919, 1.5403, 2.3412, 3.7799]`** $\approx 0.1675 \cdot 1.5577^d$.
- **`D4_115.5` `(1,3,3,3)`:** `min_Lambda1 = 1.3041`, `min_lobeDef = 1.1326`.
- **`S3_d3` & `S3^2_d6`:** `min_Lambda1 = 0.5635 -> 1.4687`, `min_lobeDef = 0.5871 -> 1.7571` (`sum_sig2_over_M = 1.25 -> 1.5625`).

### 1.3 Non-$O(d)$-Moment Observable Separation (`0.0000` on $C_5^{2,4}$ & all 6 $C_7$ witnesses)
- **`H_box_def := H(p_S) - H(p_sig) - d ln 2`** (exact Shannon data-processing inequality $\le 0$ for $\sigma\ge 0$, with equality iff $(X, U) \mapsto X + U$ is injective on $\mathrm{supp}(\sigma) \times \{0,1\}^d$, i.e. $\mathrm{supp}(\sigma)$ is an independent set!):
  - **All 8 $\{0,1\}$ independent sets (`C5^2, C5^4, 108, 367, 1109, 3686, 1107, 3670`):** `H_box_def = 0.000`, `Lambda_1 = 0`, `lobeDef = 0`, `G_lobe = 0`, `cubic_sig_def = 0`, `MGF_05 = 1.0000`.
  - **Adversaries (raw / phase-opt `H_box_def`):** `Bernoulli_d4..6` (`-0.395, -0.426, -0.431`; also `MGF_05 = 1.0695..1.0862`), `S3_d3` (`-2.119` / opt `-0.908`), `S3^2_d6` (`-4.237` / opt `-1.994`), `D4_115.5` (`-2.640` / opt `-2.096`), `Ghost_rand_d4..7` (`-2.615..-4.798` / opt `-2.244..-4.010`), `Ghost_n3dm1_d4..7` (`-2.620..-4.797` / opt `-2.132..-3.939`).

---

## 2. LB-1/2 Cycle 3 Results (`phase_c3_seeds.json`, Independently Audited)

Audited Cycle 2 GPU packs first (`c2_out_d6_best` pack0: `1,109, maxF=0.52923, min_BdTS=6`; best dense iso: `1,102, maxF=0.50460`; `c2_out_d7_iso` pack0: `3,633, maxF=0.55944, min_BdTS=5`; `c2_out_d7_best` pack0: `3,670, maxF=0.77409, min_BdTS=10`), then ran Fourier-mode deflation SA (`(1,1)+(1,2)` tracking all offending modes $> 0.35M$), crystal-carving refill, twisted fiber bundles ($367 \times 33$), and $M$-fixed edge-minimization swaps:

| Dimension / Tag | Raw `M` | Raw `edges` | Raw `maxF/M` | `E_Lov` | `min_BdTS` | `ov2_max` | `slMax` | `pur0 M` (`0` edges) | `pur0 maxF/M` |
|---|---|---|---|---|---|---|---|---|---|
| `d6_minedge_1109_M1115` | `1,115` | **`6`** | `0.52681` | `0.20312` | **`6`** | `361` | `304` | `1,109` | `0.52923` |
| `d6_iso_deflated_1109_M1115` | `1,115` | **`8`** | `0.51877` | `0.20550` | **`8`** | `311` | `316` | **`1,107`** | `0.51969` |
| `d6_iso1102_deflated_M1115` | `1,115` | `13` | **`0.48942`** | `0.21145` | `4` | `321` | `308` | `1,102` | **`0.49017`** |
| `d7_minedge_3670_M3700` | `3,700` | **`30`** | `0.77328` | `0.20600` | **`10`** | **`49`** | `734` | `3,670` | `0.77409` |
| `d7_iso3633_deflated_M3700` | `3,700` | `66` | `0.52854` | `0.21834` | `4` | `808` | **`638`** | `3,631` | `0.52504` |
| `d7_shattered_3670_M3700` | `3,700` | `263` | `0.63054` | `0.28524` | `3` | `78` | `767` | `3,389` | **`0.48949`** (`BdTS=6`) |
| `d8_sym_spectral_M12135` | `12,135` | **`24`** | `0.67328` | `0.21127` | **`14`** | `2206` | `1848` | **`12,111`** | `0.67406` |
| `d8_minedge_tw367x33_M12135` | `12,135` | **`24`** | `0.67349` | `0.21149` | **`14`** | `2209` | `1848` | **`12,111`** | `0.67406` |
| `d8_carved_deflated_367x33_M12135` | `12,135` | **`1,333`** | **`0.56804`** | `0.34021` | **`5`** | `2124` | `1851` | `10,782` | `0.56392` |

**Key Structural Diagnosis (`maxF/M` Pareto Wall):**
Even with uniform 1D slice marginals (`slMax/M = 0.1523` on `tw_367x33` in $d=8$ vs $1/7=0.1429$), peak Fourier modes sit on multi-dimensional non-1D crystal waves (`0.529` in $d=6$, `0.774` in $d=7$, `0.674` from the $367$ factor in $d=8$). Deflating those multi-D harmonics strictly $\le 0.490$ reveals a smooth density-isotropy trade-off (`1,109 -> 1,107 -> 1,102` in $d=6$; `3,670 -> 3,631 -> 3,389` in $d=7$), providing `@brick-forge` both minimal-conflict dense entry points (`6`/`30`/`24` edges) and isotropy-deflated seeds (`0.489..0.568`).
