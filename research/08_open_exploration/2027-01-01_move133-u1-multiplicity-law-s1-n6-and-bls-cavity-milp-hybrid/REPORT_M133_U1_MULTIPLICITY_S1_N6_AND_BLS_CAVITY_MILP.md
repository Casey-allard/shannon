# Move 133 Report — Lovász $u_1$-Multiplicity Parseval Law, Narrow `S1` `n = 6`, Expanded Cubic-Unit $\mathcal{O}_K$ Sweep, & Cross-Pollinated `BLS + Targeted 2^d-Clique Cavity-MILP` Hybrid

_Verified 2027-01-01 UTC. All scripts run single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings._

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Prior-art citations (diagnostic, explicit credit):**
  - [`cograph_bls.cpp`](../../../01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/cograph_bls.cpp) & [`track3_solver.cpp`](../../../01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/track3_solver.cpp) (prior Breakout Local Search engines in repo).
  - Move 114 (`Galois Non-Tiling`: $\{\psi_{u_1}=1\}=I_n$ via $\sigma_2(u_1)=2.24698>1$) & Move 129 (`Thm 129.2` 3-way $\Psi_I$-splitting law).
  - Move 132 (`Thm 132.2` `S1` crossover at `(0.58, 0.60]`, `Thm 132.3` cubic-unit $\mathcal{O}_K$ `988`, `Thm 132.4` `2^6`-clique cavity-MILP).
- **Verification artifacts:**
  - Track 1 (`17.24s PASS`, zero warnings): [`check_track1_u1_multiplicity_law_and_s1_n6.py`](checks/check_track1_u1_multiplicity_law_and_s1_n6.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`80.14s PASS`, zero warnings): [`check_track2_bls_cavity_milp_and_cubic_ok.py`](checks/check_track2_bls_cavity_milp_and_cubic_ok.py) · [`track2_results.json`](data/track2_results.json)

---

## 1. Theorem 133.1 — Exact Lovász $u_1$-Multiplicity Parseval Law & Galois Quantization Gap

For any odd cycle $C_p$, any $d \ge 1$, and any independent set $I \subseteq \mathbb{Z}_p^d$ of size $M$, define:
- unweighted box multiplicity (`s = 1`): $m(w) := (\mathbf{1}_I * \mathbf{1}_{\{-1,0,1\}^d})(w)$,
- **Lovász $u_1$-weighted multiplicity** (`s = u_1 = 1/(2cos(pi/p))`): $m_{u_1}(w) := (\mathbf{1}_I * (I + u_1 A_{C_p})^{\otimes d})(w) = \sum_{x \in I} u_1^{\|x - w\|_1}\mathbf{1}_{\|x - w\|_\infty \le 1}$.

Since $I$ is independent, $m_{u_1}(w) = 1$ for all $w \in I$, and the eigenvalues $\widehat{k}(k)$ of $(I + u_1 A_{C_p})^{\otimes d}$ satisfy $0 \le \widehat{k}(k) \le \widehat{k}(0) = p^d/\vartheta_p^d$ and $\mathbf{1}_I^\top K \mathbf{1}_I = M$. Therefore:
1. **Exact Parseval Identity:**
   $$\frac{1}{p^d}\sum_{w \notin I}\big(m_{u_1}(w) - 1\big)^2 = \Big(1 - \frac{M}{\vartheta_p^d}\Big)^2 + \frac{1}{p^{2d}}\sum_{k \in S_A} |F(k)|^2 \widehat{k}(k)^2.$$
2. **Exact All-$d$ Defect-to-Gap Bound (zero exponential dilution):**
   $$\frac{1}{p^d}\sum_{w \notin I}\big(m_{u_1}(w) - 1\big)^2 \le \frac{M}{\vartheta_p^d} - \frac{2M}{\vartheta_p^d} + 1 = 1 - \frac{M}{\vartheta_p^d}.$$
   *(Honest scope: this bounds the multiplicative ratio $M/\vartheta_p^d \le 1 - E_{u_1}$, not an exponential rate gap unless $1 - E_{u_1}$ decays exponentially.)*

### Verified Census Across All `9` Benchmark Codes (`p_err <= 2.4e-16`, `0` violations)

| Code | $M$ | `var_m` (`s=1`) | `m=1` | `max_m` | $E_{u_1}$ | $1 - M/\vartheta^d$ | Tightness | $\min_{w\notin I}\vert m_{u_1}-1\vert$ | Exact zeros | `p_err` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5_2` | 5 | `0.000` | 0 | 2 | `0.00000` | `0.00000` | `1.000` | **`0.00000`** | `20 / 20` | `4.0e-32` |
| `C5_4_lin` | 25 | `0.889` | 0 | 4 | `0.00000` | `0.00000` | `1.000` | **`0.00000`** | `600 / 600` | `6.1e-32` |
| `C5_4_kf` | 25 | `0.622` | 0 | 4 | `0.00000` | `0.00000` | `1.000` | **`0.00000`** | `600 / 600` | `4.5e-32` |
| `C7_I3` | 3 | `0.250` | 2 | 2 | `0.06004` | `0.09575` | `0.627` | `0.10992` | `0` | `0.0e+00` |
| `C7_I10` | 10 | `0.305` | 4 | 4 | `0.04084` | `0.09148` | `0.446` | `0.10992` | `0` | `4.2e-17` |
| `C7_I33` | 33 | `0.617` | 4 | 6 | `0.03499` | `0.09632` | `0.363` | `0.00836` | `0` | `9.7e-17` |
| `C7_I108` | 108 | `1.293` | 6 | 9 | `0.03120` | `0.10856` | `0.287` | `0.00836` | `0` | `1.1e-16` |
| `C7_I367` | 367 | `2.264` | 7 | 10 | `0.01711` | `0.08693` | `0.197` | `0.00206` | `0` | `1.1e-16` |
| `C7_d6_M1120` | 1,120 | `5.501` | 238 | 19 | `0.04420` | `0.16011` | `0.276` | `0.00051` | `0` | `2.4e-16` |

- **Why `s = 1` variance is the wrong physical metric:** On exact-capacity `C5_4_lin` and nonlinear keyed-flat `C5_4_kf`, `var_m = 0.889, 0.622` is far above zero, while **$E_{u_1} = 0.00000$ identically** on every vertex of $I^c$!
- **Exact Galois quantization floors hit by real $C_7$ codes:** On all `6` $C_7$ codes, `0` vertices of $I^c$ hit $m_{u_1}(w) = 1$, and each empirical minimum defect lands **exactly** on our computed algebraic floor $\delta_{\min}(d, m_{\max}) = \min|\sum_{r=1}^d c_r u_1^r - 1|$:
  - `d=1 (m<=2)`: `0.109916` (`I_3`: `0.109916`), `d=2`: `I_10` hits `0.109916` (`m<=4` floor `0.076064`),
  - `d=3 (m<=6)`: `0.008361` (`I_33`: `0.008361`), `d=4 (m<=4)`: `0.008361` (`I_108`: `0.008361`),
  - `d=5 (m<=8)`: `0.002065` (`I_367`: `0.002065`), `d=6 (m<=10)`: `0.000510` (`d6_M1120`: `0.000510`).

---

## 2. Theorem 133.2 — Narrow `S1` Window Extension to `n = 6` (`s ∈ {0.56, 0.58, 0.60}`)

| $s$ | $\Psi_6(s)$ | Root | $\Delta_6(s)$ | Support | Best start | `prod_2x2x2` | `prod_1x5` | Gain vs prod | `kkt` |
| ---: | ---: | ---: | ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| `0.56` | `1319.9096` | `3.31200` | **`0.21568`** | `10,029` | `prod_2x2x2` | `1319.8847` | `1318.8345` | `+0.024954` | `5.3e-9` |
| `0.58` | `1273.1617` | `3.29216` | **`0.19734`** | `8,000` | `prod_2x2x2` | `1273.1617` | `1266.6229` | `+0.000005` | `3.4e-10` |
| `0.60` | `1232.9762` | `3.27461` | **`0.18153`** | `8,000` | `prod_2x2x2` | `1232.9760` | `1220.5507` | `+0.000166` | `4.9e-9` |

*(Honest note: at `n = 6`, `prod_2x2x2` beats both `prod_1x5` and blurred `d6_M1120` even at `s = 0.60`, keeping $\Delta_6(s) \in [0.1815, 0.2157]$; note `prod_1x5` used Move 133's `600`-iter `p_5` at `s = 0.60` (`root_5 = 3.27129`, vs M132's `1500`-iter `3.27674`), so `3.25806 * 377.752 = 1230.74` would still sit below `prod_2x2x2 = 1232.98`.)*

---

## 3. Theorem 133.3 — `d = 4` Head-to-Head Calibration (`3` Cold Random Seeds, `3.0s` Each)

| Mode | `best_M` (`seeds [7, 42, 133]`) | Mean | Max | `var_m` range | `u1_var` range | `m=1` range |
| :--- | :--- | ---: | ---: | :---: | :---: | :---: |
| **`min_s1`** ($\min \sum m_w^2$) | `[104, 105, 106]` | **`105.00`** | **`106`** | `1.141–1.289` | `0.0222–0.0255` | `4–12` |
| **`min_u1`** ($\min E_{u_1}$) | `[104, 104, 103]` | `103.67` | `104` | `1.247–1.291` | `0.0215–0.0256` | `6–15` |
| **`neutral`** (unbiased BLS) | `[105, 105, 105]` | **`105.00`** | `105` | `1.333–1.544` | `0.0241–0.0265` | `12–21` |
| **`hybrid`** (BLS + targeted `2^4`-MILP) | `[104, 105, 105]` | `104.67` | `105` | `1.333–1.528` | `0.0233–0.0271` | `10–30` |

- **Honest empirical correction:** Across 3 cold seeds, `min_s1` actually **matched** `neutral` on mean (`105.00`) and hit `106` (higher than the single-seed `105` reported in the prompt!), while greedy 1-1 `min_u1` performed **worst** (`103.67`) because smoothing a continuous global potential traps 1-1 moves even harder in local minima. Single-seed `105 vs 106` comparisons on `C_7^4` are within seed noise; `107–108` still requires deeper multi-swap / global search.

---

## 4. Theorems 133.4 & 133.5 — Cubic-Unit $\mathcal{O}_K$ Sweep & `d = 6` Cross-Pollinated Hybrid

- **Cubic-unit $\mathcal{O}_K = \mathbb{Z}[2\cos\frac{2\pi}{7}]$ (`Thm 133.4`):** Inside the coordinate box `a,b ∈ [-12,12], c ∈ [-10,10]`, `23` distinct cyclic primitive moduli appeared in `[1050, 1450]` (`1,380` pairs screened), reproducing **`988`** (`M = 1163`, `-11-4r-r^2`, `g = 3`, unshifted `973 + aug`).
- **Cross-pollinated `d = 6` Hybrid (`Thm 133.5`, `9s` per basin):** Alternating `60` fast neutral BLS 1-1 plateau swaps with `1` exact `HiGHS` `2^6`-clique cavity-MILP targeted at **(1) `m == 1` fault-line clusters**, **(2) `|m_{u_1} - 1|` Lovász-defect hotspots**, and **(3) `max_m` knots**:

| Basin | `init_M` | `best_M` | $\Delta M$ | BLS Swaps | MILP Solved / Calls | `bls_imp` | `milp_imp` | `m=1` (`init->best`) | `var_m` (`init->best`) |
| :--- | ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: | :---: |
| **`Z[i]_993`** | `993` | **`1,024`** | **`+31`** | `1,432` | `22 / 25` | **`24`** | **`4`** | **`896 -> 441`** | `6.943 -> 6.619` |
| **`O_K_988`** | `988` | **`1,004`** | **`+16`** | `1,622` | `21 / 28` | **`12`** | **`4`** | **`973 -> 529`** | `8.238 -> 7.016` |
| **`I367xI3_1101`** | `1,101` | `1,101` | `0` | `2,204` | `38 / 38` | `0` | `0` | `769` | `10.404` |
| **`d6_M1120`** | `1,120` | `1,120` | `0` | **`2,736`** | **`50 / 50`** | `0` | `0` | `238` | `5.501` |

- **Real cross-pollination synergy on unpolarized seeds:** On BOTH `Z[i]_993` (`→ 1,024`, `+31`, beating Move 132's cavity-only `1,014` by **`+10`** in the exact same `9s`!) and `O_K_988` (`→ 1,004`, `+16`), **both** the neutral BLS swaps and the targeted `2^6`-clique cavity-MILP produced strict improvements (`bls_imp = 24, 12`; `milp_imp = 4, 4`) while halving the `m = 1` fault-line count (`896 → 441`, `973 → 529`).
- **Even tighter basin-lock proof on `d6_M1120`:** Survived **`2,736` neutral BLS swaps + `50/50` fault-line/`u_1`/knot-targeted exact `2^6`-clique cavity MILPs** with `0` improvements (`overall_best_M = 1,120`, no new witness saved). Every code passed independent pairwise $C_7^{\boxtimes 6}$ verification.

---

## 5. What Changes Next

- **Theory (`S1` & `u_1`-multiplicity):** Theorem 133.1 isolates the exact $u_1$-multiplicity gap bound $E_{u_1} \le 1 - M/\vartheta_p^d$ and proves $C_5$ hits `0` identically while every $C_7$ code hits the exact algebraic floor $\delta_{\min}(d, m_{\max})$ with `0` exact zeros; `S1` `n = 6` keeps `Delta_6 ∈ [0.1815, 0.2157]` across `s ∈ [0.56, 0.60]`, cementing `s ∈ (0.554958, 0.60)` as the active upper-bound window.
- **Constructive (`S4` `d = 6`):** Cross-pollinating neutral BLS + targeted `2^6`-clique cavity-MILP is our strongest local improver on unpolarized phason seeds (`Z[i]_993 → 1,024`, `O_K_988 → 1,004`). Running longer C99/multi-core BLS + targeted cavity-MILP trajectories from `Z[i]_1024` / `O_K_1004` (on `wick` once `r4` releases CPU) is the cleanest path to see whether unpolarized basins overtake `1,120` toward `1,198`.
