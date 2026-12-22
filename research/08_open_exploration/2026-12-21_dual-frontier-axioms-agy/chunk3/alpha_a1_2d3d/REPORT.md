# Team `Alpha-A1-2D3D` — Chunk 3 Report: Exact 2D Facet-Product Slice $\mathcal{P}_2(C_7^{\boxtimes 2})$, `w3+w5` (`d=4..7`), and `compact_mix` $P_5(\rho)$

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/script.py) (runnable with `--phase poly|w3w5|d5|d5_exact|all`, zero warnings under `-W error`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/results.json) (all phases, dual certificates, exact polytope vectors, `compact_mix` receipts, real-code audits)
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (zero warnings, zero `__pycache__`).  
**Scope:** Exact combinatorial polytope theorem (`PROVED`), dual-certified finite-$d$ LP/SDP bounds (`HiGHS` Farkas certificates `||stat||_inf <= 3.51e-14`, `CLARABEL` + Ruiz-10 unscaled audits), and real-code witness verification (`C_5^4` nonlinear keyed-flat + `C_7^d` `d=2,4..8`). NOT an all-$d$ $\Theta(C_7)$ proof.

---

## Executive Summary

| Micro-Problem | Core Result | Verdict |
|---|---|---|
| **Exact 2D slice polytope $\mathcal{P}_2(C_7^{\boxtimes 2})$** | Enumerated all **`1,796,859`** independent sets of $C_7^{\boxtimes 2}$ (`alpha=10`, `0.597s`) into **`3,185`** distinct $B_2$-symmetrized 2-point integer vectors (only **`3`** at `\|I\| = 10`). **Proved 2D `y^(2)`-to-`F` linear isomorphism** (`det = 1024`, full col rank `8/8`). Verified `L1_dist = 0.00e+00` on **`C_5^4` keyed-flat** (`\mathcal{P}_2(C_5^{\boxtimes 2})`: `1,411` IS, `17` vecs) and **`C7_d2_M9`, `d4_M108`, `d5_M367`, `d6_M1118`, `d6_M1120`, `d7_M3686`, `d8_M12143`**. | **`PROVED`** (exact validity & isomorphism) + **`EXACT_NUMERICAL`** |
| **`w3+w5` LP at `d = 4..7`** (+ pure 2pt + `p_hat>=0`!) | All-code valid (`b0` free) **`+2D_P2`** pinches **`d=4` to `3.303629` (`M=119.11`, beating full 19-blk `P_4(vartheta)` Terwilliger `119.54`!)** and **breaks `d=5` strictly below $\vartheta$ to `3.317343` (`M=401.75 < 401.94`)**, while 1D `A1_2pt` died at `d=5`! Relaxes back to $\vartheta$ at `d=6, 7`. **Even pure 2pt (`p_hat>=0`, NO `w3+w5`, NO `B_d` blocks!) + $\mathcal{P}_2(C_7^{\boxtimes 2})$ achieves `3.303868` (`d=4`) and `3.317343` (`d=5`)** with HiGHS Farkas certs (`||stat||_inf <= 3.51e-14`)! | **`EXACT_NUMERICAL`** (dual-certified `HiGHS`) |
| **3D $C_7^{\boxtimes 3}$ slice diagnostic** | Classical $\alpha(C_7^{\boxtimes 3}) = 33$ alone forces `d=4`: `rho_max = 3.278276` (`M=115.50`), but `343*e1_3d(th) = 32.812 < 33` at `d=5`. Verified `d=5,6` `w3+w5` pseudo-moments already satisfy 3D signed-clique (`1.0000`), Fourier-PSD (`0.0000`), and GGR (`8.0000`), so new 3D leverage requires the **integral** gap `33 < 36.52`. | **`EXACT_NUMERICAL`** |
| **`compact_mix` $P_5(\rho)$ SDP** (`[36,75,52,68]`, `7,240` svec) | Reproduced `Alpha-D5` verbatim (`w>32 = 0.07769 / 0.07723`, `optimal`), finding `P2_dist = 1.268e-02` (`52×` `w3+w5`!). Adding exact 1-round $\mathcal{P}_2(C_7^{\boxtimes 2})$ (`P2_dist = 0.00e+00`) **collapsed `w>32` `10.6×–11.1×` at $\vartheta$ (`0.00735 / 0.00699`)** and **`34.0×–36.3×` at `3.31 / 3.30` (`0.00248 / 0.00247`)** — **CRITICAL AUDIT CATCH:** `terwilliger_sdp._build_objectives_and_linear_constraints` omits `p_hat >= 0`, so `compact_mix` (4/32 blocks) escaped exact $\mathcal{P}_2$ by driving **`b2` Fourier energy negative (`-0.0882` to `-0.0901`)**! With the 35 trivial `p_hat >= 0` rows restored, **full $B_5$ / `compact_mix` + $\mathcal{P}_2(C_7^{\boxtimes 2})$ is strictly infeasible at $\vartheta$ (`L1_viol = 2.437e-04`, `||stat||_inf = 7.38e-15`)**. | **`EXACT_NUMERICAL`** (critical `p_hat>=0` loophole found!) |

---

## 1. Exact 2D Facet-Product Slice Polytope $\mathcal{P}_2(C_7^{\boxtimes 2})$ (`PROVED`)

For any coordinate pair $S \subset \{1, \dots, d\}$ ($|S|=2$) and transverse basepoint $a \in \mathbb{Z}_q^{d-2}$, the transverse $(d-2)$-cube indicator
$$F_{S, a}(t) := \sum_{s' \in \{0,1\}^{d-2}} x_{(t, \, a - s')} \in \{0, 1\} \qquad (t \in \mathbb{Z}_q^2)$$
is an **exact independent set** of $C_q^{\boxtimes 2}$ for every independent set $I \subseteq C_q^{\boxtimes d}$. Averaging over $S$, $a$, shifts, and $B_2$ symmetries yields the 8-dimensional orbit-averaged 2-point vector `e_o = E[F(0) F(u_o)]` across `ORB7_COORDS = [(0,0), (0,2), (0,3), (1,2), (1,3), (2,2), (2,3), (3,3)]` with orbit multiplicities `[1, 4, 4, 8, 8, 4, 8, 4]` (edges `(0,1), (1,1)` vanish identically). Thus
$$e(F) \in \mathcal{P}_2(C_q^{\boxtimes 2}) := \operatorname{conv}\!\left\{e(I) : I \in \mathrm{IS}(C_q^{\boxtimes 2})\right\}.$$

- **`C_5^2` Calibration (`C_5^4` nonlinear keyed-flat, `M=25`):** `1,411` total IS, `17` unique 2-point integer vectors, unique `|I| = 5` vector `[5, 0, 20, 0]`. `C_5^4` keyed-flat has `25*e1 = 4.0000` and `L1_dist_to_P2(C_5^2) = 0.000e+00`.
- **`C_7^2` Exact Enumeration (`0.597s`):** **`1,796,859`** total IS (`|I|=0..10`: `1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980`), yielding **`3,185`** unique integer count vectors `n_o = 49 * mult_o * e_o` (by `|I|`: `1, 1, 7, 35, 153, 424, 818, 933, 636, 174, 3`). The **only `3` vectors at `|I| = 10`** are:
  - `[10, 10, 2, 30, 22, 4, 12, 10]`
  - `[10, 12, 0, 28, 24, 4, 12, 10]`
  - `[10, 10, 2, 32, 20, 2, 14, 10]`  
  (all have `n_02 + n_03 = 12` and `n_33 = 10` rigidly!).
- **2D `y^(2)`-space vs `F`-space:** The $10\times 10$ matrix mapping 2-point `F` correlations to 2-point $y^{(2)}_t = \sum_{s\in\{0,1\}^2} F(t-s)$ correlations has **`det = 1024 = 2^{10}`**, and its $10\times 8$ submatrix on non-edge orbits has **full column rank `8`**. Hence in 2-point space, the exact 2D `y^(2)`-polytope and `F`-polytope are **linearly isomorphic** (identical strength). By contrast, $d$-dimensional `y_v` (`y3_100`, `x0_y1my`, `x0_1my1my`) lives in degree 3 and couples transverse coordinates.
- **Unconditioned $\mathcal{P}_2$ vs conditioned-on-0 $\mathcal{P}_2^{(0)}$:** Unconditioned $\mathcal{P}_2$ retains the empty-slice nonnegativity constraint $p_\emptyset \ge 0$ (equivalently $\mathbb{E}_{\tilde\pi}[1/|I|] \le 1/(49 e_1)$) and strictly dominates $\mathcal{P}_2^{(0)}$ at `d=4` (`3.303629` vs `3.303830`) and `d=5` (`3.317343` vs `3.317471`).

### Real-Code Verification (All 0-Conflict Verified, `0.00e+00` Distance to $\mathcal{P}_2$)

| Code | $d$ | $M$ | $\rho$ | `49*e1 / 10` | `343*e1_3d / 33` | `L1_dist(P_2)` | `cut4` slack | `cut5` slack |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_d2_M9` | 2 | 9 | `3.00000` | `9.0000` | `31.500` | **`0.00e+00`** | — | — |
| `d4_M108` | 4 | 108 | `3.22371` | `8.8163` | `30.857` | **`0.00e+00`** | `+1.87559` | `+2.35438` |
| `d5_M367` | 5 | 367 | `3.25787` | `8.5598` | `29.959` | **`0.00e+00`** | `+2.29666` | `+2.64553` |
| `d6_M1118` | 6 | 1118 | `3.22161` | `7.4502` | `26.076` | **`0.00e+00`** | `+3.76608` | `+3.69340` |
| `d6_M1120` | 6 | 1120 | `3.22257` | `7.4636` | `26.122` | **`0.00e+00`** | `+3.72447` | `+3.62014` |
| `d7_M3686` | 7 | 3686 | `3.23227` | `7.0180` | `24.563` | **`0.00e+00`** | `+3.91936` | `+2.87713` |
| `d8_M12143` | 8 | 12143 | `3.23997` | `6.6057` | `23.120` | **`0.00e+00`** | `+4.40386` | `+2.89986` |

*(Also checked `d5_M367` directly against the pure-2pt `b0`-free + `p_hat>=0` + clique-RLT + $\mathcal{P}_2$ LP: `max_eq_err = 5.68e-14`, `min_ub_slack = +3.33e-16`.)*

---

## 2. Exact `d = 4..7` Scaling: `w3+w5` LP and Pure-2pt + `p_hat>=0` + $\mathcal{P}_2(C_7^{\boxtimes 2})$

### 2.1 All-Code Valid (`b0` Free) Maximum $\rho_{\max}(d)$ Table (`HiGHS`, `M = rho^d`)

*(Note: `+3D_a33` uses the classical external bound $\alpha(C_7^{\boxtimes 3}) = 33$.)*

| $d$ | $\vartheta^d$ | `w3+w5` base | `+1D` ($\Delta_5$ 2pt) | **`+2D_cond0`** | **`+2D_P2`** (w3+w5) | **`pure-2pt+P2`** (no w3+w5!) | `+1D+2D+3D_a33` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| **4** | `121.15` | `3.317667` (`121.15`) | `3.312141` (`120.35`) | `3.303830` (`119.14`) | **`3.303629` (`119.11`)** | **`3.303868` (`119.15`)** | **`3.278276` (`115.50`)** |
| **5** | `401.94` | `3.317667` (`401.94`) | `3.317667` (`401.94`) | `3.317471` (`401.82`) | **`3.317343` (`401.75`)** | **`3.317343` (`401.75`)** | `3.317343` (`401.75`) |
| **6** | `1333.51` | `3.317667` (`1333.51`) | `3.317667` (`1333.51`) | `3.317667` (`1333.51`) | `3.317667` (`1333.51`) | `3.317667` (`1333.51`) | `3.317667` (`1333.51`) |
| **7** | `4424.15` | `3.317667` (`4424.15`) | `3.317667` (`4424.15`) | `3.317667` (`4424.15`) | `3.317667` (`4424.15`) | `3.317667` (`4424.15`) | `3.317667` (`4424.15`) |

- **At `d = 4`:** Exact $\mathcal{P}_2(C_7^{\boxtimes 2})$ **beats full 19-block `P_4(vartheta)` Terwilliger (`M = 119.54`)** using only a **0.1-second 2-point LP** (`M = 119.15` pure-2pt, `119.11` with `w3+w5`)!
- **At `d = 5`:** Exact $\mathcal{P}_2(C_7^{\boxtimes 2})$ breaks **strictly below $\vartheta(C_7)$** (`3.317343`, `M = 401.75 < 401.94`) — identically in `w3+w5` and pure-2pt! Both `w3+w5` `b0` and `xp0` flip **infeasible** at `d=5, rho=vartheta`.
- **At `d = 6, 7`:** Exact $\mathcal{P}_2$ relaxes back to $\vartheta$ because $49 e_1^{(2D)}(\vartheta) = \frac{49}{4}(2\vartheta/7)^d$ drops from `9.890` (`d=4`) → `9.375` (`d=5`) → **`8.886` (`d=6`) → `8.423` (`d=7`)**, leaving enough empty-slice slack below `10`.

### 2.2 Dual-Certified `HiGHS` Farkas Certificates (Pure 2pt + `p_hat>=0` + Clique RLT + $\mathcal{P}_2(C_7^{\boxtimes 2})$)

| $d$ | $\rho$ | Mode | Base Feas (no $\mathcal{P}_2$) | `L1_viol` | `dual_LB` | `\|\|stat\|\|_inf` |
|---:|---:|---|---|---:|---:|---:|
| 4 | `3.317667` | `b0_free` | `True` | **`9.793774e-03`** | `9.793774e-03` | `3.51e-14` |
| 4 | `3.317667` | `eff_only (b0=0)` | `True` | **`9.793774e-03`** | `9.793774e-03` | `1.72e-15` |
| 5 | `3.317667` | `b0_free` | `True` | **`2.437183e-04`** | `2.437183e-04` | `2.71e-14` |
| 5 | `3.317667` | `eff_only (b0=0)` | `True` | **`2.437183e-04`** | `2.437183e-04` | `7.38e-15` |
| 5 | `3.310000` | `eff_only (b0=0)` | **`False`** | *(infeasible without $\mathcal{P}_2$)* | — | — |
| 5 | `3.300000` | `eff_only (b0=0)` | **`False`** | *(infeasible without $\mathcal{P}_2$)* | — | — |

### 2.3 Explicit Killing Facets on Integer Counts `n = [n_00, n_02, n_03, n_12, n_13, n_22, n_23, n_33]`

Verified `<= 1e-11` on **all `3,185` integer vectors** of $\mathcal{P}_2(C_7^{\boxtimes 2})$ and strictly positive slack on all real codes `d4_M108..d8_M12143` (minimum slack `+1.87559` / `+2.35438`):
- **`cut4` (`d=4`, `viol=+0.580657`):** `[1.0, 0.2996, -0.2996, 0.0315, -0.1498, -0.1280, 0.1498, 0.1160] @ n <= 13.409079` (tight on `[10,10,2,32,20,2,14,10]`, `[9,12,6,20,6,4,18,6]`, and the `3x3` grid `[9,24,12,0,0,16,16,4]`).
- **`cut5` (`d=5`, `viol=+0.039099`):** `[-1.0, 0.8185, -0.2845, 0.4093, -0.2998, -0.2218, -0.0311, 0.0620] @ n <= 4.457832`.

---

## 3. `compact_mix` $P_5(\rho)$ SDP (`[36, 75, 52, 68]`, `7,240` svec, `CLARABEL` + Ruiz-10)

All 11 $S_4$-accelerated `x0_1my1my` orbits and `1D A1` rows (`t24, b24, b25, xyy`) were unit-tested against `chunk2/alpha_yfield` at `d=3` (max error `2.78e-16`), verified nonnegative on `d5_M367` and `d5_M343_lin`, and DC-checked (`< 1e-11`). Exact $\mathcal{P}_2(C_7^{\boxtimes 2})$ was embedded in **1 round** via `ZeroConeT(9) + NonnegativeConeT(m_ub + 3185)` (`P2_dist = 0.00e+00`, `zero_res = 0.00e+00`).

*(Note: Under `eff_only=True` (`b0=0`), `Phi` obeys exact identity `(rho / vartheta)^5`: `0.988498` at `3.31` and `0.973656` at `3.30`.)*

| Run (`compact_mix`, 4/32 blks) | Obj | `Phi` | `E_edge` | **`w > 32`** | `max\|xh\|/M` | **`b2` shell** | `P2_dist` | `status` (`t`) | `deig` / `eq` / `gap` |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| `th_base` *(vs Alpha-D5)* | `minE` | `1.000000` | `7.6e-11` | **`0.07769`** | `0.2427` | `+0.2523` | `1.27e-02` | `optimal` (`436s`) | `1.7e-12` / `3.0e-12` / `1.1e-09` |
| `th_base` *(vs Alpha-D5)* | `maxPhi` | `1.000000` | `5.3e-11` | **`0.07723`** | `0.2421` | `+0.2510` | `1.26e-02` | `optimal` (`286s`) | `2.1e-12` / `3.6e-12` / `1.4e-09` |
| `th_2D_exact` *(no `p_hat>=0`!)* | `minE` | `1.000000` | `1.0e-09` | **`0.00735`** | `0.1785` | **`-0.0882`** | `0.00e+00` | `opt_inacc` (`574s`) | `1.6e-11` / `2.8e-11` / `1.0e-08` |
| `th_2D_exact` *(no `p_hat>=0`!)* | `maxPhi` | `1.000000` | `1.2e-09` | **`0.00773`** | `0.1813` | **`-0.0882`** | `0.00e+00` | `opt_inacc` (`379s`) | `3.0e-11` / `5.7e-11` / `2.0e-08` |
| `th_1D_2D_xyy_exact` *(no `p_hat>=0`!)* | `minE` | `1.000000` | `2.1e-08` | **`0.00699`** | `0.1780` | **`-0.0878`** | `0.00e+00` | `opt_inacc` (`640s`) | `8.0e-12` / `1.1e-09` / `6.5e-08` |
| `th_1D_2D_xyy_exact` *(no `p_hat>=0`!)* | `maxPhi` | `1.000000` | `6.2e-11` | **`0.00812`** | `0.1817` | **`-0.0901`** | `0.00e+00` | `optimal` (`954s`) | `1.4e-13` / `9.0e-12` / `5.7e-10` |
| `331_base` *(no `p_hat>=0`!)* | `minE` | `0.988498` | `1.0e-11` | **`0.08427`** | `0.2531` | `+0.2702` | `1.37e-02` | `optimal` (`367s`) | `1.1e-12` / `1.1e-12` / `4.3e-10` |
| `331_1D_2D_xyy_exact` *(no `p_hat>=0`!)* | `minE` | `0.988498` | `3.4e-12` | **`0.00248`** | `0.1880` | **`-0.0649`** | `0.00e+00` | `optimal` (`506s`) | `1.9e-13` / `8.9e-12` / `4.8e-10` |
| `331_1D_2D_xyy_exact` *(no `p_hat>=0`!)* | `maxPhi` | `0.988498` | `1.6e-10` | **`0.00254`** | `0.1889` | **`-0.0617`** | `0.00e+00` | `opt_inacc` (`630s`) | `2.0e-11` / `9.5e-10` / `5.6e-08` |
| `330_base` *(no `p_hat>=0`!)* | `minE` | `0.973656` | `1.0e-11` | **`0.08975`** | `0.2638` | `+0.2812` | `1.46e-02` | `optimal` (`284s`) | `5.9e-13` / `5.6e-13` / `2.2e-10` |
| `330_1D_2D_xyy_exact` *(no `p_hat>=0`!)* | `minE` | `0.973656` | `8.8e-10` | **`0.00247`** | `0.1884` | **`-0.0658`** | `0.00e+00` | `opt_inacc` (`697s`) | `5.3e-11` / `2.7e-09` / `1.5e-07` |
| `330_1D_2D_xyy_exact` *(no `p_hat>=0`!)* | `maxPhi` | `0.973656` | `3.7e-10` | **`0.00247`** | `0.1888` | **`-0.0645`** | `0.00e+00` | `opt_inacc` (`633s`) | `4.2e-11` / `1.7e-09` / `9.5e-08` |

### Critical Audit Finding on `compact_mix` (`b2 = -0.0882`)
1. `terwilliger_sdp._build_objectives_and_linear_constraints` **omits explicit `p_hat(xi) >= 0` inequalities**, relying on all 32 $B_5$ blocks' `M_1 >= 0`. Because `compact_mix` keeps only `4/32` blocks, imposing exact $\mathcal{P}_2(C_7^{\boxtimes 2})$ pushed `b2` Fourier energy negative (`-0.0882` to `-0.0901` at $\vartheta$, `-0.0617` to `-0.0658` at `3.31/3.30`)!
2. **Therefore, the `0.735% / 0.699% / 0.248%` `w > 32` values above are valid only on the `compact_mix` outer bracket WITHOUT `p_hat >= 0`, NOT on full $B_5$.**
3. **Once the 35 trivial `p_hat >= 0` rows are restored**, Section 2.2 proves by exact `HiGHS` Farkas certificate that:
   - **`P_5(vartheta)` (full $B_5$ OR `compact_mix` + `p_hat>=0`) + exact $\mathcal{P}_2(C_7^{\boxtimes 2})$ is strictly infeasible** (`L1_viol = 2.437e-04`, `||stat||_inf = 7.38e-15`)!
   - **All-code (`b0` free) `d=5` pure-2pt + `p_hat>=0` + $\mathcal{P}_2(C_7^{\boxtimes 2})$** allows `w > 32` in `[0.00000, 0.07471]` at `3.315`, `[0.00000, 0.10326]` at `3.310`, `[0.00000, 0.13669]` at `3.300`, and `[0.00000, 0.18375]` at `M=367` (`3.25787`).

---

## 4. Key Takeaways for Asymptotic $\Theta(C_7)$

1. **Exact $k$-D facet-product slice polytopes $\mathcal{P}_2(C_7^{\boxtimes k})$ obey a razor-sharp threshold cascade:**
   - $k = 1$ ($\Delta_5$): pinches `d=4` (`3.31214`), dies at `d=5`.
   - $k = 2$ ($\mathcal{P}_2(C_7^{\boxtimes 2})$): pinches `d=4` (**`3.30363`**, beating full `P_4` Terwilliger!) **and `d=5` (`3.31734 < vartheta`)**, dies at `d=6` (`49*e1` drops to `8.886/10`).
   - $k = 3$ ($\alpha(C_7^{\boxtimes 3}) = 33$): 1-pt bound alone pinches `d=4` (`3.27828`), leaves `d=5` at `32.812/33` (`99.4%`) and `d=6` at `31.102/33` (`94.2%`). **If a tractable integral 2-point inequality on $\mathrm{IS}(C_7^{\boxtimes 3})$ near `|I|=33` can be extracted (e.g. SAT/ILP/branch-and-bound extreme vectors at `|I|=32, 33`!), it is predicted to pinch `d=6` (and possibly `d=7`) strictly below $\vartheta(C_7)$ just as `|I|=10` did at `d=5`!**
2. **Always include explicit `p_hat >= 0` (35 single-nonzero rows) in any future $B_5$ subset SDP** (like `k_odd <= 1` or `top-3 + triv`), or omitted blocks leak negative `b2` Fourier energy.
3. **To beat $\vartheta(C_7)$ asymptotically as $d \to \infty$**, fixed-$k$ facet-product slices alone decay via $(2\vartheta/7)^d = 0.9479^d$; beating $\vartheta$ for *all* $d$ requires either $k = \Omega(d)$ (e.g. a scaling/inductive bound on $\mathcal{P}_2(C_7^{\boxtimes k})$), **or** coupling $\mathcal{P}_2$ with genuine degree-$\ge 3$ / DNN positivity across all transverse dimensions simultaneously.
