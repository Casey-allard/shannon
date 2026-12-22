# Team `Alpha-Anatomy` — Forensic Anatomy of the $P_4(3.30)$ Saturator $M^*$

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_anatomy/`
**Files:** [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_anatomy/script.py), [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_anatomy/results.json), `m_star_cache.npz` (exact extracted Fourier moment vectors `z_th_maxPhi`, `z_th_minE`, `z_330_maxPhi`, `z_330_minE`, `z_330_cut_r1`).
**Solver:** `CLARABEL` + 10-iteration symmetric Ruiz congruence equilibration (column diagonal $D_x$, linear-row diagonal $D_{r,\mathrm{lin}}$, and per-block PSD congruence $S_k = D_k^{-1} \tilde S_k D_k^{-1}$ preserving `PSDTriangleConeT`). All residuals, eigenvalues, and duality gaps audited in **unscaled original coordinates**.
**Evidence Scope:** Exact finite-$d$ dual-certified SDP computations and real-code moment checks (NOT an all-$d$ $\Theta(C_7)$ proof). Zero warnings under `-W error`.

---

## 1. Task A3 — Dual-Certified `cl=True` 3-Point Terwilliger SDP (`CLARABEL` + Ruiz-10)

| Problem | Vars | Blocks (max) | `sum_svec` | Objective | Value | `Phi_4` | `E_edge` | Status (it, s) | `min_dual_eig` | `max_eq_res` | `duality_gap` | Diff vs `w18` |
|---|---:|---:|---:|---|---:|---:|---:|---|---:|---:|---:|---:|
| $P_4(\vartheta)$ `cl=True` | 1,315 | 19 (44) | 5,367 | `max_Phi` | **0.9418443019** | 0.9418443019 | 0.0424787484 | `optimal` (23, 259.8s) | `+2.25e-13` | `4.61e-12` | `1.41e-10` | `8.61e-12` |
| $P_4(\vartheta)$ `cl=True` | 1,315 | 19 (44) | 5,367 | `min_E_edge` | **0.0422701090** | 0.9415096602 | 0.0422701090 | `optimal` (23, 200.9s) | `+5.82e-13` | `1.19e-11` | `3.65e-10` | `6.44e-11` |
| $P_4(3.30)$ `cl=True` | 3,668 | 19 (60) | 10,491 | `max_Phi` | **0.9999999960** | 0.9999999960 | `2.14e-09` | `optimal_inaccurate` (21, 1591.9s) | `+1.31e-10` | `1.86e-08` | `1.13e-07` | — |
| $P_4(3.30)$ `cl=True` | 3,668 | 19 (60) | 10,491 | `min_E_edge` | **0.0000000000** | 0.9989059452 | `2.79e-12` | `optimal` (22, 1387.4s) | `+1.76e-13` | `4.61e-11` | `2.82e-10` | — |
| $P_4(3.30)$ `+39 cuts` | 3,668 | 19 (60) | 10,491 | `max_Phi` | **0.9999999608** | 0.9999999608 | `1.84e-08` | `optimal_inaccurate` (23, 1373.1s) | `+8.01e-10` | `1.19e-07` | `7.33e-07` | — |

**Exact real-code SDP embedding verification** (directly plugging exact $B_4$-symmetrized Fourier moment vectors of real codes into `A_m0, A_m1, A_ub_2pt` at $\rho = M^{1/4}$):
- `d4_M108.txt` ($\rho = 3.223710$): `lin_slack = -6.11e-16`, `L(x_0)_min = -2.87e-17`, `L(1-y_0)_min = -5.62e-18`, ranks `(485, 502) / 507`.
- `M103_grown_min_max` ($\rho = 3.185733$): `lin_slack = -6.66e-16`, `L(x_0)_min = -2.31e-17`, `L(1-y_0)_min = -3.07e-18`, ranks `(485, 502) / 507`.

---

## 2. Task A4 — Side-by-Side Forensic Anatomy of $M^*$ vs Real Codes

*(Normalization: $c = \sigma / N$, $p(u) = \mathbb{E}[x_0 x_u]/c$, $s(0,u,v) = \mathbb{E}[x_0 x_u x_v]/c$, $y_v = \sum_{s \in \{0,1\}^4} x_{v-s}$, $\hat p(\xi) = \mathbb{E}[|\hat x(\xi)|^2]/\sigma$. All real codes verified 0-conflict.)*

### 2.1 Global Scalars, Fourier Shells, and $2^d$-Cube Marginals

| Metric | $M^*$ (`3.30 max_Phi`) | $M^*$ (`3.30 min_E`) | `M=108` (`seeds`) | `M=103` (flat) | `C_5^4` keyed-flat (`M=25`) |
|---|---:|---:|---:|---:|---:|
| $\rho = \sigma^{1/4}$ | `3.3000` | `3.3000` | `3.2237` | `3.1857` | `2.2361` |
| `Phi_4` / `Psi_4` / `E_edge` | `1.0000` / `1.0000` / `2.1e-9` | `0.9989` / `0.9989` / `2.8e-12` | `1.0000` / `1.0000` / `0` | `1.0000` / `1.0000` / `0` | `1.0000` / `1.0000` / `0` |
| `max\|xhat\|/M` (eff.) | **`0.1730`** | **`0.1730`** | `0.6846` | `0.2690` | `1.0000` |
| `E_add / M^3` | `0.0626` | `0.0626` | `0.1984` | `0.0650` | `0.3600` |
| Fourier `b0` (nz) frac | **`0.0156`** | `0.0150` | `0.0693` | `0.0716` | `0.0000` |
| Fourier `b1` frac | **`0.7527`** | `0.7576` | `0.6342` | `0.6111` | `0.4667` |
| Fourier `b2 / b3 / b4` | `0.1420 / 0.0822 / 0.0076` | `0.1387 / 0.0814 / 0.0075` | `0.2413 / 0.0522 / 0.0029` | `0.2298 / 0.0798 / 0.0077` | `0.4000 / 0.1333 / 0.0000` |
| $\mathbb{E}[y_0]$ / $\Pr[y_0 = 0]$ | `0.7903 / 0.2097` | `0.7903 / 0.2097` | `0.7197 / 0.2803` | `0.6864 / 0.3136` | `0.6400 / 0.3600` |
| $\mathrm{Var}(y_0)$ / `skew(y_0)` | `0.1657 / -1.4261` | `0.1649 / -1.4221` | `0.2017 / -0.9783` | `0.2153 / -0.8034` | `0.2304 / -0.5833` |
| `y` Boolean defects (`def2, def3`) | `-1.5e-9, -1.8e-9` | `-8.7e-4, -1.0e-3` | `0, 0` | `0, 0` | `0, 0` |
| `corr(y_0, y_v)` at `(0,0,0,1)` | `+0.1853` | — | `+0.2490` | `+0.2841` | — |
| `corr(y_0, y_v)` at `(0,0,0,2)` | **`+0.0560`** | — | `-0.0189` | `-0.0182` | — |
| `corr(y_0, y_v)` at `(0,0,0,3)` | **`-0.1428`** | — | `-0.0855` | `-0.0695` | — |
| `s` $\ell_2^2$ / `valid max s` | **`67.84 / 0.0131`** | `68.08 / —` | `765.74 / 0.3981` | `142.16 / 0.0680` | `145.00 / —` |
| `L(x_0), L(1-y_0), L(1-x_0)` rk / 507 | `480, 502, 506` | `481, 505, 507` | `485, 502, 506` | `485, 502, 506` | — |
| Forbidden edge-3pt `max\|s\|` | **`6.89e-8`** (`0` > `1e-7`) | `4.24e-5` | `0` | `0` | `0` |

**Key structural takeaway:** At the 2-point and PSD-rank level, $M^*$ looks *remarkably code-like*: zero forbidden edge-3pt defects (`6.89e-8`), Boolean `y` marginals to order 3 (`def3 = -1.8e-9`), near-identical block ranks `(480, 502, 506)/507`, and `E_add/M^3 = 0.0626` matching flat `M=103` (`0.0650`). Its telltale 2-point anomalies are **4.5× lower `b0` energy (`1.56%` vs `7.0%`)**, **ultra-flat spectrum (`max|xhat|/M = 0.1730` vs `0.2690`)**, and **wild single-axis `y` correlation oscillation (`+0.185, +0.056, -0.143`)**.

### 2.2 Exact Global `{0,1}` Boolean Discrepancy Table (Normalized by `/ c`)

Every real code (`M=108`, `M=103`, `M=108_rig`, and `C_5^4` nonlinear keyed-flat) satisfies **every** inequality below to machine epsilon (`>= -1.4e-14`).

| Inequality (`>= 0`, all `/ c`) | $M^*$ (`max_Phi`) | $M^*$ (`min_E`) | $M^*$ after 39 cuts | `M=108` / `M=103` / `C_5^4` | Worst witness in $M^*$ (`max_Phi`) |
|---|---:|---:|---:|---:|---|
| **`y3_100`: $\mathbb{E}[y_0 (1-y_u)(1-y_v)]$** | **`-0.071414`** (16 pairs, **1 orbit!**) | `-0.064172` | `-0.000015` | `0.0 / 0.0 / 0.0` | `u=(0,0,0,1), v=(0,0,0,5)` |
| **`x0_y1my`: $\mathbb{E}[x_0 y_u (1-y_v)]$** | **`-0.020178`** (64 pairs, 8 orbits) | `-0.019931` | `-0.000005` | `0.0 / 0.0 / 0.0` | `u=(0,0,0,4), v=(0,0,0,3 or 5)` |
| **`x0_1my1my`: $\mathbb{E}[x_0 (1-y_u)(1-y_v)]$** | **`-0.012191`** (3,136 pairs, 164 orbits) | `-0.012048` | **`-0.007572`** | `0.0 / 0.0 / 0.0` | `u=(1,1,1,3), v=(2,2,2,3)` |
| **`clq3_pos`: $\mathbb{E}[x_0 x_v (1-y_w)]$** | **`-0.009443`** (5,207 pairs, **34 orbits**) | `-0.009499` | **`-0.003844`** (5,341 pairs) | `0.0 / 0.0 / 0.0` | `v=(1,1,1,3), w=(1,1,1,6)` |
| **`t_ge_0`: $\mathbb{E}[x_0 x_v x_w]$** | **`-0.003564`** (**305,352** neg. triples) | `-0.003577` | **`-0.003294`** (**364,080**) | `0.0 / 0.0 / 0.0` | `u=(5,3,0,0), v=(1,2,0,0)` |
| `t_le_p`: $\mathbb{E}[x_0 x_u (1-x_v)]$ | `-0.000000` | `-0.000128` | `-0.000000` | `0.0 / 0.0 / 0.0` | — |
| `rlt_11x`: $\mathbb{E}[(1-x_0)(1-x_u) x_v]$ | `-0.000000` | `+0.000282` | `-0.000000` | `0.0 / 0.0 / 0.0` | — |
| `clq3_neg`: $\mathbb{E}[(1-x_0) x_v (1-y_w)]$ | `-0.000000` | `+0.000013` | `-0.000001` | `0.0 / 0.0 / 0.0` | — |
| `clq3_lo`: $\mathbb{E}[x_0 x_v y_w]$ | `-0.000000` | `-0.000298` | `-0.000001` | `0.0 / 0.0 / 0.0` | — |
| `y3_111`: $\mathbb{E}[(1-y_0)(1-y_u)(1-y_v)]$ | `+0.004851` | `+0.004730` | `+0.016634` | `0.0 / +0.301 / +0.0` | `u=(6,0,1,1), v=(0,1,6,6)` |

### 2.3 Dimension-Scaling Sweep ($d = 1 \to 4$) & Exact Cut Ablation ($d = 1 \to 3$)

**`max_Phi` violation scaling across $d=1..3$ (`cl=True`, `CLARABEL` + Ruiz-10):**
| $C_7^d(\rho)$ | `Phi` | `E_edge` | `t_ge_0` | `clq3_pos` | `x0_y1my` | `x0_1my1my` | `y3_100` | `y3_111` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_7^1(\vartheta)$ | 0.502863 | 0.447905 | `+0.20619` | `+0.01464` | `+0.03628` | `-0.00003` | `+0.00042` | `-0.00010` |
| $C_7^1(3.30)$ | 0.535749 | 0.418275 | `+0.18709` | `+0.01079` | `+0.02734` | `-0.00017` | `-0.00023` | `-0.00013` |
| $C_7^2(\vartheta)$ | 0.595055 | 0.336288 | `-0.00607` | `-0.00723` | `+0.02366` | `-0.00241` | `+0.00076` | `-0.00246` |
| $C_7^2(3.30)$ | 0.689558 | 0.261084 | `-0.01171` | `-0.01793` | `+0.00903` | `-0.00883` | `-0.00383` | `-0.00642` |
| $C_7^3(\vartheta)$ | 0.794832 | 0.159611 | `-0.01008` | `-0.01942` | `+0.00969` | `-0.00968` | `+0.00937` | `-0.01158` |
| $C_7^3(3.30)$ | 0.910434 | 0.069047 | `-0.00965` | `-0.01492` | **`-0.00104`** | `-0.00969` | `+0.00196` | `-0.01751` |
| $C_7^4(3.30)$ | 1.000000 | `2.1e-9` | `-0.00356` | `-0.00944` | **`-0.02018`** | **`-0.01219`** | **`-0.07141`** | `+0.00485` |

**Sharp `min_E_edge` single-round cut ablation ($d=1..3$, `CLARABEL` + Ruiz-10, `C_5^2` null control passes with 0 violations):**
| Graph | `cl=True` base | `+phys3` only | `+clq3` only | **`+y3_111` only** | **`+all` (1 rd)** | Exact / Notes |
|---|---:|---:|---:|---:|---:|---|
| `C_5^2(sqrt5)` | `0.000000` | `0.000000` (0) | `0.000000` (0) | `0.000000` (0) | `0.000000` | Calibration null control |
| `C_7^1(vartheta)` | `0.447905` | `0.447905` (0) | `0.447905` (0) | **`0.454601`** (2) | `0.454601` | Closes 67% of gap to `0.457908` |
| `C_7^2(vartheta)` | `0.336252` | `0.361698` (3) | `0.355365` (7) | **`0.368651`** (15) | **`0.389324`** (25) | 3-rd: `0.389580` (`maxPhi: 0.595->0.533`) |
| `C_7^2(3.30)` | `0.260420` | `0.274246` (4) | `0.265885` (19) | **`0.272956`** (17) | **`0.286258`** (48) | 3-rd: `0.286979` (`maxPhi: 0.690->0.656`) |
| `C_7^3(vartheta)` | `0.159189` | `0.192459` (26) | **`0.199363`** (29) | `0.183553` (18) | **`0.226888`** (73) | `maxPhi: 0.794->0.706` |
| `C_7^3(3.30)` | `0.068815` | `0.088944` (35) | **`0.093857`** (29) | `0.074649` (24) | **`0.104294`** (88) | `1.52×` jump; `optimal`, `14.2s` |

### 2.4 Honest Cutting-Plane Verdict at $P_4(3.30)$
Adding the `39` sharpest violated cuts (`t_ge_0`: 10, `clq3_pos`: 10, `y3_100`: 1, `x0_y1my`: 8, `x0_1my1my`: 10) to `P_4(3.30)` completely extinguished **`y3_100`** (`-0.0714 -> -1.5e-5`) and **`x0_y1my`** (`-0.0202 -> -5.0e-6`), **but did NOT drop `max_Phi(3.30)` below `1.0`** (`0.9999999608`, `E_edge = 1.84e-08`). Instead, the pseudo-moment rotated inside the `Phi=1` face, leaving `5,341` violated `clq3_pos` pairs (`-0.00384`, 34 orbits), `364,080` negative `t_ge_0` triples (`-0.00329`), and `x0_1my1my` (`-0.00757`). Breaking `P_4(3.30)` below `1.0` requires either substantially more active cuts (or a structured matrix/global axiom rather than 39 sparse Fourier cuts).

---

## 3. Three Exact Candidate Global-in-$d$ Axioms for Chunk 2

Each axiom below holds with **exact equality/nonnegativity for every independent set in every $C_q^{\boxtimes d}$** (verified to `<= 1.4e-14` on `M=108`, `M=103`, `M=108_rig`, and `C_5^4` nonlinear keyed-flat), and is **strictly violated by $M^*$**:

1. **Axiom A1 — Single-Axis Cube-Facet Exclusion (`y3_100` & `x0_y1my`):**
   For every coordinate axis $j \in \{1, \dots, d\}$, where $y_v = \sum_{s \in \{0,1\}^d} x_{v-s} \in \{0,1\}$:
   $$\mathbb{E}\!\left[y_0 (1 - y_{e_j})(1 - y_{-2 e_j})\right] \ge 0, \qquad \mathbb{E}\!\left[x_0 y_{-3 e_j}(1 - y_{(-3 \pm 1) e_j})\right] \ge 0.$$
   - **Why global & sharp:** Both are single $B_d$-invariant orbits at **every** $d \ge 1$! They capture the 1D fiber fact that $y_0 (1 - y_{e_j}) = \mathbf{1}_{C \cap F_j^-}$ is a $(d-1)$-dimensional facet indicator. Violated by **`-0.071414`** (`y3_100`, 20× larger than `t_ge_0`!) and **`-0.020178`** (`x0_y1my`) in $M^*$. Notice `x0_y1my` flips negative precisely at $d=3$ (`-0.00104`) and explodes 20× at $d=4$ (`-0.02018`).
   - **Chunk 2 lever:** Lift to a **2-point / 3-point facet-pair PSD or $k$-step 1D Markov transfer inequality** on the $(d-1)$-cube facet indicators $F_j^-(t) = y_{t e_j}(1 - y_{(t+1) e_j})$ — in particular, a single coordinate fiber of length 7 carries a `C_7` constraint coupled across all $d-1$ transverse coordinates simultaneously!

2. **Axiom A2 — Cube-Variable 3-Point Boolean RLT (`y3_111` & `x0_1my1my`):**
   For all $u, v \in \mathbb{Z}_q^d$:
   $$\mathbb{E}\!\left[(1 - y_0)(1 - y_u)(1 - y_v)\right] \ge 0, \qquad \mathbb{E}\!\left[x_0 (1 - y_u)(1 - y_v)\right] \ge 0.$$
   - **Why global & sharp:** Exact **Bonferroni 3-cube union bound** $\Pr[y_0 \lor y_u \lor y_v] \le 1$, valid purely because $y_v \in \{0, 1\}$. `y3_111` alone closes **67% of the `C_7^1(vartheta)` gap** (`0.4479 -> 0.4546`), adds `+0.0324` on `C_7^2(vartheta)`, and `+0.0244` on `C_7^3(vartheta)`, stacking additively with `phys3 + clq3`. `x0_1my1my` grows **monotonically** negative across $d = 1, 2, 3, 4$ (`-0.00017 -> -0.00883 -> -0.00969 -> -0.01219`).
   - **Chunk 2 lever:** Generalize from 3 cubes to a **degree-$2$ $y$-moment / maximum-entropy or Lovász-theta inequality directly on the cube-indicator field $y \in \{0,1\}^{\mathbb{Z}_7^d}$** (where the forbidden overlaps of $Q_0$ and $Q_v$ are encoded in $\hat y(\xi) = \hat x(\xi) \prod_j (1 + e^{-2\pi i \xi_j / 7})$).

3. **Axiom A3 — Simultaneous Pair-Cube Localizer / Conditional Cube Capacity (`clq3_pos` + `t_ge_0`):**
   For all $v, w \in \mathbb{Z}_q^d$:
   $$\mathbb{E}\!\left[x_0 x_v (1 - y_w)\right] \ge 0 \quad \text{and} \quad \mathbb{E}\!\left[x_0 x_v x_w\right] \ge 0.$$
   - **Why global & sharp:** Strongest single additive cut family at $d=3$ (`+0.0402` on `vartheta`, `+0.0250` on `3.30`) and **broadest** violation surface in $M^*$ (`5,207` violated `(v, w)` pairs across `34/35` orbits, and `305,352` negative ordered triples). In fact, when 39 cuts eliminated A1, `M*` escaped strictly through A3 (`clq3_pos` rotated onto `5,341` pairs, `t_ge_0` onto `364,080` triples).
   - **Chunk 2 lever:** Notice `y_w` is *already* in `L(1-y_0)`, so the missing positivity is specifically the **entrywise nonnegativity** of the doubly-conditioned moment $x_0 x_v \ge 0$ against $(1 - y_w) \ge 0$ — i.e., **copositive / nonnegative-cone strengthening** of the Terwilliger block matrix $L(x_0) \odot L(1-y_0)$ (or full `clq3` enforced directly in the physical representation rather than dense Fourier cuts).
