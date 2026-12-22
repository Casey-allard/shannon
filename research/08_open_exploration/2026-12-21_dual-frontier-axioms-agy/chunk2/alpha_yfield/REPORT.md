# Team `Alpha-YField` — Chunk 2 Report: Global $y$-Field Localizers, All-Orbit Axioms A1–A3, and Fiber Scaling

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_yfield/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_yfield/script.py) (runnable with `--phase a2_1|a2_2|a2_3|all`, zero warnings under `-W error`)
- [`p4_all_orbit_test.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_yfield/p4_all_orbit_test.py) (focused non-redundant `P_4(3.30)` `A1+A2+A3` large-batch SDP test)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_yfield/results.json), [`p4_results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk2/alpha_yfield/p4_results.json), `z_330_a1a2a3.npz`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (zero warnings across all phases).  
**Evidence Scope:** Exact algebraic Sylvester-congruence theorem (`PROVED`), dual-certified finite-$d$ SDP computations (`CLARABEL` + 10-iter symmetric Ruiz congruence, audited in unscaled coordinates), exact `d=1..8` real-code fiber marginals, and `w3+w5` LP scaling checks. NOT an all-$d$ $\Theta(C_7)$ proof.

---

## Executive Summary

| Micro-Problem | Core Result | Verdict |
|---|---|---|
| **Task A2-1** ($y$-field PSD localizers vs. `L_x(x_0), L_x(1-y_0)`) | **Proved exact Sylvester congruence:** all 4 matrices $L_y(y_0), L_y(1-y_0), L_{1-y}(y_0), L_{1-y}(1-y_0)$ are **100% algebraically implied** by $L_x(x_0)\succeq 0$ and $L_x(1-y_0)\succeq 0$ (verified to `<= 1.35e-13` across real codes & $M^*$). The genuinely independent cone is **entrywise nonnegativity** (**DNN = PSD $\cap \mathbb{R}_+$**), NOT $y$-field PSD. | **`PROVED` (redundancy)** + **`EXACT_NUMERICAL`** |
| **Task A2-2** (All-orbit `A1+A2+A3` SDP on `C_5^2, C_7^1..C_7^3` & `P_4(3.30)`) | Calibration `C_5^2(sqrt(5)) = 0.000000 / 1.000000` exact. Converged all-orbit `A2+A3` (`worst <= 8.2e-6`) lifts `C_7^3(vartheta)` `0.1592 → 0.2350` (`max_Phi: 0.7948 → 0.6959`) and `C_7^3(3.30)` `0.0688 → 0.1168` (`1.70×` base, beating Chunk 1's `0.1043`). Single row `A1_p1` dual-certifies `P_3(3.29)` (`max_p1 = -0.1424`) and `P_3(3.30)` (`max_p1 = -0.3272`) **infeasible**. On `P_4(3.30)`, 193 non-redundant `A1+A2+A3` cuts extinguish `A1` (`-4e-6`), cut `x0_1my1my` (`-0.0022`) & `clq3_pos` (`-0.0019`), **but mass rotates into `t_ge_0` (`-0.0036 → -0.0049`, `414,336` neg. triples!)**, leaving `max_Phi = 0.9999999908`. | **`EXACT_NUMERICAL`** (bug fixed: `(1-u_j)` $y$-symmetry!) |
| **Task A2-3** (1D length-7 fiber transfer scaling `d=1..8` & `w3+w5`) | Formulated exact 10-row `A1` as $\Delta_5(\mathrm{IS}(C_7)) \times \Delta_5(\mathrm{IS}(P_4)\mid x_0=1)$. On real records `d=4..8`, `e1 = (1/2)(2\rho/7)^d` decays at `~0.926^d` (NOT `(3/7)^d`), while **conditioned** margins `y3_100/e1` (`0.089..0.170`) and `x0_y1my/c` (`0.251..0.294`) stay **$\Theta(1)$** (and `y3_100/c` grows `0.71 → 12.88`). On `w3+w5`, the 2-pt projection of $\Delta_5$ pinches `d=4` strictly below $\vartheta$ (`3.31214`, `M=120.35`), then **relaxes back to $\vartheta$ at $d \ge 5$**. | **`PROVED` (exact 1D polytope)** + **`EXACT_NUMERICAL`** |

---

## 1. Task A2-1 — Exact Linear-Congruence Redundancy Proof for $y$-Field PSD Localizers

Let $y_u = \sum_{s \in \{0,1\}^d} x_{u-s} = (Cx)_u$, where $C \in \{0,1\}^{N \times N}$ is the circulant cube-convolution matrix with eigenvalues $f_{\mathrm{cube}}(\xi) = \prod_{j=1}^d (1 + e^{-2\pi i \xi_j/q})$. For every odd $q$, $f_{\mathrm{cube}}(\xi) \neq 0$ identically (on $C_7^4$, $\min_\xi |f_{\mathrm{cube}}(\xi)| = 0.039229 > 0$), so $C$ is **invertible**.

Under translation invariance and the exact $\xi=0$ sum rule $\mathbf{1}^T x = \sigma$ (so $1 = \frac{1}{\sigma}\mathbf{1}^T x$ inside every localizer), define $A_{1-y} := \frac{1}{\sigma}\mathbf{1}\mathbf{1}^T - C$ and shift matrices $(S_{-s} v)_u = v_{u+s}$. Then **identically**:
1. $L_x(y_0) = \sum_{s \in \{0,1\}^d} S_{-s}\, L_x(x_0)\, S_{-s}^T$ (positive sum of $2^d$ congruent copies of $L_x(x_0)$),
2. $L_y(y_0) = C\, L_x(y_0)\, C^T$,
3. $L_y(1 - y_0) = C\, L_x(1 - y_0)\, C^T$,
4. $L_{1-y}(y_0) = A_{1-y}\, L_x(y_0)\, A_{1-y}^T$,
5. $L_{1-y}(1 - y_0) = A_{1-y}\, L_x(1 - y_0)\, A_{1-y}^T$.

By Sylvester's law of inertia, `L_x(x_0) >= 0` and `L_x(1-y_0) >= 0` **strictly imply** PSDness of all four $y$-field localizers (with exact equality of ranks `rk(L_x(1-y0)) = rk(L_y(1-y0)) = rk(L_1my(1-y0))` and `rk(L_y(y0)) = rk(L_1my(y0))`). All 4 congruence identities preserve both Fourier diagonalization and `eff_only` subspaces.

### Verification Table (Real Codes & Cached `P_4(3.30)` Saturators $M^*$)

| Vector | `max_cong_err` | `L_x(x0)` min eig / min entry / rk | `L_x(1-y0)` min eig / min entry / rk | `L_y(y0)` min eig / rk | `L_y(1-y0)` min eig / rk | `L_1my(y0)` min eig / **min entry** | `L_1my(1-y0)` min eig / min entry |
|---|---:|---|---|---|---|---|---|
| `C5_4_kf` (`M=25`) | `5.86e-14` | `-2.0e-15` / `+0.000` / `5` | `-6.1e-15` / `-0.000` / `41` | `-1.9e-12` / `80` | `-7.3e-13` / `41` | `-4.6e-13` / `-0.000000` | `-3.8e-13` / `+0.200000` |
| `M108` (`d=4`) | `4.88e-14` | `-1.9e-15` / `+0.000` / `108` | `-5.5e-15` / `-0.000` / `673` | `-4.9e-13` / `1728` | `-7.7e-13` / `673` | `-2.5e-13` / `-0.000000` | `-7.1e-13` / `-0.000000` |
| `M103` (`d=4`) | `9.41e-14` | `-5.1e-15` / `+0.000` / `103` | `-3.7e-15` / `-0.000` / `753` | `-2.3e-12` / `1648` | `-7.2e-13` / `753` | `-3.5e-13` / `-0.000000` | `-7.3e-13` / `+0.300971` |
| `z_330_maxPhi` | `8.32e-14` | `-8.3e-10` / **`-0.003564`** / `2320` | `+3.9e-10` / **`-0.009443`** / `2385` | `+2.3e-08` / `2400` | `+1.9e-11` / `2385` | `+2.3e-08` / **`-0.071414`** | `+1.9e-11` / `+0.004851` |
| `z_330_cut_r1` | `1.35e-13` | `-8.9e-11` / **`-0.003294`** / `2320` | `+5.5e-10` / **`-0.003844`** / `2385` | `+2.7e-07` / `2400` | `+1.7e-10` / `2385` | `+2.7e-07` / **`-0.000015`** | `+1.7e-10` / `+0.016634` |

*(Ranks on real codes obey exact identities `rk(L_x(x0)) = M`, `rk(L_y(y0)) = 2^d M`, `rk(L_x(1-y0)) = N - 2^d M` for `M=108, 103`, and `5, 80, 41` on `C_5^4` keyed-flat. In $M^*$, **every** $y$-field PSD localizer is strictly PSD (`min_eig >= +1.88e-11`), while its **entrywise** entries are massively negative — proving the independent cone is **entrywise nonnegativity** (DNN = PSD $\cap \mathbb{R}_+$)!)*

---

## 2. Task A2-2 — All-Orbit Axiom A1 + A2 + A3 SDP (`CLARABEL` + Ruiz-10)

### 2.1 Exact Symmetry Fix Discovered
In `y_u = sum_{s in {0,1}^d} x_{u-s}`, the cube $Q_0 = \{0, -1\}^d$ is centered at $(-1/2, \dots, -1/2)$, NOT $0$. Therefore, coordinate sign-flip fixing $x_0$ maps:
- vertex $x_v \mapsto x_{-v}$ ($v_j \mapsto -v_j \bmod q$),
- cube $y_u \mapsto y_{1 - u}$ ($u_j \mapsto (1 - u_j) \bmod q$)!

(By contrast, pure `y3_*` triples have all three cubes centered at $-1/2$, so standard $u_j \mapsto -u_j$ applies.) Fixing this in `AllOrbitCutBuilder` (`bd_table_y`) eliminated all orbit collisions and made every $d=1..3$ cutting-plane solve converge to **`worst >= -8.2e-6`** (typically `+0.00e+00`) in 1–5 rounds! Also note: **`x0_y1my` in $M^*$ collapses to `1` exact orbit** (not 8 as appeared before the `(1-u_j)` fix!).

### 2.2 Converged All-Orbit Results on `C_5^2, C_7^1, C_7^2, C_7^3`

*(Columns show `valid_ne` = non-edge triples only in `A3`, vs. `all3` = `nontriv` including forbidden edge-3pt triples — exact match to `chunk1/alpha_anatomy`! All `C_5^2` checks pass at `0.000000 / 1.000000` with `0` cuts needed.)*

| Problem (`vars`) | `BASE` `minE` / `maxPhi` | `+A2` (`minE` / `maxPhi`) | `+A3` (`valid_ne`) | **`+A2+A3` (`valid_ne`)** | **`+A2+A3` (`all3` incl. edge-3pt)** | `C7` Chunk 1 ref |
|---|---:|---:|---:|---:|---:|---:|
| `C_5^2(sqrt5)` (`24`) | `0.000000` / `1.000000` | `0.000000` / `1.000000` (`0c`) | `0.000000` / `1.000000` (`0c`) | **`0.000000` / `1.000000`** | **`0.000000` / `1.000000`** | `0.000000` |
| `C_7^1(vartheta)` (`1`) | `0.447905` / `0.502863` | `0.454601` / `0.495431` (`3c`) | `0.447905` / `0.502863` (`0c`) | `0.454601` / `0.495431` (`3c`) | — | `0.454601` |
| `C_7^1(3.30)` (`7`) | `0.418275` / `0.535749` | `0.418755` / `0.535217` (`16c`) | `0.418275` / `0.535749` (`0c`) | `0.418755` / `0.535217` (`16c`) | — | — |
| `C_7^2(vartheta)` (`11`) | `0.336252` / `0.595055` | `0.368651` / `0.552989` (`29c`) | `0.360992` / `0.566502` (`11c`) | `0.383068` / `0.539064` (`40c`) | **`0.389580` / `0.532567`** (`41c`) | `0.389580` (3-rd) |
| `C_7^2(3.30)` (`72`) | `0.260420` / `0.689558` | `0.284773` / `0.659238` (`61c`) | `0.265914` / `0.681166` (`27c`) | `0.285696` / `0.657739` (`86c`) | **`0.294284` / `0.647690`** (`90c`) | `0.286979` (3-rd) |
| `C_7^3(vartheta)` (`136`) | `0.159189` / `0.794832` | `0.191147` / `0.749917` (`68c`) | `0.224636` / `0.710780` (`135c`) | `0.228518` / `0.704794` (`190c`) | **`0.234972` / `0.695867`** (`216c`) | `0.226888` (1-rd) |
| `C_7^3(3.30)` (`563`) | `0.068815` / `0.910434` | `0.089082` / `0.883188` (`100c`) | `0.105705` / `0.862203` (`212c`) | `0.111951` / `0.854142` (`273c`) | **`0.116782` / `0.847717`** (`319c`) | `0.104294` (1-rd) |

*Notable receipts:* `C_7^3(3.30)` `all3` `min_E_edge = 0.116782` (`optimal_inaccurate`, `319` cuts, `worst = -6.45e-08`, `deig = +1.6e-10`, `eq = 8.7e-09`, `gap = 1.2e-07`, **`1.70×` base!**). `C_7^2(vartheta)` `all3` reproduces Chunk 1's `0.389580` to 6 decimal places.

### 2.3 Exact 10-Row Axiom A1 (`Delta_5(IS(C_7))` + `Delta_5(IS(P_4)|x_0=1)`) on `C_7^3` and `M*`
Using the facet indicator $F_j(t) = \sum_{s' \in \{0,1\}^{d-1}} x_{t e_j - s'} \in \{0,1\}$ (an exact independent set in $C_7$, since $F_j(t)F_j(t+1)=0$ and $y_{t e_j} = F_j(t) + F_j(t-1)$), the entire 1D fiber distribution lives on the **5-vertex simplex $\Delta_5(\mathrm{IS}(C_7))$** (orbits `p0, p1, p2a, p2b, p3`), and conditioned on $x_0 = 1$ (forcing $F_j(0)=1, F_j(\pm 1)=0$) the remaining $\{2,3,4,5\}$ form $P_4$ with 5 reflection orbits $\Delta_5(\mathrm{IS}(P_4)|x_0=1)$ (`q0, q2, q3, q24, q25`). Exact identities (corrected from initial typo):
- `y3_100`: $\mathbb{E}[y_0(1-y_{e_j})(1-y_{-2e_j})] = \mathbb{E}[F(-1)(1-F(1))(1-F(4))] = e_1 - 2e_2 + t_{24} = \frac{1}{7}(p_1 + 2p_{2b})$,
- `x0_y1my`: $\mathbb{E}[x_0 y_{4e_j}(1-y_{3e_j})] = c\,(a_3 - b_{24}) = \frac{c}{2}(q_3 + q_{24})$.

**Dual-certified `C_7^3` `A1_p1` threshold sweep (`CLARABEL`, `status=Solved` on every `max_p1` LP/SDP):**

| $\rho$ (`M = rho^3`) | `BASE minE` | `A1_p1` on base | **`max A1_p1` over `P_3(rho)`** | `status` | `+A1` |
|---:|---:|---:|---:|---|---|
| `3.25` (`34.33`) | `0.000000` | `+0.0618` | **`+0.20001`** | `Solved` | `optimal` |
| `3.26` (`34.65`) | `0.000000` | `+0.0639` | **`+0.16716`** | `Solved` | `optimal` |
| `3.27` (`34.97`) | `0.000000` | `+0.0581` | **`+0.12012`** | `Solved` | `optimal` |
| `3.28` (`35.29`) | `0.011551` | `-0.0260` | **`+0.01092`** | `Solved` | `numericalerror` |
| **`3.29` (`35.61`)** | `0.037424` | `-0.1850` | **`-0.14243`** | **`Solved`** | **strictly infeasible** |
| **`3.30` (`35.94`)** | `0.068815` | `-0.3715` | **`-0.32716`** | **`Solved`** | **strictly infeasible** |

On **`P_4(3.30)`**, however, evaluating `A1` directly on cached saturators gives:
- `z_330_maxPhi`: `p_min = -0.05581` (`p2b`), `q_min = -0.04036` (`q3`), `y3_100/c = -0.071413`, `x0_y1my/c = -0.020178` (`ok=False`).
- `z_330_cut_r1` (`Phi = 0.99999996`): `p_min = +0.00082`, `q_min = +0.00059`, `y3_100/c = +0.022678`, `x0_y1my/c = +0.000295` (**`ok=True`** — proving 10-row `A1` alone cannot drop `P_4(3.30)` below `1.0`!).

### 2.4 Non-Redundant `P_4(3.30)` Large-Batch `A1 + A2 + A3` SDP Test (`p4_all_orbit_test.py`)
We combined all `10` exact `A1` rows with `183` non-redundant violated `A2+A3` orbit rows harvested from **both** `z_330_maxPhi` (`y3_100:1, x0_y1my:1, x0_1my1my:12, t_ge_0:45, clq3_pos:50`) and `z_330_cut_r1` (`x0_1my1my:3, t_ge_0:46, clq3_pos:25`) — total **`193` cuts**, verified sound on `M=108` (`>= -5.33e-15`) and `M=103` (`>= -8.88e-15`).

**Solver receipt (`CLARABEL` + Ruiz-10, `tol=1e-8`):** `max_Phi = 0.9999999908`, `E_edge = 5.80e-09`, `status = optimal_inaccurate` (`26` it, `956.8 s`), `min_dual_eig = +1.15e-10`, `max_eq_residual = 4.33e-08`, `duality_gap = 2.90e-07`.

**Mass migration across `0 → 39 → 193` cuts (crucial Chunk 3 diagnostic!):**

| Family (all `/ c`) | `0` cuts (`chunk1`) | `+39` cuts (`chunk1`) | **`+193` cuts (`A1+A2+A3`, `chunk2`)** | Direction |
|---|---:|---:|---:|---|
| `max_Phi` / `E_edge` | `0.999999996` / `2.1e-9` | `0.999999961` / `1.8e-8` | **`0.999999991` / `5.8e-9`** | **Still saturates `1.0`** |
| `y3_100` (A1) | `-0.071414` | `-0.000015` | **`-0.000004`** | Extinguished |
| `x0_y1my` (A1) | `-0.020178` | `-0.000005` | **`-0.000001`** | Extinguished |
| `x0_1my1my` (A2) | `-0.012191` | `-0.007572` | **`-0.002151`** | Dropped `5.7×` |
| `clq3_pos` (A3) | `-0.009443` (`5,207` pairs) | `-0.003844` (`5,341` pairs) | **`-0.001855` (`6,151` pairs)** | Dropped `5.1×`, spread wider |
| **`t_ge_0` (A3)** | `-0.003564` (`305,352` neg) | `-0.003294` (`364,080` neg) | **`-0.004928` (`414,336` neg!)** | **Grew `38%` deeper & `+109k` triples!** |
| `y3_111` (A2) | `+0.004851` | `+0.016634` | **`+0.013400`** | Positive |

---

## 3. Task A2-3 — Single-Axis Length-7 Fiber Transfer Scaling (`d = 1..8` & `w3+w5`)

### 3.1 Exact Real-Code Fiber Marginals (`d = 1..8`, `0` 1D conflicts on all 9 codes!)

| Code | $d$ | $M$ | $\rho$ | $e_1 = \frac{1}{2}(2\rho/7)^d$ | `p0` (empty) | `p3` (wt 3) | `y3_100` prob | **`y3_100 / e1`** | **`y3_100 / c`** | **`x0_y1my / c`** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_d1_M3` | 1 | 3 | `3.00000` | `0.42857` | `0.0000` | `1.0000` | `0.000000` | `0.00000` | `0.0000` | `0.33333` |
| `C7_d2_M9` | 2 | 9 | `3.00000` | `0.36735` | `0.1429` | `0.8571` | `0.000000` | `0.00000` | `0.0000` | `0.33333` |
| `C7_d3_M27` | 3 | 27 | `3.00000` | `0.31487` | `0.2653` | `0.7347` | `0.000000` | `0.00000` | `0.0000` | `0.33333` |
| `d4_M103` | 4 | 103 | `3.18573` | `0.34319` | `0.0124` | `0.5321` | `0.041025` | `0.11954` | `0.9563` | `0.26942` |
| `d4_M108` | 4 | 108 | `3.22371` | `0.35985` | `0.0007` | `0.6210` | `0.031862` | **`0.08854`** | **`0.7083`** | **`0.25347`** |
| `d5_M367` | 5 | 367 | `3.25787` | `0.34938` | `0.0061` | `0.5636` | `0.036556` | **`0.10463`** | **`1.6741`** | **`0.27166`** |
| `d6_M1118` | 6 | 1118 | `3.22161` | `0.30409` | `0.0519` | `0.4164` | `0.051598` | **`0.16968`** | **`5.4298`** | **`0.25060`** |
| `d7_M3686` | 7 | 3686 | `3.23227` | `0.28645` | `0.1790` | `0.4665` | `0.029621` | **`0.10341`** | **`6.6180`** | **`0.29426`** |
| `d8_M12143` | 8 | 12143 | `3.23997` | `0.26962` | `0.2284` | `0.4445` | `0.027123` | **`0.10060`** | **`12.8765`** | **`0.29300`** |

**Scaling verdict:**
- **NOT $(3/7)^d$:** The fiber occupation density decays as $e_1 = \frac{1}{2}(2\rho/7)^d \approx 0.5 \cdot 0.926^d$ (much slower than $(3/7)^d = 0.429^d$!), while the empty-fiber probability `p0` climbs sharply (`0.0007 → 0.2284`).
- **Conditioned margins do NOT decay at all:** `y3_100 / e1 = Pr[F(1)=F(4)=0 | F(6)=1]` stays $\Theta(1)$ (`0.089..0.170`), `x0_y1my / c = Pr[y_4=1, y_3=0 | x_0=1]` stays $\Theta(1)$ (`0.251..0.294`), and the `/ c` density `y3_100 / c` **grows exponentially** as $\sim 0.10 \cdot 2^{d-1}$ (`0.71 → 12.88`)!

### 3.2 `w3+w5` LP Pseudo-Moments vs. Exact 2-Point Projection of $\Delta_5(\mathrm{IS}(C_7))$ (`d = 4..7`)
Eliminating $t_{24}$ from $\Delta_5$ yields four 2-point linear inequalities: $e_1 - 2e_2 + e_3 \ge 0$, $2e_1 - e_2 - 4e_3 \ge 0$, $2e_1 - e_2 - e_3 \le 3/7$, and $e_1 - e_2 - e_3 \le 1/7$.

| $d$ | Var | `e1` | `min(e1-2e2+e3)` over `w3+w5` | `min(2e1-e2-4e3)` | `w3+w5 + A1_2pt` at $\vartheta^d$ | Max $\rho$ (`w3+w5 + A1_2pt`) |
|---:|---|---:|---:|---:|---|---:|
| 4 | `b0` / `xp0` | `0.40367` | **`-0.07585` / `-0.06788`** | `+0.01383` / `+0.01417` | **INFEASIBLE** | **`3.31214`** (`M = 120.35 < 121.15`) |
| 5 | `b0` / `xp0` | `0.38264` | `-0.08071` / `-0.07903` | `-0.01609` / `-0.01524` | feasible | `3.31767` (`M = 401.94`) |
| 6 | `b0` / `xp0` | `0.36271` | `-0.07651` / `-0.07612` | `-0.02564` / `-0.02564` | feasible | `3.31767` (`M = 1333.51`) |
| 7 | `b0` / `xp0` | `0.34381` | `-0.07252` / `-0.07234` | `-0.02430` / `-0.02430` | feasible | `3.31767` (`M = 4424.15`) |

**Key asymptotic takeaway:** Even though `w3+w5` *violates* `e1 - 2e2 + e3 >= 0` across all `d=4..7`, the 2-point single-axis fiber bound only pinches **below** $\vartheta$ at $d=4$ (`3.31214`). For $d \ge 5$, $e_1 = \frac{1}{2}(2\vartheta/7)^d \le 0.3826$ leaves enough room below $3/7 = 0.4286$ that `w3+w5 + A1_2pt` snaps back to $\vartheta$ — confirming that a 1D-fiber 2-point bound **cannot** asymptotically beat $\vartheta$ on its own as $d \to \infty$ without coupling transverse dimensions (or enforcing $\ge 3$-point positivity).

---

## 4. Concrete Chunk 3 Proposals

1. **Move from sparse Fourier cutting planes to a direct entrywise-nonnegative (`DNN`) / copositive cone on $L_x(x_0)$ and $L_x(1-y_0)$:** `P_4(3.30) + 193 cuts` extinguished `A1` and slashed `A2`/`clq3_pos` 5×, *only* for mass to pour into `414,336` negative `t_ge_0` triples (`-0.00493`, 38% deeper!). Solving `P_4(3.30)` with **full physical-space DNN** ($L_x(x_0) \succeq 0 \cap \mathbb{R}_+^{N\times N}$, e.g. via first-order ADMM/operator splitting between Fourier PSD blocks and physical entrywise `max(0, .)` projection!) directly crushes **all `414,336` triples and `6,151` `clq3_pos` pairs simultaneously** without dense KKT fill-in.
2. **Test 2D/3D facet-product fiber transfer (`C_7^2`, `C_7^3` fibers inside $C_7^d$):** Single-axis `A1` is exact at $d=1$ and already pinches `w3+w5` at $d=4$ (`3.31214`) and kills `P_3(3.29)` (`-0.1424`), but relaxes for $d \ge 5$ as $(2\vartheta/7)^d$ creates empty-fiber slack `p0`. Lifting `F_j(t)` to a **2D $C_7 \boxtimes C_7$ slice indicator** ($\alpha(C_7^2) = 10$ instead of `3 * 3.5 = 10.5`!) or **3D** ($\alpha(C_7^3) = 33$ vs `36.75`!) tightens the slice threshold directly against the $(d-2)$-cube density.
3. **Do NOT waste Chunk 3 compute on $y$-field PSD localizers** (`L_y(y_0), L_y(1-y_0), L_{1-y}(y_0), L_{1-y}(1-y_0)`): Task A2-1 proved them 100% redundant by exact invertible Sylvester congruence.
