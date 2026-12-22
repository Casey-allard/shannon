# Team `Alpha-3D-Integral-A1` — Chunk 4 Report: 3D Integral $C_7^{\boxtimes 3}$ Slice Inequalities (`d=4..8`) and `b0` Fourier Floor Scaling

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1/script.py) — clean, self-contained, `-B -W error` zero-warning reproduction (`309.0s` end-to-end)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1/results.json) — all MILP bounds, `C_5^3` calibration, witness audits (`d=3..8`), `d=4..8` $\rho_{\max}(d)$ table, `HiGHS` Farkas certificates, `d=7` positive $\mathcal{P}_2(C_7^{\boxtimes 3})$ witness, and Goal B `b0` scaling table
- Supporting exact-IS pool: [`c7_3_pool.npz`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1/c7_3_pool.npz) (`30,919` verified exact $C_7^{\boxtimes 3}$ 2-point integer vectors, `32` unique `|I|=33` vectors; C++ SA sources [`sa_c7_3.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1/sa_c7_3.cpp), [`break_facet.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1/break_facet.cpp); compiled binaries removed)
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (zero warnings, zero `__pycache__`, zero compiled binaries).  
**Scope:** Exact combinatorial/MILP theorems (`PROVED`), dual-certified finite-$d$ LP bounds (`HiGHS`, `||stat||_inf <= 2.43e-14`), exact inner-approximation certificates (`P_2(C_7^3)` pool), and exact analytic `b0` scaling. NOT an all-$d$ $\Theta(C_7)$ proof.

---

## Executive Summary

| Finding | Core Result | Verdict |
|---|---|---|
| **Exact `d=7` 3D-slice barrier** | Both `pure-2pt + 1D + P_2` AND `w3+w5 + 1D + P_2` at `d = 7, rho = vartheta(C_7)` lie **strictly inside** `conv(30,919 verified exact C_7^3 IS)` (`L1_dist = 0.000e+00`). Hence **NO** 3D integral 2-point inequality on $\mathcal{P}_2(C_7^{\boxtimes 3})$ — not even the entire exact polytope — can break `d = 7` below $\vartheta(C_7)$. | **`PROVED`** (positive witness in $\mathcal{P}_2(C_7^{\boxtimes 3})$) |
| **Exact `d=4..8` cascade (proved vs. inner-pool LB)** | Proved `a33` (`343*e_1^(3D) <= 33`, `E[|I|^2] <= 33 E[|I|]`) pinches **`d=4` to `3.278276` (`M=115.50 / 121.15`, `Farkas L1=1.377e-01, stat=1.87e-14`)**. Proved `P_2` pinches **`d=5` to `3.317343` (`M=401.75`, `Farkas L1=2.437e-04`)**. Exact 30,919-IS inner pool gives lower bounds on what full $\mathcal{P}_2(C_7^{\boxtimes 3})$ can prove: `d=4 >= 3.277505`, **`d=5 >= 3.306021` (`M>=394.94 / 401.94`, `35x` larger drop than `2D`!)**, **`d=6 >= 3.317546` (`M>=1333.22 / 1333.51`)**, `d=7 = 3.317667` (closed). | **`EXACT_NUMERICAL`** (`a33`, `P_2`, pool LB) / **`OPEN`** (exact `d=5, 6` $\mathcal{P}_2(C_7^{\boxtimes 3})$ facets) |
| **Candidate `d=6 @ vartheta` conical 3D facet** | At `d = 6, rho = vartheta`, adversarial SA froze on a conical inequality `a_frozen @ n(I) <= 0` (`L1 = 2.003e-05`, `pseudo = +0.026008`, `break_facet` 120×60k with 2-2 swaps & ruin-and-recreate max = `+0.000116` at `\|I\|=30`, `+0.000104` at `\|I\|=32`, `<= -0.097` at `\|I\|=33`). Not yet exactly proved over all `IS(C_7^3)`. | **`OPEN`** (SA-bounded, NOT proved) |
| **Four exact 3D structural no-go results** | (1) `C_5^3` (`alpha=10`, proved in `3.63s`) & `C_7^3` single-orbit `alpha_0(W_S)` and 1D-layer polytope `L_7(10, 33)` (`71,947` vecs -> `1,663` vertices) do NOT tighten `P_2` at `d=5` (`3.317343`) or `d=6` (`FEAS`). (2) Size-coupled local relaxation $\mathcal{P}_2^{\text{loc}}(C_7^{\boxtimes 2})$ is `FEAS` at `d=4,5,6 @ vartheta`. (3) Full 10-block `P_3(C_7^3)` SDP contains `d=6 @ vartheta` (`L1=1.72e-10`) and `d=7 @ vartheta` (`3.94e-09`), and its `d=5 @ 3.3173` gap (`3.30e-02`) is pure Jensen variance `E[\|I\|^2] - sigma^2`. (4) All 16 non-edge orbits occur in real `\|I\|=33` sets (`32` unique vectors). | **`PROVED`** / **`REFUTED`** |
| **Goal B: Exact `b0` Fourier floor theorem** | For `base` (`p_hat>=0` + clique RLT + `lovasz_Q_le_sigma`), $\min b_0(d, \rho) = \frac{1 - (\rho/\vartheta)^d}{(1 - (\rho/7)^d)\, k_1\, k_0^{d-1}}$ (`k_0=7/vartheta=2.109916`, `k_1=1.692021`), verified to **`max err = 1.859e-14`** across ALL `d=4..8, rho=3.250..3.310`. Exact asymptotic rate: **`(vartheta/7)^d = 0.473952^d`** (between `(3/7)^d = 0.42857^d` and `(5/7)^d = 0.71429^d`). Adding `P_2` lifts `d=4, 3.300` **`14.7x`** (`0.00140 -> 0.02059`, vs `Lx_DNN` `0.0334`); adding `pool(30,919)` lifts `d=5, 3.300` **`10.7x`** (`0.00080 -> 0.00855`) and `d=6, 3.300` `1.09x` (`0.00045 -> 0.00049`). Real codes decay as `~0.570^d` (`d=5..8`: `0.0599 -> 0.0453 -> 0.0205 -> 0.0120`). | **`PROVED`** (`base` formula) + **`EXACT_NUMERICAL`** |

---

## 1. Exact Calibrations & Proved 3D Inequalities (`PROVED`)

### 1.1 `C_5^3` Calibration on `C_5^4` Nonlinear Keyed-Flat (`M=25`)
- **Direct MILP proof (`scipy.optimize.milp`):** `alpha(C_5^3) = 10` (`3.63s`, vs $\vartheta(C_5)^3 = 11.1803$).
- **Exact 1D-layer polytope `L_5(5, 10)`:** `143` unique `(K, L_0, L_1, L_2)` integer vectors (`s_i + s_{i+1} <= 5`, `sum s_i <= 10`). On `C_5^4` keyed-flat: `n3d = [10, 6, 32, 4, 20, 24, 4]`, `(K, L_0, L_1, L_2) = [10, 26, 16, 21]`, **`L1_dist(L_5) = 0.000e+00`**.
- **Exact single-orbit `alpha_0(W_o)` bounds (`n_o <= alpha_0 * n_000`):**
  - `002` (`|W|=6`): `3` (kf `0.600`, slack `+24.0`)
  - `012` (`|W|=24`): `6` (kf `3.200`, slack `+28.0`)
  - `022` (`|W|=12`): `3` (kf `0.400`, slack `+26.0`)
  - `112` (`|W|=24`): `8` (kf `2.000`, slack `+60.0`)
  - `122` (`|W|=24`): `6` (kf `2.400`, slack `+36.0`)
  - `222` (`|W|=8`, exact $K_8$ clique!): **`1`** (kf `0.400`, slack `+6.0`)

### 1.2 Exact `C_7^3` MILP `alpha_0(W_S)` Bounds & `L_7(10, 33)` Polytope
Using the 343 cube-clique cuts, 21 exact $\alpha(C_7^2)=10$ slab cuts, and 147 exact $\alpha(C_7)=3$ tube cuts, `scipy.optimize.milp` certified:
- `alpha_0({002, 003}, |W|=12) = 6` (`0.002s`)
- `alpha_0({002, 012}, |W|=30) = 12` (`0.007s`)
- `alpha_0({002, 012, 112}, |W|=54) = 14` (`0.188s`)
- `alpha_0({002, 003, 012, 013}, |W|=60) = 12` (`0.029s`)
- `alpha_0(shell2 = {002, 012, 022, 112, 122, 222}, |W|=98) = 26` (`0.061s`)
- **Exact `L_7(10, 33)`:** `71,947` unique `(K, L_0, L_1, L_2, L_3)` integer vectors (`s_i + s_{i+1} <= 10`, `sum s_i <= 33`) compressed via `ConvexHull` to `1,663` vertices (`42,516` facets).

### 1.3 Real-Code Validity Audits (All 0-Conflict Verified, Zero Violations)

| Code | $d$ | $M$ | $\rho$ | `343*e1_3d / 33` | `a33` slack | `L_7` dist | `b0` | `b1` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_d3_M33` | 3 | 33 | `3.20753` | `33.000` | `+0.000` | `0.0e+00` | `0.07434` | `0.8107` |
| `d4_M108` | 4 | 108 | `3.22371` | `30.857` | `+2.143` | `0.0e+00` | `0.06929` | `0.6342` |
| `d5_M367` | 5 | 367 | `3.25787` | `29.959` | `+3.041` | `0.0e+00` | `0.05993` | `0.5356` |
| `d6_M1118` | 6 | 1118 | `3.22161` | `26.076` | `+6.924` | `0.0e+00` | `0.04590` | `0.3721` |
| `d6_M1120` | 6 | 1120 | `3.22257` | `26.122` | `+6.878` | `0.0e+00` | `0.04530` | `0.3710` |
| `d7_M3686` | 7 | 3686 | `3.23227` | `24.563` | `+8.437` | `0.0e+00` | `0.02046` | `0.2419` |
| `d8_M12143` | 8 | 12143 | `3.23997` | `23.120` | `+9.880` | `0.0e+00` | `0.01200` | `0.1551` |

*(All `alpha_0(W_S)` and `E[|I|^2] <= 33 E[|I|]` slacks are strictly `>= 0` on every witness.)*

---

## 2. `d = 4..8` Maximum $\rho_{\max}(d)$ Table & Farkas Certificates

*(Note: `pool_LB` is computed against the inner approximation `conv(30,919 verified exact C_7^3 IS) ⊆ P_2(C_7^3)`, so it is a rigorous **lower bound** on what the full exact polytope $\mathcal{P}_2(C_7^{\boxtimes 3})$ can prove — exact `FEAS` at `d=7` is a rigorous proof that **no** inequality on $\mathcal{P}_2(C_7^{\boxtimes 3})$ can cut `d=7 @ vartheta`.)*

| $d$ | $\vartheta^d$ | `343*e1_3d(th)` | `pure_base` | `pure_1D_P2` | `pure_1D_P2_a33` | `w3w5_1D_P2_a33` | `L_7(10,33)` | **`P_2(C_7^3)` inner `pool_LB`** |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **4** | `121.15` | `34.614` | `3.317667` | `3.303629` | **`3.278276`** (`115.50`) | **`3.278276`** (`115.50`) | `3.278276` | `>= 3.277505` (`115.39`) |
| **5** | `401.94` | `32.812` | `3.317667` | **`3.317343`** (`401.75`) | **`3.317343`** (`401.75`) | **`3.317343`** (`401.75`) | `3.317343` | **`>= 3.306021`** (`394.94`) |
| **6** | `1333.51` | `31.102` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | **`>= 3.317546`** (`1333.22`) |
| **7** | `4424.15` | `29.482` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | **`3.317667` (`CLOSED`, `PROVED`)** |
| **8** | `14677.85` | `27.946` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | `3.317667` | — |

### Dual-Certified `HiGHS` Farkas Receipts
| Case | `L1_viol` | `dual_LB` | `\|\|stat\|\|_inf` |
|---|---:|---:|---:|
| `d=4`, `pure + 1D + P_2 + a33` at `rho = 3.300` | **`1.376655e-01`** | `1.376655e-01` | `1.87e-14` |
| `d=5`, `pure + 1D + P_2` at `rho = vartheta` | **`3.878346e-05`** | `3.878346e-05` | `2.50e-15` |
| `d=5`, `w3+w5 + 1D + P_2` at `rho = vartheta` | **`2.437183e-04`** | `2.437183e-04` | `2.43e-14` |

*(Analytic `d=4` `a33` violation at `vartheta`: `34.614 - 33 = +1.614`.)*

### Candidate `d = 6 @ vartheta` Conical 3D Facet (`OPEN`, SA-Bounded Only)
On the 17 $B_3$-orbits `[000, 002, 003, 012, 013, 022, 023, 033, 112, 113, 122, 123, 133, 222, 223, 233, 333]`:
`a_frozen = [-1.0, 0.332154, -0.195557, 0.156828, -0.084538, -0.044428, 0.039515, -0.044728, 0.088015, -0.032506, -0.016297, 0.019886, -0.027646, 0.024180, -0.012136, 0.007353, -0.002740]`
- `d = 6 @ vartheta` pseudo-moment: **`+0.026008`** (`L1 = 2.003e-05`, also `cond0 P_2^(0) L1 = 4.489e-05`).
- `break_facet` (`120×60k`, 1-1/2-1/2-2/2-3 swaps + ruin-and-recreate, nonempty `|I|>=1`): max = **`+0.000116`** (`|I|=30`), **`+0.000104`** (`|I|=32`), `<= -0.0968` (`|I|=33`).
- **Status: `OPEN`** — NOT yet proved by exact global optimization over all `IS(C_7^3)`. (Note: `d=5 @ 3.3173` also shows a large inner-pool gap `L1 = 1.198e-02`, `rho_max >= 3.306021`.)

### Structural No-Go Results (`PROVED` / `REFUTED`)
1. **Single-basepoint size-coupled local relaxation $\mathcal{P}_2^{\text{loc}}(C_7^{\boxtimes 2})$** (`(k, k * ell(I, 0))`, capturing *all* exact `x_0`-conditioned linear-IP bounds $\sum w_o n_o \le f_w(|I|)|I|$): **enumerated all `1,623` exact vectors — `FEAS` at `d = 4, 5, 6 @ vartheta`!** Global set-level packing invariants are strictly required.
2. **Full 10-block `P_3(C_7^3)` SDP** (`M_0 >= 0`, `M_1 = L_x(1-y_0) >= 0`, `p_hat >= 0`): contains **`d = 6 @ vartheta`** (`L1 = 1.72e-10`, `optimal`) and **`d = 7 @ vartheta`** (`L1 = 3.94e-09`) outright. At `d = 5 @ 3.3173`, its fixed-`sigma` separation (`L1 = 3.297e-02`) has dual direction `a_n = [-0.455, 1, 1, ..., 1]`, which is pure Jensen variance `E[|I|^2] - sigma^2` (mixing `k=32` `977.03` and `k=33` `1040.55` gives `1027.43 >= 1027.30`).
3. **Forbidden-orbit `M_o <= 32` conjecture:** `REFUTED` — all 16 non-edge orbits appear strictly nonzero across the `32` unique `|I|=33` 2-point vectors in `c7_3_pool.npz`.
4. **1D-layer integer polytope `L_7(10, 33)`:** does not improve `P_2` at `d = 5` (`3.317343`) or `d = 6` (`FEAS`).

---

## 3. Goal B: Exact `b0` Fourier Floor Scaling (`d = 4..8`)

### Exact Analytic `K_1` Floor Theorem (`PROVED`)
In the `base` LP (`p_hat >= 0` + `p_edge = 0` + `lovasz_Q_le_sigma`), $\sum_{\xi \in B_0 \setminus \{0\}} \hat K(\xi)\hat p(\xi) = N(1 - \sigma/\vartheta^d)$ is minimized by concentrating all `B_0` energy on the single orbit `xi = (1, 0, ..., 0)` where $\hat K$ achieves its maximum $k_1 k_0^{d-1}$ ($k_0 = 7/\vartheta = 2.109916$, $k_1 = 1 + \cos(2\pi/7)/\cos(\pi/7) = 1.692021$, $k_2 = 0.753020$):
$$\min_{\text{base}} b_0(d, \rho) = \frac{1 - (\rho/\vartheta)^d}{\bigl(1 - (\rho/7)^d\bigr)\, k_1\, k_0^{d-1}} \;\sim\; \frac{k_0}{k_1}\left(\frac{\vartheta}{7}\right)^d = 1.24698 \cdot 0.473952^d.$$
Verified to **`max |LP - analytic_K1| = 1.859e-14`** across ALL `d = 4..8`, `rho = 3.250..3.310`.
Reference rates: `(3/7) = 0.428571` < **`vartheta/7 = 0.473952`** < finite-window `d=4..8` fit `0.5514–0.5559` < real codes `d=5..8` fit **`0.5701`** < `(5/7) = 0.714286` < `33/vartheta^3 = 0.903682`.

| `rho` | `d` | `analytic_K1` (`base`) | `+1D+P_2` | `+pool30919` (3D LB) | `max(+P_2)` | `Lx_DNN` (`d=4`, chunk3) |
|---|---:|---:|---:|---:|---:|---:|
| `3.250` | 4 | `0.00522` | `0.01404` | `0.02420` | `0.2208` | `0.04628` |
| `3.250` | 5 | `0.00298` | `0.00298` | `0.00825` | `0.2757` | — |
| `3.250` | 6 | `0.00166` | `0.00166` | `0.00177` | `0.3429` | — |
| `3.250` | 7 | `0.00090` | `0.00090` | `0.00090` | `0.3774` | — |
| `3.250` | 8 | `0.00048` | `0.00048` | `0.00048` | `0.4198` | — |
| `3.300` | 4 | `0.00140` | **`0.02059`** (`14.7×`) | **`INFEAS`** | `0.0691` | **`0.0334`** (`0.0310` w/ `x0_1my1my`) |
| `3.300` | 5 | `0.00080` | `0.00080` | **`0.00855`** (`10.7×`) | `0.1114` | — |
| `3.300` | 6 | `0.00045` | `0.00045` | `0.00049` (`1.09×`) | `0.1388` | — |
| `3.300` | 7 | `0.00025` | `0.00025` | `0.00025` | `0.1687` | — |
| `3.300` | 8 | `0.00013` | `0.00013` | `0.00013` | `0.2123` | — |
| `3.310` | 4 | `0.00061` | **`INFEAS`** | **`INFEAS`** | `INFEAS` | `0.02156` (`lov_slack=-8.77`) |
| `3.310` | 5 | `0.00035` | `0.00046` | **`INFEAS`** | `0.0487` | — |
| `3.310` | 6 | `0.00020` | `0.00020` | `0.00025` | `0.0765` | — |
| `3.310` | 7 | `0.00011` | `0.00011` | `0.00011` | `0.0953` | — |
| `3.310` | 8 | `0.00006` | `0.00006` | `0.00006` | `0.1138` | — |

**Key asymptotic takeaway:** Just as `rho_max` follows the exact fixed-$k$ facet-product threshold cascade ($k=1 \to d=4$, $k=2 \to d=5$, $k=3 \to d=6$ razor-edge, dead at $d=7$), the `b0` Fourier floor lift from $\mathcal{P}_2(C_7^{\boxtimes k})$ explodes right near the threshold ($14.7\times$ at $k=2, d=4$; $10.7\times$ at $k=3, d=5$) and collapses back to the exact analytic $(\vartheta/7)^d = 0.473952^d$ floor once $(2\vartheta/7)^d$ drops below $\alpha(C_7^{\boxtimes k})/7^k$. Breaking $\Theta(C_7)$ for all $d$ requires coupling $k = \Omega(d)$ or genuinely higher-degree all-coordinate positivity (`Lx_DNN` lifted `b0` at `d=4` by an additional `1.6×` above `P_2`).
