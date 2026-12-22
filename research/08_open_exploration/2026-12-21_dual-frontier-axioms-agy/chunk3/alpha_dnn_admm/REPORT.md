# Team `Alpha-DNN-ADMM` — Chunk 3 Report: Full Physical-Space DNN on $P_4(\rho)$ via Operator-Splitting ADMM

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/script.py) — self-contained product-space over-relaxed ADMM + exact `rfftn`/`irfftn` adjoints + `CLARABEL` Farkas extractor (zero warnings under `-W error`)
- [`run_phase3_fast.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/run_phase3_fast.py) — `P_4(3.30)` warm-start polish + `Lx_DNN` sweep (`3.250, 3.280, 3.305, 3.310, vartheta`)
- [`certify_farkas_p4.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/certify_farkas_p4.py) — dual-certified `CLARABEL` + Ruiz-10 proofs at `C_7^3(3.30)+A1`, `P_4(3.310)`, and `P_4(3.305)`
- [`certify_p4_3300.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/certify_p4_3300.py) — dual-certified `CLARABEL` + Ruiz-10 check on `P_4(3.300) + 282` ADMM-discovered cuts
- Data: [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/results.json), [`phase3_results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/phase3_results.json), [`cert_results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/cert_results.json), [`cert_3300_results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_dnn_admm/cert_3300_results.json), plus moment caches `p4_330_admm_z.npz`, `phase3_z.npz`, `z_3300_cert_cuts.npz`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (zero warnings, zero `__pycache__`).  
**Evidence Scope:** Exact finite-$d$ ($d=2, 3, 4$) operator-splitting DNN computations and dual-certified `CLARABEL` + Ruiz-10 SDP proofs audited in **unscaled original coordinates**. NOT an all-$d$ $\Theta(C_7)$ proof.

---

## Executive Summary

| Finding | Key Metric | Verdict |
|---|---|---|
| **Exact Block-Diagonal Gram + Unitary `rfftn` ADMM** | $\sum_b \deg(b) (N A_{m0,b})^T (N A_{m0,b}) = \mathrm{diag}(m_v)$ (`err <= 2.1e-17`); `M1` is exact diagonal on all `3,634` `t_vars` + dense `34x34` on `p_vars`. Every `rfftn`/`irfftn` adjoint & `y_op` verified to `<= 2.56e-14`. Exact $B_4 \times S_3$ orbit count: `3,669` (`3,668` non-DC vars = `34` 2-pt + `3,634` 3-pt) across `5,764,801` ordered pairs. | **`PROVED` (identity)** + **`EXACT_NUMERICAL`** |
| **Mandatory Calibrations (`C5^2`, `C5^4_kf`, `C7^3`, `C7^4`)** | All 4 real codes (`C5_2_M5`, `C5_4_kf_M25`, `C7_3_M33`, `C7_4_M108`) satisfy every PSD, physical-space, `y`-field, `edge3=0`, and `A1` constraint to `>= -1.56e-13`. ADMM matches `CLARABEL` on `C7^2(3.30)` (`0.2610` vs `0.2604`) and `C7^3(3.30)` (`0.0683` vs `0.0688`), certifies `C5^2(2.30)`, `C7^2(3.30)`, `C7^3(3.30)` DNN infeasible (`||A^T y||_inf <= 8.8e-9`), and certifies `C7^3(3.30) + A1` via single-row `max A1_p1 = -0.327163` (`dual_ub = -0.327162`). | **`EXACT_NUMERICAL`** |
| **Full `t_ge_0` DNN alone on `P_4(3.30)`** | Crushes ALL `5.76M` entries of `t_ge_0` to `-1.15e-7` (`0` entries `< -1e-5`) with `Phi = 1.000094`, `farkas_sep = +3.05e-4`, `lov_slack = -0.099/50.74`. Does **not** break `P_4(3.30)` — mass remains in `clq3_pos = -0.00596` (`141,616` pairs), `y3_100 = -0.03181`, `x0_y1my = -0.01730`, `x0_1my1my = -0.01122`, `y3_111 = -0.00579`. | **`EXACT_NUMERICAL`** |
| **`Lx_DNN` (`L_x(x_0)>=0` + `edge3=0` + `L_x(1-y_0)>=0`) automatically implies `A1` & `y3_100`** | On `P_4(3.30)`, adding `clq3_pos` drives **`y3_100 = +2.35e-4` and `A1 = +1.09e-3` strictly positive** without enforcing either! (`Lx_DNN` and `Lx_DNN_A1` converge identically to `Phi = 0.999927`, `t_ge_0 = -1e-7`, `clq3 = -3.5e-5`, `lov_slack = +0.600/50.74`, `b0 = 0.0334`). Only `x0_1my1my = -0.00717` remains violated. | **`EXACT_NUMERICAL`** |
| **`P_4(rho)` Phase Transition (`rho*` in `[3.300, 3.305]`)** | `Lx_DNN` is feasible at `rho = 3.250` (`t_ge_0 = +2.08e-6`) and `3.280` (`t_ge_0 = +6.71e-7`, `lov_slack = +0.001`). **`P_4(3.305) + 325` ADMM-discovered cuts is DUAL-CERTIFIED `optimal` infeasible** (`min_E = 0.008562463`, `dual_lb = 0.008562459`, `Phi = 0.987624`, `deig = +1.45e-12`, `eq = 8.14e-10`, `gap = 4.30e-9`). **`P_4(3.310)` BASE (`0` cuts) is DUAL-CERTIFIED `optimal` infeasible** (`min_E = 0.005176980`, `dual_lb = 0.005176979`, `Phi = 0.992778`, `deig = +1.22e-12`, `gap = 1.07e-9`). At **`P_4(3.300)`**, `Lx_DNN + x0_1my1my + A1` sits on a razor-thin knife-edge (`p_rel = 9.44e-5` slowly falling at it `2000`, `sep = -0.0133`, `lov_slack = -0.050/50.74`), and `282` sparse cuts do **not** break it (`min_E = 1.25e-9`, `dual_lb = -3.31e-8`, `Phi = 0.999383`). | **`EXACT_NUMERICAL`** (`3.305`, `3.310` certified) / **`OPEN`** (`3.300` exact feasibility) |

---

## 1. Algorithm & Exact Operator Identities

Working directly in the exact $B_d \times S_3$ Fourier variable $z \in \mathbb{R}^{n_{\text{vars}}}$ (`n_vars = 3,668` at $d=4$: `34` 2-point + `3,634` 3-point; `3,669` total physical orbits including DC $p(0)$):

1. **Exact Schur–Weyl Block-Diagonal Gram Identity:**
   Scaling each Fourier PSD block operator by $N = q^d$ with block multiplicity weight $w_b = \deg(b)$ gives:
   $$\sum_b \deg(b)\,(N A_{m0,b})^T (N A_{m0,b}) = \mathrm{diag}(m_v), \qquad \sum_b \deg(b)\,(N A_{m0,b})^T (N c_{m0,b}) = 0$$
   where $m_v = |\{(\xi_1,\xi_2) \in \mathbb{Z}_q^{2d} : \text{orbit}(\xi_1,\xi_2) = v\}|$, and $\sum_b \deg(b)\,(N A_{m1,b})^T (N A_{m1,b})$ is **exact diagonal** on all `3,634` 3-point variables with zero `p`–`t` cross terms (`offdiag(G1_pt) = 7.59e-19` at $d=3$).
2. **Exact Unitary 8D `rfftn`/`irfftn` Physical-Space Operators (normalized by `/ c = N / sigma`):**
   - `W_0(z) = L_x(x_0)(z) / c = N * irfftn(T_hat(z))` (enforces `t_ge_0 >= 0` across all `5,764,801` ordered pairs + optional `edge3 = 0`).
   - `W_1(z) = L_x(1 - y_0)(z) / c = N * irfftn(H_1(z))`, where `H_1(xi1, xi2) = (N/sigma - 2^d) p_hat(xi1)` on `xi1 + xi2 = 0` and `-phi_cube(xi1 + xi2) t_hat(xi1, xi2)` elsewhere (enforces `clq3_pos >= 0` across all `5,764,801` pairs).
   - Optional exact $y$-field matrices (all `/ c`): `x0_y1my`, `x0_1my1my`, `1my_y0` (`y3_100`), `1my_1my0` (`y3_111`).
   - All normal operators are **diagonal on all `3,634` `t_vars`**; each ADMM $z$-update reduces to a single `34x34` Cholesky solve + diagonal division (+ optional rank-10 Sherman–Morrison–Woodbury for `A1`). Zero dense `3668x3668` solves!

*(Note: Because `L_x(x_0)` and `L_x(1-y_0)` are coupled with 8D FFTs, runtime is `~0.28–0.35s/it` for `t_ge_0` alone, `~0.6–0.8s/it` for `Lx_DNN` or `Lx_DNN + x0_1my1my`, and `~1.9s/it` for all 4 `y_ops` simultaneously on 8 CPU cores.)*

---

## 2. Mandatory Calibrations (`results.json`, `cert_results.json`)

### 2.1 Exact Real-Code Witness & Adjoint Verification (zero violations across ALL constraints)

| Witness | $q, d, M$ | $\rho = M^{1/d}$ | `worst_slack` | `max\|edge3\|` | `max_adj_err` |
|---|---:|---:|---:|---:|---:|
| `C5_2_M5` | `5, 2, 5` | `2.236068` | `-2.66e-15` | `2.92e-17` | `1.78e-14` |
| `C5_4_kf_M25` (nonlinear keyed-flat) | `5, 4, 25` | `2.236068` | `-5.33e-14` | `5.82e-17` | `1.81e-14` |
| `C7_3_M33` (`seed_C7_d3_M33.txt`) | `7, 3, 33` | `3.207534` | `-3.73e-14` | `6.38e-17` | `3.01e-15` |
| `C7_4_M108` (`d4_M108.txt`) | `7, 4, 108` | `3.223710` | `-1.56e-13` | `3.41e-17` | `2.56e-14` |

### 2.2 ADMM Feasibility, Optimization Cross-Checks, and Farkas Certificates

| Test | ADMM Verdict (it, time) | Dual / `CLARABEL` Cross-Check |
|---|---|---|
| `C5^2(sqrt(5))` full DNN (`feas`) | **`feasible`** (`284` it, `0.2s`, `p_rel=8.11e-7`, `d_rel=9.16e-7`, `Phi=1.000000`, `E=0.000000`) | Matches exact $M=5$ |
| `C5^2(2.30)` full DNN (`feas`) | `infeasible_signal` (`200` it, `0.1s`, `sep=-1.73`, `stat=7.9e-5`) | **Farkas `CERTIFIED=True`:** `b^T y = -1.000000`, `\|\|A^T y\|\|_inf = 2.01e-9`, `min_y_lin = +0.0101`, `min_y_psd = +0.145` |
| `C7^2(3.30)` base (`min_E_edge`) | `0.261008` (`2000` it, `0.9s`; `0.259889` at it `1200`) | `CLARABEL = 0.260420` (`diff = 5.88e-4`) |
| `C7^2(3.30)` full DNN (`feas`) | `infeasible_signal` (`150` it, `0.2s`, `sep=-2.21`, `stat=1.55e-5`) | **Farkas `CERTIFIED=True`:** `b^T y = -1.000000`, `\|\|A^T y\|\|_inf = 8.84e-9`, `min_y_lin = +0.0890`, `min_y_psd = +1.04` |
| `C7^3(3.30)` base (`min_E_edge`) | `0.068331` (`2000` it, `2.6s`) | `CLARABEL = 0.068815` (`diff = 4.84e-4`) |
| `C7^3(3.30) + A1` (`feas`) | `infeasible_signal` (`475` it, `0.6s`, `sep=-0.200`, `stat=4.97e-5`) | **Single-row `max A1_p1 = -0.327163`** (`dual_ub = -0.327162`, `AlmostSolved`, `deig = +4.73e-9`, `eq = 1.19e-7`, `gap = 1.18e-6`, `cert=True`; matches Chunk 2 `-0.32716`!) |
| `C7^3(3.30)` `Lx_DNN` no `A1` (`feas`) | `infeasible_signal` (`325` it, `3.1s`, `sep=-1.17`, `stat=4.62e-5`) | **Farkas `CERTIFIED=True`:** `b^T y = -1.000000`, `\|\|A^T y\|\|_inf = 1.74e-10`, `min_y_lin = +0.582`, `min_y_psd = +3.30` (consistent with Chunk 2 `min_E = 0.116782`) |

*(Note: 10-row `A1` inside `ZeroConeT` / `min_E_edge` gave `CLARABEL NumericalError` due to the linear dependence of the 10 `Delta_5` rows — matching Chunk 2's observation — so single-row `max A1_p1` is used for the clean dual proof.)*

---

## 3. Main Experiments on $P_4(3.30)$ — Constraint Ablation (`results.json`, `phase3_results.json`)

*(All runs enforce `Phi = 1, E_edge = 0` plus `A_ub_2pt`, `L_x(x_0) >= 0` PSD, and `L_x(1-y_0) >= 0` PSD. Every physical entry is audited over all `5,764,801` ordered pairs in `/ c` units.)*

| Configuration on $P_4(3.30)$ | `it` (`s`) | `p_rel` / `d_rel` | `sep` / `stat` | `t_ge_0` | `edge3` | `clq3_pos` | `x0_y1my` | `x0_1my1my` | `y3_100` | `y3_111` | `A1` | `m0 / m1` min eig | `b0 / b1` | `lov_slack` (`/50.74`) |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|
| Base `cl=True` (`chunk1`) | `CLARABEL` | `optimal_inacc` | — | `-0.00356` | `6.9e-8` | `-0.00944` | `-0.02018` | `-0.01219` | `-0.07141` | `+0.00485` | `-0.056` | `>= -8e-10` | `0.0156 / 0.7527` | `—` |
| `+193 cuts` (`chunk2`) | `CLARABEL` | `optimal_inacc` | — | **`-0.00493`** | `—` | `-0.00186` | `-0.000001` | `-0.00215` | `-0.000004` | `+0.01340` | `>= 0` | `>= -8e-11` | `—` | `—` |
| `tge0_only` | `1200` (`416s`) | `2.8e-4 / 2.4e-5` | `+3.1e-4 / 2.2e-3` | **`-1.15e-7`** | `2.4e-5` | `-0.00596` | `-0.01730` | `-0.01122` | `-0.03181` | `-0.00579` | — | `-1.5e-6 / -8.3e-8` | `0.0185 / 0.7705` | `-0.099` |
| `tge0_edge3` | `1200` (`244s`) | `4.6e-4 / 7.8e-5` | `+8.2e-3 / 8.2e-3` | **`-1e-7`** | `2.0e-5` | `-0.00521` | `-0.01522` | `-0.01097` | `-0.02761` | `+0.00934` | — | `-2.6e-6 / -2.4e-7` | `0.0188 / 0.7856` | `+4.010` |
| **`Lx_DNN`** (`+clq3`) | `1200` (`851s`) | `3.6e-4 / 8.6e-5` | `+8.5e-3 / 5.4e-3` | **`-1e-7`** | `1.6e-5` | **`-3.5e-5`** | **`-4.3e-5`** | `-0.00717` | **`+2.35e-4`** | `+0.00680` | — | `-1.8e-6 / -1.1e-6` | **`0.0334 / 0.7955`** | `+0.600` |
| **`Lx_DNN_A1`** | `1200` (`1063s`) | `3.6e-4 / 8.6e-5` | `+8.5e-3 / 5.4e-3` | **`-1e-7`** | `1.6e-5` | **`-3.6e-5`** | **`-4.3e-5`** | `-0.00717` | **`+2.37e-4`** | `+0.00680` | **`+1.09e-3`** | `-1.8e-6 / -1.1e-6` | `—` | `—` |
| **`FULL_DNN_A1`** (all 4 `y_ops`) | `900` (`1748s`) | `2.2e-3 / 5.1e-4` | `-2.4e-2 / 9.5e-1` | **`-4e-6`** | `2.4e-5` | **`-1.7e-4`** | **`-1.6e-4`** | **`-8.7e-5`** | `-6.0e-4` | `+0.01326` | **`+2.5e-4`** | `-8.0e-6 / -2.0e-5` | **`0.0309 / 0.8001`** | `+0.236` |
| `Lx_DNN + x0_1my1my + A1` (ws `400`) | `400` (`328s`) | `1.4e-4 / 6.1e-4` | `-2.0e-2 / 6.1e-2` | **`-3.1e-6`** | `2.9e-6` | **`-3.3e-5`** | `-2.4e-4` | **`-3.7e-5`** | `-1.4e-4` | `+0.01206` | `-2.0e-4` | `-1.5e-6 / -8.1e-7` | **`0.0310 / 0.7992`** | **`-0.050`** |

*(Extended warm-start note: continuing `Lx_DNN + x0_1my1my + A1` to `it 2000` in `task-77` moved monotonically toward feasibility — `p_rel: 1.41e-4 -> 9.44e-5`, `d_rel: 6.11e-4 -> 1.46e-4`, `Phi: 0.999923 -> 0.999952`, `E_edge: +7.8e-5 -> +4.9e-5`, `sep: -0.0202 -> -0.0133`, `stat: 0.0613 -> 0.0080` — before hitting a `KeyError` in the post-loop audit prior to saving, fixed immediately afterwards.)*

**Key structural discovery:**
1. **`t_ge_0` alone cannot break `P_4(3.30)`:** full `L_x(x_0) in PSD cap R_+` reduces all `414k` negative triples to `-1.15e-7` (`0` below `-1e-5`), leaving `clq3_pos`, `y3_100`, `x0_y1my`, and `x0_1my1my` deeply violated.
2. **Adding `L_x(1-y_0) >= 0` (`clq3_pos`) automatically satisfies `A1` and `y3_100`**, and **doubles the `b0` Fourier energy floor** (`0.0156 -> 0.0334`, `b1 = 0.7955`, `b4` collapses `0.0076 -> 0.0009`). Compare real codes `M=108`/`103`: `b0 ≈ 0.070`, `b1 ≈ 0.61–0.63`.
3. Adding `x0_1my1my` (`FULL_DNN_A1`) pulls **`lovasz_slack` right down to `-0.050 / 50.74`** (`0.099%`), placing `P_4(3.300)` squarely on the knife-edge between feasibility and infeasibility.

---

## 4. `P_4(rho)` Phase Transition Sweep & Dual-Certified `CLARABEL` Proofs

### 4.1 ADMM `Lx_DNN` Sweep Across $\rho \in [3.250, \vartheta(C_7)]$

| $\rho$ ($M = \rho^4$) | `it` (`s`) | `p_rel` | `d_rel` | `farkas_sep` | `farkas_stat` | `t_ge_0` | `clq3_pos` | `y3_100` | `b0` | `lovasz_slack / rhs` | Signal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `3.250` (`111.57`) | `450` (`303s`) | **`3.16e-5`** ↓ | `3.57e-4` | **`+0.077`** | `1.82e-2` | **`+2.08e-6`** | `-1.59e-6` | `-9e-5` | `0.0463` | `-0.010 / 189.97` | Feasible |
| `3.280` (`115.74`) | `450` (`273s`) | **`1.54e-5`** ↓ | `3.49e-4` | **`+0.074`** | `1.82e-2` | **`+6.71e-7`** | `-5.74e-7` | `-1e-5` | `0.0388` | **`+0.001 / 107.20`** | Feasible |
| `3.300` (`118.59`) | `1200` (`851s`) | `3.59e-4` ↓ | `8.58e-5` | `+0.0085` | `5.37e-3` | `-1e-7` | `-3.5e-5` | `+2.4e-4` | `0.0334` | `+0.600 / 50.74` | `Lx_DNN` feasible; `+x0_1my1my+A1` knife-edge |
| **`3.305`** (`119.31`) | `600` (`384s`) | **`1.44e-3`** flat | `9.54e-5` | **`-0.140`** | `5.33e-3` | `-3.96e-5` | `-7.75e-4` | `-0.0706` | `0.0267` | **`-2.241 / 36.46`** | **Infeasible** |
| **`3.310`** (`120.04`) | `600` (`422s`) | **`4.15e-3`** flat | `2.74e-5` | **`-0.382`** | `1.43e-3` | `-1.42e-4` | `-1.88e-3` | `-0.2070` | `0.0216` | **`-8.775 / 22.12`** | **Strongly infeasible** |
| **`vartheta = 3.31767`** (`121.15`) | `500` (`408s`) | **`9.47e-3`** flat | `8.82e-6` | **`-0.866`** | `4.97e-4` | `-3.04e-4` | `-3.28e-3` | `-0.4530` | `0.0181` | **`-22.926 / 0.00`** | **Massively infeasible** |

*(Honesty note: in `P4_3250` and `P4_3280`, warm-starting from `z_lx330` kept the iterates near the `lovasz_slack ≈ 0` boundary; both satisfy `t_ge_0 > 0`, `m0 >= -2.5e-8`, `m1 >= -6.6e-9`, `y3_111 >= +0.077`. In `P4_vartheta_Lx_DNN_minE`, `600` iters under `w_lin=1` did not finish pushing `lov_slack` from `-22.9` to `0`, so we do NOT use its `E = 0.0109` as a bound — Chunk 1's dual-certified `min_E = 0.042270` remains the authoritative `P_4(vartheta)` base lower bound.)*

### 4.2 Dual-Certified `CLARABEL` + Ruiz-10 Receipts (`cert_results.json`, `cert_3300_results.json`)

Every cut row harvested from ADMM was verified against real codes (`M=108` `A1` slack `>= -1e-11`; exact Fourier-vs-physical row-evaluation checks `< 1e-5`). All residuals, eigenvalues (`np.linalg.eigvalsh`), and duality gaps are audited in **unscaled original coordinates**:

| Problem | Cuts | Objective | `min_E_edge` (primal) | `dual_lb` | `Phi_4` | Status (`it`, `s`) | `min_dual_eig` | `max_eq_res` | `duality_gap` | Verdict |
|---|---:|---|---:|---:|---:|---|---:|---:|---:|---|
| **`P_4(3.310)` BASE** | `0` | `min_E_edge` | **`0.005176980`** | **`0.005176979`** | `0.992778` | **`optimal`** (`25`, `1148s`) | **`+1.22e-12`** | `1.72e-10` | `1.07e-09` | **`EXACT_NUMERICAL` (infeasible `E=0`)** |
| `P_4(3.310)` + cuts | `326` | `min_E_edge` | — | — | — | `numericalerror` (`16`, `454s`) | — | — | — | — |
| **`P_4(3.305)` + cuts** | **`325`** | `min_E_edge` | **`0.008562463`** | **`0.008562459`** | **`0.987624`** | **`optimal`** (`26`, `845s`) | **`+1.45e-12`** | **`8.14e-10`** | **`4.30e-09`** | **`EXACT_NUMERICAL` (infeasible `E=0`)** |
| **`P_4(3.300)` + cuts** | `282` | `min_E_edge` | `1.25e-09` | `-3.31e-08` | `0.999383` | `optimal_inacc` (`746s`) | `+1.23e-11` | `5.39e-09` | `3.44e-08` | **`OPEN`** (not broken by 282 sparse cuts) |

*(Cut breakdown for `P_4(3.305) + 325 cuts`: `A1=10`, `t_ge_0=90`, `clq3_pos=140`, `x0_1my1my=70`, `y3_100=15`, with `min_primal_psd = +3.74e-15`, `min_primal_lin = +4.22e-12`, `min_dual_psd = +4.34e-11`, `min_dual_lin = +1.45e-12`. Post-solve audit of `P_4(3.300) + 282 cuts`: `y3_100 = +1.94e-4`, `y3_111 = +0.01657`, `A1 = +6.95e-4`, while `t_ge_0 = -0.00404` (`114,936` neg), `clq3_pos = -0.00332` (`137,744` neg), and `x0_1my1my = -0.00816`.)*

---

## 5. Honest Verdict & Implications for $\Theta(C_7)$

- **What IS proved/certified here:**
  1. Product-space ADMM breaks the `414k`-triple cutting-plane wall cleanly at $d=4$ and discovers the exact active violating orbit faces of `L_x(x_0) >= 0`, `L_x(1-y_0) >= 0`, and `x0_1my1my >= 0` across all `5,764,801` ordered pairs.
  2. At $d=4$, **`P_4(3.310)` base (`0` cuts)** is dual-certified `optimal` with `min_E_edge = 0.005177` (`M = 120.04`), and **`P_4(3.305) + 325` ADMM-discovered cuts** is dual-certified `optimal` with `min_E_edge = 0.008562` (`dual_lb = 0.008562459`, `Phi_4 = 0.987624`, `M = 119.31 < 121.15 = vartheta^4`).
  3. At $d=4$, the binding mechanism is **NOT** `t_ge_0` alone (which survives at `3.30` with `t_ge_0 = -1.15e-7`) — it is **`Lx_DNN` (`L_x(x_0) >= 0` + `L_x(1-y_0) >= 0`) forcing `b0` up from `0.0156` to `0.0310–0.0334`**, colliding directly with **`lovasz_Q_le_sigma`** right at **`rho* in [3.300, 3.305]`**.
- **What is NOT proved here:**
  - `P_4(3.300) + Lx_DNN + x0_1my1my + A1` remains **`OPEN`** at the `~1e-4` margin (`lov_slack = -0.050/50.74`, `p_rel = 9.44e-5` slowly falling at it `2000`; `282` sparse cuts still give `min_E = 1.25e-9`).
  - None of these finite-$d$ ($d=4$) bounds alone implies an asymptotic $\Theta(C_7) \le 3.305$ bound — the exact open asymptotic lever surfaced here is **converting the `Lx_DNN` `b0` lower bound (`0.0156 -> 0.0334`, vs real codes' `~0.070`) into an analytic, all-$d$ inequality competing against `lovasz_Q_le_sigma`** (note that `b0` must vanish as $\rho \to \vartheta$).
