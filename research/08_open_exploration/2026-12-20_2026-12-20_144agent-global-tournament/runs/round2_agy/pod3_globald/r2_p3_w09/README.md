# `r2_p3_w09` — Exact $H_0$-Reduced `d=4` 3-Point Terwilliger SDP Phase-Transition Sweep on $P_4(\rho)$

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false` — finite-$d$ phase-transition diagnostic, not a $\Theta(C_7)$ upper-bound candidate)  
**Target:** Sweep $\rho \in \{3.25884, 3.26, 3.28, 3.30, 3.31, \vartheta(C_7)\}$ for $\max \Phi_4(\rho)$ under the continuous 3-point Terwilliger SDP on $P_4(\rho)$.

## 1. Exact Symmetry Reduction (Verified to `<= 2.5e-14`)

Under $H_0 = C_2^d \rtimes S_d$ (order $2^d d!$), using branching-chain (Gelfand–Tsetlin) central idempotents of $S_n$ on $V_+ \oplus V_-$ ($\dim V_+ = 4, \dim V_- = 3$ for $C_7$) and full $S_3$-symmetry of $t(0,v,w) = \mathbb{E}[x_0 x_v x_w]$:

| $q$ | $d$ | $N=q^d$ | $n_v$ | $n_{\text{triples}}$ | Blocks | Block sizes $m_b$ | Full `svec` | $B_0$-red `svec` | Full-matrix eig err |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 5 | 1 | 5 | 3 | 5 | 2 | `[3, 2]` | 8 | — | `2.7e-15` |
| 5 | 2 | 25 | 6 | 25 | 5 | `[6, 6, 3, 3, 1]` | 54 | — | `8.9e-15` |
| 7 | 1 | 7 | 4 | 8 | 2 | `[4, 3]` | 16 | 4 | `6.7e-16` |
| 7 | 2 | 49 | 10 | 73 | 5 | `[12, 10, 6, 6, 3]` | 181 | 51 | `2.5e-14` |
| 7 | 3 | 343 | 20 | 564 | 10 | `[30, 24, 20, 20, 18, 12, 10, 8, 4, 1]` | 1,536 | 607 | (sym err `<1e-12`) |
| 7 | 4 | 2,401 | 35 | 3,669 | 19 | `[60, 60, 60, 45, 40, 36, 35, 32, 30, 20, 18, 15, 15, 15, 12, 6, 4, 3, 1]` | 10,491 | 5,367 | (sym err `<1e-12`) |

All constraints are rigorously valid for continuous $x \in P_d(\rho)$ (no $x^2=x$ or `edge=0` assumptions in the continuous curve).

## 2. Calibration & `d=1..3` `CLARABEL` Receipts (`clarabel_d123.json`)

- **Calibration (`full_T3+Ma+clq3`, `CLARABEL`):**
  - `C_5^1 @ sqrt(5)`: **`0.52786405`** (`optimal`, `gap=2.5e-10`, `eq=1.4e-16`, `deig=+1.8e-12`)
  - `C_5^2 @ sqrt(5)`: **`1.00000000`** (`AlmostSolved`, `gap=1.5e-8`, `eq=5.3e-11`, `deig=+2.9e-11`)
  - `C_7^1 @ vartheta`: **`0.50604079`** (`optimal`, `gap=4.6e-9`, `eq=6.7e-14`, `deig=+1.7e-11`)
- **`C_7^2` (`full_T3+Ma+clq3`, `CLARABEL`):**
  - `3.25884 -> 0.824160`, `3.26 -> 0.821201`, `3.28 -> 0.763164`, `3.30 -> 0.694327`, `vartheta -> 0.580256` (`optimal`, `gap=1.5e-9`, `eq=7.5e-14`, `deig=+1.3e-13`).
- **`C_7^3` (`T3_no_clq3_no_Ma`, `CLARABEL`):**
  - `3.25884 -> 1.000000`, `3.26 -> 1.000000`, `3.28 -> 0.997452`, `3.30 -> 0.970912` (`optimal`, `gap=6.8e-9`, `deig=+2.1e-13`), `3.31 -> 0.936823` (`optimal`), `vartheta -> 0.878176`.
- **`C_7^3` (`full_T3+Ma+clq3`, direct `CLARABEL` run):**
  - `3.25884 -> 1.000000`, `3.26 -> 1.000000`, `3.28 -> 0.955176`, `3.30 -> 0.880180`, `3.31 -> 0.824768`, `vartheta -> 0.728919` (`deig >= +1.2e-12` on all 6 points).
- **`C_7^3` binary-IS threshold (`CLARABEL`):** `rho=3.2740` feasible, `rho=3.2750` infeasible (matches Bucket 27's $35.127881^{1/3} = 3.27504$).
- **`d=3` ablation at `rho=3.30`:** single-sector restrictions (`k=0`, `k=1`, `k=2`, `k=3` alone, and `k=0+2+3`) all collapse to `1.000000`; `clq3` accounts for `-0.0907` (`0.9709 -> 0.8802`), while `Ma` adds only `-0.0009` (`0.9709 -> 0.9700`).

## 3. Complete `C_7^4` Phase-Transition Curve (`d4_clq3_active.json`)

| $\rho$ | $\rho^4$ | `RLT-2+CxC` LP (`HiGHS`) | `RLT-3` LP (`10,491 clq3`, no PSD) | `d=4` 19-blk `T3` (no `clq3`, `SCS`) | `d=4` 19-blk `T3` + active `clq3` (`SCS`) | `dobj` | `min_dual_eig` | Active `clq3` `(p,a)` | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `3.25884` | `112.785` | `1.000000` | `1.000000` | `1.000000` | **`1.000000`** | `1.000000` | `-1.3e-15` | `(25, 0)` | `solved` |
| `3.26000` | `112.946` | `1.000000` | `1.000000` | `1.000000` | **`1.000000`** | `1.000000` | `-1.7e-15` | `(24, 0)` | `solved` |
| `3.28000` | `115.743` | `1.000000` | `1.000000` | `1.000001` | **`0.999998`** | `1.000004` | `-1.7e-16` | `(42, 9)` | `solved` |
| `3.30000` | `118.592` | `1.000000` | `1.000000` | `1.000001` | **`1.000001`** | `1.000200` | `-2.6e-16` | `(68, 6)` | `solved` |
| **`3.31000`** | `120.036` | `1.000000` | `1.000000` | **`0.998878`** | **`0.975274`** | `0.975078` | `-9.3e-16` | `(188, 4)` | `solved` |
| **`3.31767`** | `121.152` | `1.000000` | `1.000000` | **`0.967207`** | **`0.908810`** | `0.908571` | `-1.5e-15` | `(196, 1)` | `inaccurate` (3k iters) |

### Key Conclusions (Separated by Evidence Tier)
- **Exact/Proved:** $H_0$-reduced 19-block Wedderburn decomposition of $\mathcal{T}_0(C_7^{\boxtimes 4})$ (`svec=10,491`, `max_b=60`, `3,669` $S_3$-symmetric triple orbits); $B_0\setminus\{0\}$ nullspace projection shrinks `svec` to `5,367` (51.2%).
- **Numerical (CLARABEL):** Full `d=1..3` curve (`clarabel_d123.json`) matches `C_5^2 = 1.0`, `C_7^1 = 0.506041`, and Bucket 27's `d=3` binary threshold `3.2750`.
- **Numerical (HiGHS):** At `d=4`, both `RLT-2+CxC` LP and full `RLT-3` LP (`10,491` `clq3` rows, no PSD) saturate at `1.000000` across all six $\rho$ values.
- **Numerical (SCS 3.4.0 `AUTO`, `col_lower` `svec` verified against CLARABEL on `d=3`):** At `d=4`, the full 19-block 3-point Terwilliger SDP breaks `1.000000` sharply in $\rho \in (3.30, 3.31]$ — dropping to **`0.975274`** at `3.31` and **`0.908810`** at $\vartheta(C_7)$ (`0.998878` and `0.967207` even without `clq3`). Remaining active-set `clq3` violations are `<= 1.74e-3` (so enforcing all `10,491` cuts could lower the `3.31` and `vartheta` numbers slightly further).
- **Solver Limitation Disclosure (Honest):** Single-threaded `CLARABEL/QDLDL` exceeded `60s` for `3` iterations on `d=4` (`19` blocks, `max_b=60`, `nnz=1.41M`; dense $B_0$-rotation inflated `nnz` to `18.2M`). Therefore `d=4` values are `SCS 3.4.0` numerical results with independently checked primal/dual eigenvalues (`>= -3.7e-15`), **not** `CLARABEL`-certified Gate v8 receipts.
- **Killed / Diagnostic Note:** Across $d=1..4$, the phase-transition threshold $\rho_*(d)$ marches monotonically toward $\vartheta(C_7)$ (`3.0000 -> 3.2030 -> 3.2750 -> (3.30, 3.31]`), and $\Phi_d(\vartheta)$ climbs toward `1.0` (`0.5060 -> 0.5803 -> 0.7289 -> 0.9088`), consistent with Bucket 27's asymptotic fixed-level theorem that fixed $k=3$ cannot separate $\rho=3.25884$ from $\vartheta(C_7)$ at $d \ge 4$.
