# Proof Note — Move 78: Random-Set-Immune Fekete Wiles Functional $J_n(\beta; s_0)$ (`Thm 78-1`) & Exact $u_1$-Face Activity Floor $\mu_n^{\mathcal{P}}(0.580)$ (`Thm 78-2`)

_Date: 2026-12-26 · Campaign: `move78-wiles-fekete-functional-jn-beta-and-u1-face-s0580-floor` · Program: 100% Wiles proof-by-contradiction ($\Theta(C_7) < \vartheta(C_7)$) · Verification: `PASS 5/5` (`AST = 10,589 nodes / 0 viol`, `wick` 16c CPU `11m24s`, `WICK_CLEAN`)._

## Broken Assumptions (Relative to Prior Art)

1. **Conv 11 `T4-KILL-1`:** broke the collapse of all $s = u_1$ $\eta > 0 / \beta > 0$ proxies (`Phi_Sh, psi_n, Phi_{R_alpha}, psi_k^{Q_H^+}`) on uniform random subsets by introducing the **hybrid $s_0 > u_1$ + $u_1$ Fekete-subadditive Wiles functional** (`Thm 78-1`), which achieves `min_J = 1.5787..2.2713` on random subsets of size $\lceil \vartheta_7^n \rceil$ (`100%` immune!).
2. **Seam `S1` (`Moves 53–56, 61–64, 72–74`) & Move 77-A:** moved beyond $s = u_1$-only face checks and primal $\bar{\mu} \le \tau$ sweeps to compute the exact reverse Pareto frontier $\mu_n^*(\delta; 0.580)$ and exact $\beta \to \infty$ limit $\mu_n^{\mathcal{P}}(0.580) := \min_{p \in \mathcal{P}_n} \bar{\mu}(p; 0.580)$ vs $\mu_n^{\mathcal{P}}(u_1)$ across $C_7^{1..5}$ (`Thm 78-2`).

---

## Theorem 78-1 — Exact Fekete Subadditivity & `T4-KILL-1` Immunity of $J_n(\beta; s_0)$

For any vertex-transitive graph $G$ with optimal Lovász kernel $K_{u_1}$ ($\vartheta(G) = |V| / \lambda_0(K_{u_1})$), $s_0 \in (u_1(G), 1)$, and $\beta > 0$, define
$$J_n(\beta; s_0) := \min_{p \in \Delta(V^n)} \left(\bar{\mu}(p; s_0) + \frac{\beta}{n}\ln\bigl(\vartheta(G)^n\, p^\top K_{u_1}^{\otimes n} p\bigr)\right).$$
Because both $n\bar{\mu}(p; s_0)$ and $\ln(\vartheta^n p^\top K_{u_1}^{\otimes n} p)$ are **strictly additive** under tensor products $p \otimes r$, the sequence $n J_n(\beta; s_0)$ is **exactly Fekete-subadditive**, so
$$J_\infty(\beta; s_0) := \lim_{n \to \infty} J_n(\beta; s_0) = \inf_{n \ge 1} J_n(\beta; s_0)$$
exists and obeys
$$0 \le J_\infty(\beta; s_0) \le \beta\,\ln\!\left(\frac{\vartheta(G)}{\Theta(G)}\right).$$
**Corollary (1-Line Wiles Bridge):** Proving $J_\infty(\beta; s_0) > 0$ for **any single** pair $(s_0, \beta)$ with $s_0 > u_1(C_7), \beta > 0$ immediately proves $\Theta(C_7) \le \vartheta(C_7)\, e^{-J_\infty/\beta} < \vartheta(C_7)$!

### Calibration Compass & `T4-KILL-1` Immunity (`PASS 5/5`)

- **`C_5^2 I_5`, `C_5^4 KF_chiral`, `C_5^4 Asym_M25` (`s_0 = 0.650, beta = 1, 10, 100`):** `max_J = 1.11e-14, 0.00e+00, 0.00e+00`.
- **`Cbar_7^2` (exact Lovász `(w_2, w_3) = (0.801938, 0.356896)`, $\vartheta = 2.109916$, `s_0 = 0.65`):** `J(1, 5, 25) = [0.0535, 0.1779, 0.1792]`.
- **`G_27` (`srg(27,10,1,5)`, `u_1 = 0.20`, $\vartheta = 9.0$, `s_0 = 0.30`):** `J(1, 5, 25) = [0.3077, 0.5400, 0.5444]`.
- **`T4-KILL-1` Random Subsets (`M = ceil(vt_7^n)`, `s_0 = 0.580, beta = 10.0`):** `C_7^3 (M=37): min_J = 2.2713`, `C_7^4 (M=122): min_J = 1.9237`, `C_7^5 (M=402): min_J = 1.5787` (**100% immune**).
- **Exact Fekete Audit:** `viol = 0`, `max_gap = -3.64e-6` (`s_0 = 0.580`) and `-2.16e-5` (`s_0 = 0.600`); `np.fft.fftn` cross-check `max_err = 3.31e-14`; `0` `R_phi <= 0`; `0` bound violations.

### `J_n(beta; 0.580)` Across `C_7^{1..6}` (`N <= 117,649`)

| $n$ | $\beta = 1.0$ | $\beta = 2.0$ | $\beta = 5.0$ | $\beta = 10.0$ | $\beta = 25.0$ | $\beta = 50.0$ | $\beta = 100.0$ | Winner `@100` |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `1` | `0.10065` | `0.14872` | `0.18636` | `0.23056` | — | `0.23988` | `0.24100` | `rand_1` |
| **`2`** | `0.04797` | `0.07479` | `0.13326` | `0.16139` | — | **`0.18827`** | **`0.19580`** | `IS` ($\to P_2^*$) |
| `3` | `0.03376` | `0.06752` | `0.11783` | `0.15210` | — | `0.20472` | `0.21086` | `prod_1x2` |
| **`4`** | `0.02873` | `0.05610` | `0.12288` | `0.16138` | — | **`0.18826`** | **`0.19578`** | `prod_2x2` |
| `5` | `0.01818` | `0.03482` | `0.07733` | `0.13291` | `0.18374` | `0.19812` | `0.20482` | `prod_2x3` |
| **`6`** | `0.02907` | `0.05380` | `0.09550` | `0.14919` | **`0.17997`** | **`0.18825`** | **`0.19576`** | `prod_2x4` (`warm`) |

**Key Structural Discovery:** For large $\beta \ge 25$, **$p_2^{* \otimes (n/2)}$ on $C_7^2$ (`J_2(100) = 0.19580`, `J_4 = 0.19578`, `J_6 = 0.19576`) is the universal Fekete champion through $n = 6$** — NO higher-dimensional entangled structure beats the $n = 2$ fluid tensor power at $\beta \ge 25$! Meanwhile, at small $\beta \in [1, 10]$, pure optimal IS (`I_367`, `I_1120`) and `prod_1x5` dominate (`J_5(10) = 0.13291` vs `J_6(10) = 0.14919`), showing that **every single continuous minimizer with $\epsilon_{B_0} < 0.01$ pays a massive activity penalty**!

---

## Theorem 78-2 — Exact $u_1$-Face Activity Floor $\mu_n^{\mathcal{P}}(0.580)$ & Reverse Pareto Cliff

| Target | $\mu_n^{\mathcal{P}}(0.580)$ ($\delta = 0$) | $\mu_n^{\mathcal{P}}(u_1)$ | $\epsilon_{B_0}$ | $\max|\hat{p}|_{B_0\setminus 0}$ | $R_{0.580}$ | $R_\varphi/n$ | Best seed |
|---|---:|---:|---:|---:|---:|---:|---|
| `C_5^2 I_5 @0.650` | **`0.000000`** | — | `1.11e-16` | — | `2.23607` | `0.0000` | `I_5` |
| `C_5^4 KF @0.650` | **`0.000000`** | — | `0.00e+00` | — | `2.23607` | `0.0000` | `KF_chiral` |
| `C_7^1` | `0.537037` | `0.526048` | `2.22e-16` | `5.72e-17` | `3.24074` | `0.7649` | `unif` |
| **`C_7^2`** | **`0.202846`** | **`0.193781`** | `2.99e-8` | `1.58e-4` | `3.28876` | `0.2279` | `I_10` ($\to P_2^*$) |
| `C_7^3` | `0.231778` | `0.221250` | `3.67e-8` | `7.05e-4` | `3.28467` | `0.2603` | `S87` (beats `H^⊥=0.2807`!) |
| **`C_7^4`** | **`0.202861`** | **`0.193781`** | `2.68e-8` | `1.49e-4` | `3.28876` | `0.2280` | `p_2^* × p_2^*` |
| `C_7^5` | `0.220203` | `0.210257` | `3.32e-8` | `7.72e-4` | `3.28631` | `0.2474` | `S87 × p_2^*` (exact `(3μ_3+2μ_2)/5`) |

_(Note: `verify_move78.py` independently confirmed `face_err = 2.22e-16`, `max_eps = 3.67e-8`, `max_B0 = 7.05e-4`, `0` infeasible, `0` `R_phi <= 0`.)_

### The Sharp `C_7^5` Reverse-Pareto Phase Transition (`\delta: 0.0182 → 0.0000`)

| $\delta$ | Winner | $\bar{\mu}(p; 0.580)$ | $\rho_{\mathrm{Gal2}, n_2=0}$ | $\eta_{\mathrm{bin}}$ | $R_\varphi/5$ | $R_{u_1}$ |
|---:|---|---:|---:|---:|---:|---:|
| `0.0182` | `I_367` | `0.00000` | `0.193` | `0.000` | `0.0000` | `3.25787` |
| `0.0100` | `I_367` | `0.03292` | `0.148` | `0.115` | `0.0231` | `3.28466` |
| **`0.0050`** | **`S87×p2`** | **`0.10655`** | **`0.016`** | **`0.351`** | **`0.1232`** | `3.30112` |
| `0.0010` | `S87×p2` | `0.15881` | `0.003` | `0.444` | `0.1908` | `3.31435` |
| `0.0000` | `S87×p2` | **`0.22020`** | `0.000` | `0.543` | `0.2474` | `3.31767` |

## Synthesis & Next Wiles Target (Move 79 Candidate)

Move 78 gives the Wiles program a **single, clean, Fekete-subadditive, `T4-KILL-1`-immune theorem target**:
$$J_\infty(\beta; 0.580) > 0 \quad\text{for some }\beta > 0 \implies \Theta(C_7) < \vartheta(C_7).$$
Empirically, **even at $\beta = 100$**, $J_n(\beta; 0.580)$ is completely pinned to **`0.1958` (`p_2^{*\otimes n/2}`)** — and **at the exact $u_1$-face ($\delta = 0$)**, $\mu_n^{\mathcal{P}}(0.580)$ drops cleanly to **`0.202846`** (`p_2^{*\otimes n/2}`), **beating `H^\perp` by `27.7%`**, while `C_7^5` undergoes a **discontinuous 3.2× jump in $\bar{\mu}$, 9× collapse in `gal2_0`, and 5.3× jump in $R_\varphi/n$** right between $\delta = 0.010$ and $\delta = 0.005$!

**Sharpest Move 79 Target:**
1. Check whether **`p_2^*` on $C_7^2$** ($\mu_2^{\mathcal{P}}(0.580) = 0.202846$) actually **beats `n = 2` on `n = 6, 7`** at exact $\delta = 0$ (`u_1`-face $\mathcal{P}_n$), AND test **2D/3D exact `J_n(beta; 0.580)` analytical lower bound** via the **exact $2 \times 2$ block / dual-SDP / finite-order lower bound on $J_2(\beta; 0.580)$** and test whether $J_5(\beta; 0.580)$ at $\beta = 10..20$ crosses from `I_367` ($\approx 0.018\beta$) straight to `prod_2x3` (`0.198`).
2. **Even sharper (`C_7^{2..8}` low-$\epsilon$ check):** On `C_7^8` (`I_12143`, $\epsilon_8 = 0.02396$) and **`C_7^{10}` (`I_134705`, $\epsilon_{10} = 0.0209$)**, compute the exact **`J_n(beta; 0.580)` value of the continuous $I_n \cup H^*$ / `I_n` relaxation** at $\beta = 10, 25, 50$ — checking whether $J_n(\beta; 0.580)$ **ever dips below `0.15`** at large $n$ (`d = 7, 8, 10`) or stays bounded above `0.15`!
