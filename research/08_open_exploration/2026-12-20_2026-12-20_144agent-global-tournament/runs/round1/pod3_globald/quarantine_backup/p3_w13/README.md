# `p3_w13` — Degree-$O(d)$ Global Polynomial-Method Duals on $P_d(\rho)$

**Pod:** `pod3_globald`  
**Status:** `killed` (negative structural result + exact dual-certified bounds at $d = 1..7$)  
**Candidate:** `false` (no Species 1/2 candidate passes the gate)

## Bottom Line

We tested global-in-$d$, degree-$O(d)$ polynomial-method duals on the exact $D_{14}^d \rtimes S_d$ Lee association scheme of $\mathbb{Z}_7^d$ ($N_d = \binom{d+3}{3} = 4, 10, 20, 35, 56, 84, 120$ classes for $d = 1..7$, avoiding any $7^d$ blowup), calibrated on $C_5^{\boxtimes d}$ ($d = 1..5$) and cross-checked against all 5 staged record codes ($d=4$: 108, $d=5$: 367, $d=6$: 1109, $d=7$: 3670 & 3686).

**Result:** **Killed (dominated by Buckets 10, 25, 26, 27).** Raising polynomial degree in the 2-point association scheme to $\Theta(d)$ does **not** break Bucket 25, and raising conditioning level to $k = O(d)$ does **not** break Bucket 27.

## What Was Proved / Exact Dual-Certified

1. **Exact Lee-scheme dominance (proved + verified to $1.172\times 10^{-13}$):**
   Any $D_{14}^d \rtimes S_d$-invariant 2-point polynomial dual on $P_d(\rho)$ — regardless of polynomial degree (up to full degree $d$ in the Lee scheme or degree $3d$ in Lee weight) — is a linear inequality in the 2-point orbit vector $a_{\mathbf{t}} = \mathbb{E}[x_u x_v]$. Because Bucket 25's LP already contains **all** $\binom{d+3}{3}$ Lee-scheme PSD eigenvalue inequalities $\lambda_{\mathbf{k}} = (P_d a)_{\mathbf{k}} \ge 0$, it dominates every degree-$O(d)$ 2-point polynomial dual.

2. **Exact degree-$m$ Delsarte dual scaling on $C_7^{\boxtimes d}$ ($d = 1..7$) and $C_5^{\boxtimes d}$ ($d = 1..5$):**
   - Full multivariate Krawtchouk degree $m < d$: **`INFEASIBLE`** for every $d = 2..7$.
   - Full multivariate Krawtchouk degree $m = d$: **exact** $\vartheta(C_7)^d$ (`3.3176672074/dim` for all $d = 1..7$; $C_5$: `2.2360679775/dim` for all $d = 1..5$), with optimal dual polynomial exactly equal to the $d$-th Kronecker power $\vartheta^d K_{\text{Lov}}^{\otimes d}$ (`c_b0_share = 1.00000000`, degree-$m$ weight exactly $\binom{d}{m}(\vartheta - 1)^m$).
   - Symmetric $\{2,3\}$-weight $r = t_2 + t_3$ projection (constant on all $r$-shells including $r=0$): **`INFEASIBLE`** for all $d = 1..7$. Free on edges (`r_ne`): equals $\vartheta(C_7)^d$ for all $d = 1..7$.
   - Symmetric Lee-weight $\ell = t_1 + 2t_2 + 3t_3$ (degree $3d$): blows up `3.31767 -> 4.81909 -> 5.45770 -> 5.80807 -> 6.02900 -> 6.18093 -> 6.29179` per dim.

3. **Exact Bucket 25 RLT-2+PSD extension to $d = 1..7$ (`102/102` dual-certified, max stationarity residual `1.172e-13`):**

   | $d$ | $\rho=\vartheta$ (`cc` \| `cc+edge0`) | $\rho=3.30$ (`cc` \| `cc+edge0`) | $\rho=3.28$ (`cc` \| `cc+edge0`) | $\rho=3.26$ (`cc` \| `cc+edge0`) |
   |---:|---:|---:|---:|---:|
   | 1 | `0.5060` \| `INF` | `0.5352` \| `INF` | `0.5572` \| `INF` | `0.5803` \| `INF` |
   | 2 | `0.6711` \| `INF` | `0.7990` \| `INF` | `0.8617` \| `INF` | `0.9082` \| `INF` |
   | 3 | `0.9394` \| `INF` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` |
   | 4 | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` |
   | 5 | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` |
   | 6 | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` |
   | 7 | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` | `1.0000` \| `1.0000` |

   - Adding $k$-subcube $\alpha(C_7^k) \times x_0$ RLT cuts ($k = 1, 2, 3$) leaves $\Phi_4 = \Phi_5 = \Phi_6 = \Phi_7 = 1.000000$ (dual-certified, residual `0.0`) at both $\rho = \vartheta$ and $\rho = 3.30$.
   - Continuous `cc` $\Psi_d$ / $E_{\text{edge}}$: at $\rho = \vartheta$, `Psi <= 0.951083, 0.938082, 0.983708` (`E_edge >= 0.445042, 0.266986, 0.044352`) for $d=1,2,3$, then `1.000000` / `0.000000` for $d=4..7$. At $\rho = 3.30$, saturation already happens at $d=3$.
   - **$C_5$ calibration passed:** `C5^1` gives `base=0.618034, cc=0.527864, cc+edge0=INFEAS`; `C5^2..C5^4` all give `1.000000`.

4. **Proportional-$k$ ($k = O(d)$) conditioning kill (Bucket 27):**
   The vertex-deletion lower bound $1 - (k-1)(3/7)^d$ decays exponentially to $1$ for every sub-exponential $k = o((7/3)^d)$. Even at $k = 2d$: `0.6064 (d=3) -> 0.7639 (d=4) -> 0.8699 (d=5) -> 0.9318 (d=6) -> 0.9655 (d=7) -> 0.9960 (d=10) -> 1.0000 (d=20)`. Allowing a 5% gap below $\vartheta(C_7)^d$ needs $k \ge 20$ ($d=7$), $241$ ($d=10$), $1{,}144{,}211$ ($d=20$).

5. **Boolean subcube-$\alpha$ fiber recursion (Boolean $\alpha(C_7^d)$ only, not continuous $P_d(\rho)$):**
   Starting from exact $\alpha(C_7^3) = 33$, $\lfloor \frac{7}{2}\alpha_{\text{ub}}(d-1)\rfloor$ yields `115 (d=4, beats 121.152)`, `402 (d=5, loses to 401.943)`, `1407 (d=6, loses to 1333.512)`, `4924 (d=7, loses to 4424.149)`.

## Diagnostics: Pseudo-Moment $a^*$ vs. Staged Record Codes ($d = 4..7$)

- On Bucket 25's optimal $\Phi_d = 1$ pseudo-moment $a^*$ (`cc+edge0`, $d = 4..7$), every 2-point diagnostic is already satisfied and slack: `E[g(1-g)] = 0.00000`, `min_lam(a^2) > 0` (Schur-square PSD), `min_gcorr` grows `0.0088 -> 0.0085 -> 0.0581 -> 0.0801`, `E[Z0^2]/(2^d E[Z0])` shrinks `0.2796 -> 0.2139 -> 0.1385 -> 0.1022`, and `E[subcube_k | x_0=1] << {3, 10, 33}` (e.g., `d=7`: `(1.44, 2.64, 5.80)`).
- All 5 staged record codes passed exact zero-conflict verification (`max_y <= 1`, `Z_0|_I = 1`, Lovász slack ratio `1.0000`), with `Z0_max / 2^d` = `7/16, 11/32, 21/64, 40/128, 43/128`, `b_0` Parseval share dropping `0.0725 -> 0.0606 -> 0.0444 -> 0.0175 / 0.0205`, and `E_add` climbing to `12.21x` random at $d=7$ (`M=3670`).

## What Is Only Numerical vs. Proved

- **Proved (elementary algebra):** Lee-scheme 2-point dominance by Bucket 25; exact Kronecker-power feasibility of $\vartheta^d K_{\text{Lov}}^{\otimes d}$ (verified to $10^{-11}$); $1 - (k-1)(3/7)^d \to 1$ for $k = o((7/3)^d)$; Boolean subcube-$\alpha$ recursion from $\alpha(C_7^3)=33$.
- **Numerical (dual-certified LP):** All 102/102 RLT-2+PSD LP bounds (max stationarity residual `1.172e-13`), Delsarte degree-scaling tables, pseudo-moment diagnostics, and record-code FFT audits.
- **Not tested:** True $\ge 3$-point (degree $\ge 4$ in $x$) Lasserre/Terwilliger SDPs at $d \ge 4$ or non-2-point analytic bounds outside the $a_{\mathbf{t}}$ moment vector.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w13/script.py
```
