# Seam `S5(a)` / Bucket 44 Closeout — Exact All-$d$ Two-Sided $M_{\bar{0}}(\beta) \succ 0$ Proof on $C_7$ and $C_5$

**Date:** 2026-12-27 · **Status:** `closed` (`PROVED`, computer-assisted exact) · **Seam closed:** `S5(a)` / Bucket 44 (fixed-$k=3$ coupled $\vartheta_3^{S_3}$ asymptotics)

## 1. Theorem Statement

Let $n \in \{5, 7\}$, $m = (n-1)/2$, $\alpha_1 = \vartheta(C_n)/n$, $s_1(0)=1$, $s_1(\pm 1)=0$, $s_1(u) = \frac{\cos(\pi/n)+\cos(2\pi m u/n)}{1+\cos(\pi/n)}$, $g_1(u) = 1 - (s_1(u)-\delta_0(u))/\alpha_1$, $c = 1 - \min_u g_1(u)$, and $\beta = 1/c$. On $C_n^{\boxtimes d}$ ($N = n^d$), define Alpha-Audit's closed-form $S_3$-symmetric 3-point pseudo-moment lift:
$$s_d(u) := \delta_0(u) + \alpha_1^d\!\Big(1 - \prod_{j=1}^d g_1(u_j)\Big), \qquad x_0 := \beta\alpha_1^d, \qquad p_u := \beta x_0 s_d(u)\;(u\neq 0), \qquad q(0,u,v) := \frac{\beta^2 x_0}{\alpha_1^d}\,s_d(u)s_d(v)s_d(u-v)\;(u\neq v\neq 0).$$

**Theorem (Full Two-Sided Coupled $\vartheta_3^{S_3}$ Lower Bound):** For **all $d \ge 1$**, $(x_0, p, Q)$ satisfies $M_1 \succeq 0$, $M_0 \succeq 0$, the **two-sided complement localizer** $M_{\bar{0}} := M_1 - M_0 \succ 0$ (strictly positive definite on $\{1\} \cup (V \setminus \{0\})$, zero row/col at $u=0$), $S_3$-symmetry, $D_{2n}^d \rtimes S_d$-invariance, edge-zero, and all 8 Boolean 3-point nonnegativity inequalities. Consequently,
$$\vartheta_3^{S_3}(C_7^{\boxtimes d}) \ge \beta_7\,\vartheta(C_7)^d \quad\Big(\beta_7 = \frac{-2-2\rho+3\rho^2}{7} = 0.591009048506\ldots\Big), \qquad \vartheta_3^{S_3}(C_5^{\boxtimes d}) \ge \beta_5\,5^{d/2} \quad\Big(\beta_5 = \frac{2+\phi}{5} = 0.723606797750\ldots\Big)$$
for **all $d \ge 1$**, proving $\lim_{d\to\infty} \vartheta_3^{S_3}(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7)$ without vertex deletion (`F_del` / `F_cond`).

## 2. Proof Summary

1. **Exact Schur-complement decomposition on $V \setminus \{0\}$** (verified entrywise to `0/1` residual in exact $\mathbb{Q}(\phi)$ / $\mathbb{Q}(\rho)$ at $d = 1, 2$ and to `< 1e-95` in 110-digit `Decimal` by the independent verifier):
   Writing $S = (s_d(u-v)) = \alpha_1^d J_N + R_d$ ($R_d \mathbf{1} = 0$), $\tilde{s}_u = s_d(u)/\alpha_1^d \in [0, c]$, $D = \operatorname{diag}(\sqrt{\beta\alpha_1^d}\,\tilde{s}_u)$, and $w_u = p_u - x_0^2 = -x_0^2 \prod_{j=1}^d g_1(u_j)$,
   $$\frac{\mathrm{Schur}(M_{\bar{0}})}{x_0} = \beta R_d|_{V\setminus\{0\}} - \beta D R_d|_{V\setminus\{0\}} D + \operatorname{diag}\!\Big((1-\beta) - \alpha_1^d (\beta\tilde{s}_u)(1-\beta\tilde{s}_u)\Big) - \frac{1}{x_0^2(1-x_0)}\,w w^\top.$$
2. **All $d \ge 4$ monotone bound** (certified in 110-digit `Decimal` intervals):
   Since $0 \preceq R_d \preceq (1+|\mu|)I_N$ ($\mu = 1 - \hat{s}_1(\pm m) \in (-1, 0)$), $\beta d_u^2 \le \beta c \alpha_1^d = \alpha_1^d$, $t(1-t) \le 1/4$, and $\|w\|_2^2 = x_0^4(T_2^d - 1)$ with $T_2 = \sum_{u=0}^{n-1} g_1(u)^2$,
   $$\frac{\lambda_{\min}(\mathrm{Schur}(M_{\bar{0}}))}{x_0} \ge L_{\mathrm{mono}}(d) := (1-\beta) - \Big(\frac{5}{4}+|\mu|\Big)\alpha_1^d - \frac{\beta^2}{1-\beta\alpha_1^d}(\alpha_1^2 T_2)^d.$$
   Both $\alpha_1 \in (0, 1)$ and $\alpha_1^2 T_2 \in (0, 1)$, so $L_{\mathrm{mono}}(d)$ is strictly increasing in $d \ge 1$ and strictly positive at $d = 4$:
   - **$C_5$:** $\alpha_1^2 T_2 = 0.6583592135001261 < 1$, **`L_mono(4) >= +0.1098137810261597 > 0`**.
   - **$C_7$:** $\alpha_1^2 T_2 = 0.9164459732197986 < 1$, **`L_mono(4) >= +0.0495133239208690 > 0`**.
3. **All 8 Boolean 3-point inequalities for all $d \ge 1$:** $q \ge 0$, $p_u - q \ge 0$, $p_{u-v} - q \ge 0$ ($c\alpha_1 < 1$), $x_0 - p_u - p_v + q > 0$ ($2\alpha_1 < 1$), and $1 - 3x_0 + p_u + p_v + p_{u-v} - q > 0$ ($3\beta\alpha_1 < 1$).
4. **Base cases $d = 1, 2, 3$ certified strictly PD via exact Python-`int` Cholesky + Gershgorin** (zero float trust, zero matmul; `M_int - delta*I - L_hat*L_hat^T = E`, `||E||_inf + N*err < delta`):
   - `C_5`: `d=1` (`2,821,364.6×`), `d=2` (`167,521.6×`), `d=3` (`42,915.8×`).
   - `C_7`: `d=1` (`1,409,607.7×`), `d=2` (`160,492.5×`), `d=3` (`7,130.9×`).

### Verification details

The certifier now checks both final root brackets by exact rational substitution and encloses every fixed-point entry with directed rounding. For distinct nonzero indices the triple coefficient simplifies to $\beta^3$ since $x_0=\beta\alpha_1^d$. The integer residual budget includes the verified entrywise error.

As in the [original construction](../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/REPORT.md), set $p_0=x_0$ and reduce repeated indices by Boolean idempotence. The result concerns the stated two-sided three-point system. Indeed $\sum_u p_u=N x_0^2+(1-\beta)x_0$, so the extra fixed-size identity $\sum_u p_u=N x_0^2$ fails. A constant-factor lower bound squeezes the roots and leaves the ratio limit undecided.

## 3. Calibration & Honest Scope

- **`G_27` Calibration Compass:** On `G_27 = SRG(27, 10, 1, 5)`, `1 - shat_1 = -2.0` on `eig(A) = -5` (mult `6`), producing a negative Fourier mode `shat_2 = -3.0` at `d = 2` (zero conflict with Haemers $\Theta(G_{27}) \le 7 < 9$).
- **Honest scope:** Permanently closes **Seam `S5(a)` / Bucket 44** (fixed-$k = 3$ full two-sided coupled $\vartheta_3^{S_3}$ asymptotics on $C_7$ and $C_5$). Combined with the 2026-12-27 unrestricted $\alpha^*(C_7^2)=10$ and $\alpha^*(C_7^3)\le 35$ exact rational certifications, **Seam `S5` is now closed**. Does **not** settle growing-$k$ $\vartheta_k$ or $\Theta(C_7)$.

## 4. Files & Verification

- Certifier (pure stdlib, AST zero-matmul): [`checks/certify_m0bar_all_d.py`](checks/certify_m0bar_all_d.py)
- Certificate receipt: [`results/m0bar_all_d_cert.json`](results/m0bar_all_d_cert.json)
- Independent zero-shared-code verifier: [`checks/verify_m0bar_all_d.py`](checks/verify_m0bar_all_d.py) (audits AST zero-matmul, independent 110-digit Machin/Taylor trig + minimal polynomials, full `M_1`/`M_0`/`M_0bar`, exact-`int` Cholesky at independent scale `S_L=10^8`, `G_27` control, and JSON receipt cross-check).
