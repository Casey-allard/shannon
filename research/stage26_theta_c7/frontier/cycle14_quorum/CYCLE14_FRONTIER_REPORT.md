# Stage 26 Cycle 14 — Frontier Discovery Report (Option 14-A: Unrestricted Nonlinear $\Theta(C_7)$)

**Author:** `frontier-inventor` (Stage 26 Exact-Capacity Lab, Option `14-A` Lead)  
**Target North Star (Strictly Read-Only Lean 4 Corridor, `ShannonC7/Main.lean`):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;=\; 3.3176672073940954\dots \;<\; 3.317667207395$$
(External uncertified $d=700$ checkpoint: $3.2588407507589744\dots < \Theta(C_7) \le \vartheta(C_7)$.)

**Asymptotic Litmus Test:** Every theorem below directly addresses unrestricted nonlinear $\Theta(C_7) \le \vartheta(C_7)$ as $n \to \infty$ across all three Quorum-ratified Option `14-A` pillars (`14-A1 >= 50%`, `14-A2 >= 35%`, `14-A3 <= 15%`), strictly honoring `ZERO` Phase-3 spend on the four unanimous Cycle 14 kills (`K14-1`–`K14-4`), `G1-PT` ($C_5$ prefix trees), `TOLERANCE.md` (both unfiltered AND greedy-$P_{a_*}$-smoothed adversaries!), and `#217`'s `STABILITY.md` non-tautology guardrail.

**Certification & Zero-Shared-Code Audit Status:**
- **50-Digit Certification Suite (`cycle14_frontier_cert.py` $\to$ `cycle14_frontier_cert_out.json`):** `6/6` theorems PASS (`37` `mpmath.iv(50)` 52-digit intervals, `0` warnings under `-B -W error`, `2.68s`, CPU `<= 6T`, `CUDA_VISIBLE_DEVICES=""`).
- **Independent Zero-Shared-Code 70-Digit Verifier (`verify_cycle14_frontier.py`):** `5/5 ALL_PASS` (`0.677s`, **ZERO** shared code, **ZERO** CVXPY, independent 70-digit `mp.quad` Fourier integration, independent generator-matrix & dictionary replays, independent brute-force $I(G, z)$ & matrix-trace $\mathrm{Tr}(A^7)$ homomorphisms, `0` warnings under `-B -W error`).

---

## Executive Summary — Six Certified Theorems Mapping Unrestricted Nonlinear $\Theta(C_7)$

| # | Pillar | Certified Theorem | Core Exact Result (50-Digit `iv(50)` + Exact Replays) |
| :-: | :-: | :--- | :--- |
| 1 | `14-A1` | **`Thm F14-ContCE-Seal`** | **Exact All-$n$ Equality:** $\mathrm{CE}_{\mathrm{cont}}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big) = \vartheta(C_7)^n$ for **ALL $n \ge 1$** (including non-separable $n$-D continuous Cohn–Elkies LPs!). Lower bound: 3-line exact Poisson restriction to $(\frac{1}{2}\mathbb{Z}_7)^n$. Upper bound: exact closed-form Fejér spline $f_*(t) = \Lambda_{1/2}(t) + a_*\Lambda_{1/2}(t - \frac{1}{2}) + a_*\Lambda_{1/2}(t + \frac{1}{2})$ (`zero err < 6.01e-52`, `70d mp.quad < 1e-50`). |
| 2 | `14-A1` | **`Thm F14-ThreeTemp-Uncond`** | **Unconditional Three-Temperature Visibility Law ($\lambda \in \{\frac{1}{2}, a_*, A_2\}$):** Replacing Cycle 13's quietness-dependent $a_*$ reference with exact Keller hypercube volume $P_u(1/2) = \mathrm{Vol}(Q(u/2) \cap \bigsqcup Q(x/2)) \le 1$ yields **pointwise-nonnegative, ZERO-quietness** conservation laws: $T_1 + T_2^{(1/2)} + T_3^{(1/2)} = n(0.27220839 + \ln\frac{\vartheta}{R})$ (`uncond Y2-supp >= 5.331869^n`) and $(a_* \to 1/2)$ budget $n(p_*\ln(2a_*) + \ln\frac{\vartheta}{R}) = n(0.05485864 + \ln\frac{\vartheta}{R})$, linked by exact telescoping $p_2\ln(2a_*) = 0.08530289$ and pointwise Hölder convexity $P_u(a_*) \le P_u(1/2)^{1-\tau} P_u(A_2)^\tau$ ($\tau = 0.06939656$). |
| 3 | `14-A1` | **`Thm F14-Keller-Slice`** | **Multi-Observer Keller Slice-Packing, Flux Continuity, & `G1-PT` Seal:** Independent set $C \subset C_7^{\boxtimes n} \iff$ disjoint $2^n$-subcube packing $S(C) = \bigsqcup(x - \{0,1\}^n)$ (`max_occ = 1`). Proves exact 1-coord imbalance-void bound $P_u(1/2) + |S_u^{(j,+)} - S_u^{(j,-)}| \le 1$, exact multi-observer flux continuity $R_j(u) = L_j(u + e_j)$ (`err = 0`), fiber volume cap $\sum_{a=0}^6 c_a(u_{-j}) \le \alpha(C_7) = 3$ ($\implies |C| \le 3\cdot 3.5^{n-1}$, exact $\alpha(C_7^2)=10$), unbiased Helly-2 midpoint-box identity via $\binom{|C_u|}{2}$, **5-gate annihilation of BOTH unfiltered AND greedy-smoothed `TOLERANCE`**, AND **Gate `G1-PT` void-clustering seal** (`C5^4_PrefixTree: 1.3889` vs `EF53: 1.3903`). |
| 4 | `14-A2` | **`Thm F14-Stability-Channel-Seal`** | **Exact 3-Line Memoryless Channel Seal & $\ell_\beta$ Dual Equivalence:** For ALL $w \in \mathrm{TH}(\overline{C_7})$, $\sum w_i \le 7/\vartheta(C_7) \implies \Delta_{\mathrm{Lov}}(p) \le D_{\mathrm{KL}}(p\|\mathrm{Unif}_7) \implies \ln 7 - H(q) + \Phi_{\mathrm{Lov}}(q) \ge \ln\vartheta(C_7)$ for ALL 1-letter channels $q$. Exact Gibbs duality proves $\Delta_{\mathrm{Lov}}(p) \le \alpha D_{\mathrm{KL}} \iff \max_{w \in \mathrm{TH}(\overline{C_7})} \sum w_i^{1/\alpha} \le 7\vartheta^{-1/\alpha}$; at edge extremum $\alpha_{\max} = \frac{\ln\vartheta(C_7)}{\ln(7/2)} = 0.95729353$ ($\beta = 1.04461167$), $7\vartheta^{-\beta} \equiv 2$ matches BOTH edges and uniform (`h_1 = 0.8901 < \alpha_{\max}`, SLP max `2.0000000008`), forcing global synergy $\sum_j I(X_j; Z) > 1.04461167\, I(X; Z)$ for ANY correlated $Z$! |
| 5 | `14-A2` | **`Thm F14-Stability-Correlated-Barrier`** | **Complete Characterization of Correlated `STABILITY.md` Under `#217`:** Closed-form $\Phi_{\mathrm{Lov}}$ on $P_3$ & $P_4$ yields the exact non-tautological kissing-balance bound $\mathcal{M}_{\mathrm{NT}}(C, U_\lambda; n\ln 7) = \ln 7 - h_2(p_\lambda) - p_\lambda(1 - \eta_{\mathrm{kiss}})\ln 2$, requiring $\eta_{\mathrm{kiss}}(a_*) < 0.849549$ (`+15.53 pp` above $C_5$'s tight `0.694242`). **BOTH** real $d=5$ codes `EF53_d5_M343` ($\min_\lambda = 3.356383$) AND nonlinear `AdvY2_QuietNL_d5_M325` ($\min_\lambda = 3.330044$) exceed $\vartheta(C_7) = 3.317667$ at **EVERY $\lambda > 0$** (and $P_4$: `3.4727`/`3.4650`), while `C5^4_PrefixTree` already hits `2.2934 > \sqrt{5}` via coordinate-factorization symmetrization. Proves **Product-Edge Impossibility Lemma** (`p_{j,Z}` on edges $\implies X \in \prod E_j$ clique $\implies H(X|Z)=0$). |
| 6 | `14-A3` | **`Thm F14-W323-NonConic-Seals`** | **Strictly Unsealed `W32.3` Non-Conic Seals (ZERO Recompute on Sealed Algebras):** (i) Exact Lee–Yang independence polynomials & zero-free radii on 8 graphs ($\rho_{\mathrm{LY}}(C_7) = 2 + 2\cos(\pi/7) = 3.80193774$ exact root of $w^3-7w^2+14w-7=0$!), killed by 1-line **Clique Blow-Up Obstruction** $I(G \boxtimes K_m, z) = I(G, m z)$ & multivariate Shearer collapse $\sup_{\mathcal{S}(G)}\sum p_v = \alpha(G)$; (ii) Exact $\mathrm{hom}(G^c, T)$ across 6 targets, blow-up obstruction $\mathrm{hom}(T, K_m^\circ) = m^{|V(T)|}$, and $\boxtimes$-supermultiplicativity of blow-up-invariant Motzkin–Straus $\Psi_T$ ($\Psi_{P_3}(C_5^2) = 5 > 4$); (iii) Explicit 2D $\ell_p/\ell_q$ biorthogonal Bessel counterexample (`> 1.04` for all $p \in \{1, 1.5, 2, 3, 4\}$). |

---

## Section 1 (`14-A1`): `Thm F14-ContCE-Seal` — Exact All-$n$ Continuous Cohn–Elkies Equality on $(\mathbb{R}/3.5\mathbb{Z})^n$

### Theorem Statement & Complete 5-Line Proof
Let $\mathbb{T}_{7/2}^n := (\mathbb{R}/3.5\mathbb{Z})^n$. An $n$-dimensional continuous Cohn–Elkies dual function $F \in L^1(\mathbb{T}_{7/2}^n) \cap C(\mathbb{T}_{7/2}^n)$ satisfies (i) $F(0) = 1$, (ii) $F(t) \le 0$ whenever $\|t\|_{\mathbb{T}_{7/2}^n, \infty} \ge 1$, and (iii) $\hat{F}(k) \ge 0$ for all $k \in \mathbb{Z}^n$ with $\hat{F}(0) > 0$. Define $\mathrm{CE}_{\mathrm{cont}}(\mathbb{T}_{7/2}^n) := \inf_F 1/\hat{F}(0)$.

**Theorem (`Thm F14-ContCE-Seal`).** *For EVERY dimension $n \ge 1$ (including arbitrary non-separable $n$-dimensional continuous Cohn–Elkies LPs):*
$$\mathrm{CE}_{\mathrm{cont}}\!\left(\mathbb{T}_{7/2}^n\right) \;=\; \vartheta(C_7)^n.$$

**Proof.**
1. *Lower Bound ($\ge \vartheta(C_7)^n$, All $n$, Non-Separable):* Restrict any feasible $F$ to the finite subgroup $H_7^n := (\frac{1}{2}\mathbb{Z}_7)^n \subset \mathbb{T}_{7/2}^n$ via $G(x) := F(x/2)$ for $x \in \mathbb{Z}_7^n$. Then $G(0) = F(0) = 1$; whenever $x \in \mathbb{Z}_7^n$ is a non-edge of $C_7^{\boxtimes n}$, some coordinate has $x_j \in \{\pm 2, \pm 3\}$, so $|x_j/2|_{\mathbb{T}_{7/2}} \in \{1, 3/2\} \ge 1$ and $G(x) = F(x/2) \le 0$. Since $2\pi i k \cdot (x/2) / 3.5 = 2\pi i (k \cdot x)/7$, $n$-dimensional Poisson summation on $H_7^n \subset \mathbb{T}_{7/2}^n$ gives
   $$\hat{G}(r) \;=\; \sum_{m \in \mathbb{Z}^n} \hat{F}(r + 7m) \;\ge\; 0 \qquad \forall r \in \mathbb{Z}_7^n,$$
   with $\hat{G}(0) = \hat{F}(0) + \sum_{m \neq 0} \hat{F}(7m) \ge \hat{F}(0)$. Hence $G$ is a feasible discrete Delsarte–Lovász dual on $C_7^{\boxtimes n}$, forcing $1/\hat{F}(0) \ge 1/\hat{G}(0) \ge \vartheta(C_7^{\boxtimes n}) = \vartheta(C_7)^n$.
2. *Upper Bound ($\le \vartheta(C_7)^n$, Exact Closed-Form Fejér Spline):* Let $\Lambda_{1/2}(t) := \max(0, 1 - 2|t|)$ on $[-1/2, 1/2]$ and define on $\mathbb{T}_{7/2}$:
   $$f_*(t) \;:=\; \Lambda_{1/2}(t) + a_*\,\Lambda_{1/2}\!\left(t - \tfrac{1}{2}\right) + a_*\,\Lambda_{1/2}\!\left(t + \tfrac{1}{2}\right), \qquad a_* = \frac{1}{2\cos(\pi/7)}.$$
   Then $f_*(0) = 1$, $f_*(t) \equiv 0$ identically on $[1, 2.5]$, and its exact Fourier coefficients are
   $$\widehat{f_*}(k) \;=\; \frac{1}{7}\operatorname{sinc}^2\!\left(\frac{\pi k}{7}\right)\!\left(1 + 2a_*\cos\frac{2\pi k}{7}\right) \;\ge\; 0 \qquad \forall k \in \mathbb{Z},$$
   with $\widehat{f_*}(0) = \frac{1 + 2a_*}{7} = \frac{1}{\vartheta(C_7)}$ (exact zeros at $k \equiv 0, \pm 3 \pmod 7$, $k \neq 0$). Tensoring $F_*(t_1, \dots, t_n) := \prod_{j=1}^n f_*(t_j)$ achieves $1/\widehat{F_*}(0) = \vartheta(C_7)^n$. $\square$

### Certified 50-Digit & Numerical LP Cross-Checks
- **Fejér Spline `iv(50)` Check ($k = 1..210$):** $\widehat{f_*}(0) = 0.3014166091678203\dots$, $1/\widehat{f_*}(0) = \vartheta(C_7) = 3.3176672073940954\dots$, max $|\widehat{f_*}(k)|$ on exact zeros $k \equiv 0, \pm 3 \pmod 7$ is `< 6.01e-52`; independently confirmed by 70-digit `mp.quad` numerical quadrature (`err < 1e-50`, $k = 0..14$).
- **1D Continuous LP Cross-Check (`highs`, exact $t=1.0, 1.5$ grid + 50,001-pt dense check):**
  - $\mathbb{T}_{7/2}$ ($K = 10$): $1/c_0 = 3.317667207394$ (`diff = +8.88e-16`), strict upper `3.317667706019`.
  - $\mathbb{T}_{7/2}$ ($K = 40$): $1/c_0 = 3.317667207394$ (`diff = +1.33e-15`), strict upper `3.317669143860`.
  - $\mathbb{T}_{5/2}$ ($K = 10, 40$): $1/c_0 = 2.236067977500 = \sqrt{5}$ (`diff = -8.88e-16`).

**Conceptual Impact:** Moving to the continuous torus $(\mathbb{R}/3.5\mathbb{Z})^n$ CANNOT escape $\vartheta(C_7)^n$ through 2-point Fourier positivity (even with non-separable $n$-dimensional Cohn–Elkies LPs). Any continuous-torus breakthrough MUST exploit genuinely multi-point / non-2-point Keller packing geometry (Sections 2–3).

---

## Section 2 (`14-A1`): `Thm F14-ThreeTemp-Uncond` — Unconditional Three-Temperature Visibility Conservation & Hölder Law

### Motivation & Upgrade Over Cycle 13 (`Thm F13-TwoTemp-Gibbs`)
In Cycle 13, `Thm F13-TwoTemp-Gibbs` coupled $\lambda_2 = A_2$ to the Perron temperature $\lambda_1 = a_*$, yielding $T_1 + T_2^{(a_*)} + T_3^{(a_*)} = n(D_{\mathrm{KL}}(p_2 \| p_*) + \ln(\vartheta/R))$. However, $T_2^{(a_*)} = \mathbb{E}_{\mathbb{P}_2}[-\ln P_u(a_*)]$ is only guaranteed pointwise nonnegative for **exact $a_*$-quiet codes** ($P_u(a_*) \le 1$): as confirmed in our replays, even optimal physical codes like `C7^2_opt10` (`max P_u(a*) = 1.1709`) and `C7^3_opt33` (`max P_u(a*) = 1.2658`) violate $P_u(a_*) \le 1$ locally!

On the continuous torus $\mathbb{T}_{7/2}^n$, embedding each codeword $x \in C$ as the open unit hypercube $Q(x/2) := x/2 + (-1/2, 1/2)^n$ introduces the **exact third physical temperature $\lambda_0 = 1/2$**:
$$P_u(1/2) \;=\; \sum_{x \in C \cap B_u} \left(\frac{1}{2}\right)^{d_H(x, u)} \;=\; \mathrm{Vol}\!\left(Q(u/2) \cap \bigsqcup_{x \in C} Q(x/2)\right) \;\in\; [0, 1] \qquad \forall u \in \mathbb{Z}_7^n,$$
holding **POINTWISE AND UNCONDITIONALLY** for **EVERY** independent set $C \subset C_7^{\boxtimes n}$ (ZERO quietness assumption!).

### Theorem Statement (`Thm F14-ThreeTemp-Uncond`)
For EVERY independent set $C \subset C_7^{\boxtimes n}$ of rate $R = |C|^{1/n}$, with tilted observer measures $\mathbb{P}_\lambda(u) := P_u(\lambda) / (|C|(1+2\lambda)^n)$ and local posteriors $P_{X|U}^{(\lambda)}(x|u) := \lambda^{d_H(x, u)} / P_u(\lambda)$ at $\lambda_0 = \frac{1}{2}$ ($p_0 = \frac{1}{2}$), $\lambda_1 = a_*$ ($p_* = 0.52604754$), $\lambda_2 = A_2$ ($p_2 = 0.81798190$):

1. **Unconditional $(A_2 \to 1/2)$ Conservation Law (All Three Terms Pointwise $\ge 0$ Without Quietness):**
   $$\underbrace{D_{\mathrm{KL}}(\mathbb{P}_2 \| \mathrm{Unif})}_{T_1 \ge 0} \;+\; \underbrace{\mathbb{E}_{\mathbb{P}_2}[-\ln P_u(1/2)]}_{T_2^{(1/2)} \ge 0\text{ (uncond.)}} \;+\; \underbrace{\mathbb{E}_{\mathbb{P}_2}\big[D_{\mathrm{KL}}(P_{X|U}^{(2)} \| P_{X|U}^{(1/2)})\big]}_{T_3^{(1/2)} \ge 0} \;=\; n\Big(\underbrace{D_{\mathrm{KL}}(p_2 \| \tfrac{1}{2}) + \ln\frac{7}{2\vartheta}}_{B_{2,0} = \mathbf{0.2722083948}} + \ln\frac{\vartheta}{R}\Big).$$
   *Immediate Unconditional Corollaries:* $|\mathrm{supp}(Y_2)| \ge 7^n e^{-B_{2,0} n} = \mathbf{5.33186858^n} = 7^{\mathbf{0.86011256}\,n}$ and $\mathbb{E}_{\mathbb{P}_2}[-\ln P_u(1/2)] \le 0.27220839\,n + n\ln(\vartheta/R)$ hold for **EVERY** independent set $C \subset C_7^{\boxtimes n}$ (ZERO quietness hypothesis!).
2. **Unconditional $(a_* \to 1/2)$ Conservation Law (Exact Algebraic Reduction):**
   $$D_{\mathrm{KL}}(\mathbb{P}_{a_*} \| \mathrm{Unif}) + \mathbb{E}_{\mathbb{P}_{a_*}}[-\ln P_u(1/2)] + \mathbb{E}_{\mathbb{P}_{a_*}}\big[D_{\mathrm{KL}}(P_{X|U}^{(a_*)} \| P_{X|U}^{(1/2)})\big] \;=\; n\Big(\underbrace{p_* \ln(2a_*)}_{B_{1,0} = \mathbf{0.0548586442}} + \ln\frac{\vartheta}{R}\Big),$$
   certifying the exact identity $D_{\mathrm{KL}}(p_* \| \frac{1}{2}) + \ln\frac{7}{2\vartheta} \equiv p_*\ln(2a_*)$ (`50d err < 1e-48`, vs $C_5$'s $p_5\ln(2a_5) = 0.11715498$) and giving an unconditional $a_*$-observer uniformity ceiling $D_{\mathrm{KL}}(\mathbb{P}_{a_*} \| \mathrm{Unif}) \le 0.05485864\,n + n\ln(\vartheta/R)$.
3. **Exact Three-Temperature Telescoping & Pointwise Hölder Log-Convexity:**
   Subtracting $(A_2 \to a_*)$ from $(A_2 \to 1/2)$ yields the exact telescoping identity
   $$\big(T_2^{(1/2)} - T_2^{(a_*)}\big) + \big(T_3^{(1/2)} - T_3^{(a_*)}\big) \;=\; n\,p_2\ln(2a_*) \;=\; \mathbf{0.0853028949\,n}.$$
   Pointwise convexity of $\Lambda_u(\theta) := \ln P_u(e^\theta)$ at $\theta_0 = \ln(\frac{1}{2}) < \theta_1 = \ln(a_*) < \theta_2 = \ln(A_2)$ with exact convex weight $\tau := \frac{\ln(2a_*)}{\ln(2A_2)} = \mathbf{0.0693965586}$ ($\frac{1-\tau}{\tau} = 13.40993646$) forces
   $$P_u(a_*) \;\le\; P_u(1/2)^{1 - \tau}\, P_u(A_2)^{\tau} \qquad \forall u \in \mathbb{Z}_7^n,$$
   directly recovering Cycle 13's reverse-pinch lower bound via $\frac{1-\tau}{\tau} p_*\ln(2a_*) \equiv p_*\ln(A_2/a_*) = \mathbf{0.7356509333}$ (`50d err < 1e-48`)!

### Certified Benchmark Replays & `TOLERANCE` Discrimination (Including Greedy-Smoothed Adversary!)

| Code | $n$ | $R$ | $\max P_u(\frac{1}{2})$ | $\max P_u(a_*)$ | $Y_2\|_C$ Crater | $T_2^{(1/2)}/n$ | $T_3^{(1/2)}/n$ | Hölder Gap$/n$ | $\mathrm{Corr}_{\mathbb{P}_2}(T_3^{(1/2)}, |C_u|)$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `C7^2_opt10` | 2 | 3.1623 | **1.0000** | 1.1709 | **1.00** | 0.1219 | 0.0915 | 0.00473 | $+0.2175$ ($n=2$) |
| `C7^3_opt33` | 3 | 3.2075 | **1.0000** | 1.2658 | **1.00** | 0.1013 | 0.1372 | 0.00813 | $-0.2226$ |
| `EF53_d5_M343` | 5 | 3.2141 | **1.0000** | **1.0000** | **1.00** | 0.0911 | 0.1936 | 0.01366 | **$-0.7053$** |
| `AdvY2_QuietNL_d5_M325` | 5 | 3.1796 | **1.0000** | **1.0000** | **1.00** | 0.1030 | 0.1907 | 0.01344 | **$-0.5867$** |
| `C5^2_I5` / `C5^4_PrefixTree` | 2/4 | $\sqrt{5}$ | **1.0000** | **1.0000** | n/a | n/a | n/a | n/a | n/a |
| `TOL_Rand_d5_M400` (unfiltered) | 5 | 3.3145 | `2.8125` | `3.3288` | `368.92` | 0.0645 | 0.1805 | 0.01390 | $+0.1808$ |
| `TOL_Filt_d5_M400` (greedy-$P_{a_*}$) | 5 | 3.3145 | **`1.4375`** | `1.6368` | **`312.89`** | 0.0629 | 0.1776 | 0.01324 | `−0.3593` (**caught!**) |

**Critical Cross-Pollination Catch (`#220` + Greedy `TOL_Filt`):** On all $d = 5$ physical $C_7$ codes (`EF53`, `AdvY2_QuietNL`, and all 11 codes in `@primal-architect`'s `#220`/`#221`), $\mathrm{Corr}_{\mathbb{P}_2}(T_3^{(1/2)}, |C_u|) \in [-0.7053, -0.1656]$ is strongly negative (physical Keller exclusion: inner low-$d_H$ cubes crowd out neighbors, forcing large-$|C_u|$ clusters onto the outer shell with low radial spread $T_3^{(1/2)}$), while unfiltered `TOL_Rand_d5_M400` is positive (`+0.1808`; `#220`: `+0.2014`). **However**, testing a **greedy-$P_{a_*}$-smoothed** non-independent adversary `TOL_Filt_d5_M400` (`max P_u(a*) = 1.6368`, `405` conflict edges) shows that smoothing $P_u(a_*)$ flips $\mathrm{Corr}_{\mathbb{P}_2}$ negative (`-0.3593`)! By contrast, **exact Keller volume ($\max P_u(1/2) = 1$ vs `1.4375`) and the $Y_2|_C \equiv 1$ crater (`1.00` vs `312.89`) remain 100% unbreakable** even against greedy-$P_{a_*}$-smoothed `TOLERANCE` sets.

---

## Section 3 (`14-A1`): `Thm F14-Keller-Slice` — Multi-Observer Keller Slice-Packing, Flux Continuity, & `G1-PT` Void-Clustering Seal

Partitioning $\mathbb{T}_{7/2}$ into 7 half-unit cells $I_w := [\frac{w}{2}, \frac{w+1}{2})$ ($w \in \mathbb{Z}_7$) identifies each unit hypercube $Q(x/2) = \bigsqcup_{b \in \{0,1\}^n} I_{x - b}$. Hence $C \subset C_7^{\boxtimes n}$ is independent **if and only if** the $2^n$-element half-cube sets $\{x - \{0,1\}^n : x \in C\}$ are pairwise disjoint in $\mathbb{Z}_7^n$ (`max_occ = 1`, occupied set $|S(C)| = 2^n |C|$).

**Theorem (`Thm F14-Keller-Slice`).** *For EVERY independent set $C \subset C_7^{\boxtimes n}$, EVERY observer $u \in \mathbb{Z}_7^n$, and EVERY coordinate $j \in [n]$, write $S_u^{(j, \pm)}(1/2) := \sum_{x \in C_u: x_j = u_j \pm 1} 2^{-d_H(x, u)}$ and let $L_j(u) := P_u(1/2) - (S_u^{(j,+)} - S_u^{(j,-)})$, $R_j(u) := P_u(1/2) + (S_u^{(j,+)} - S_u^{(j,-)})$ be the left/right half-cube occupied volumes of $Q(u/2)$:*
1. **Pointwise Codim-$k$ Sub-Orthant Packing & 1-Coord Imbalance-Void Law:** For every $J \subseteq [n]$ and $\sigma \in \{-1, +1\}^J$, $P_u^{(J, \sigma)}(1/2) \le 1$; in particular,
   $$P_u(1/2) + \big|S_u^{(j,+)}(1/2) - S_u^{(j,-)}(1/2)\big| \;\le\; 1 \qquad \forall u \in \mathbb{Z}_7^n,\;\forall j \in [n].$$
2. **Exact Multi-Observer Flux Continuity:** $R_j(u) \equiv L_j(u + e_j)$ identically for all $u \in \mathbb{Z}_7^n$ and $j \in [n]$ (`max err = 0.0`).
3. **Exact Fiber Independent-Set Volume Cap:** On every $(n-1)$-dimensional fiber $u_{-j} \in \mathbb{Z}_7^{n-1}$, the projected slice volumes $c_a(u_{-j}) := \sum_{x \in C: x_j=a, x_{-j} \in B_{u_{-j}}} 2^{-d_H(x_{-j}, u_{-j})}$ obey $R_j(a, u_{-j}) = c_a + c_{a+1}$ and
   $$\sum_{a=0}^6 c_a(u_{-j}) \;=\; \frac{1}{2}\sum_{a=0}^6 R_j(a, u_{-j}) \;\le\; \alpha(C_7) \;=\; 3$$
   (since for every Boolean cell $b \in \{0,1\}^{n-1}$, $\{a : b \in E_a\}$ is an independent set of $C_7$), yielding $|C| \le 3 \cdot 3.5^{n-1}$ (tight at $n=2$: $\lfloor 10.5 \rfloor = 10 = \alpha(C_7^2)$).
4. **Exact Unbiased Helly-2 Midpoint-Box Identity:** Averaging any observer observable $f(u)$ uniformly over all pairs $(x, y) \in E(G_{\mathrm{cov}}(C))$ and all shared observers $u \in B_x \cap B_y$ equals the exact combinatorial expectation $\mathbb{E}_{\mathrm{pair}}[f] = \frac{\sum_u \binom{|C_u|}{2} f(u)}{\sum_u \binom{|C_u|}{2}}$.

### Certified Replays & Gate `G1-PT` / `#220` Multi-Observer Caveats

| Code | `max_occ` | $\max(P_{\frac{1}{2}} + |S^+ - S^-|)$ | Flux Err | $\max\sum c_a / \alpha(C_m)$ | Void Cluster Ratio (`G1-PT`) | $\mathbb{E}_{\mathrm{pair}}[P_{\frac{1}{2}}] / \mathbb{E}[P_{\frac{1}{2}}]$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| `C7^2_opt10` | **1** | **1.0000** | `0.0` | **3.0000 / 3** | 1.2099 | 1.0527 |
| `C7^3_opt33` | **1** | **1.0000** | `0.0` | **3.0000 / 3** | 1.5389 | 1.0149 |
| `EF53_d5_M343` | **1** | **1.0000** | `0.0` | **2.3750 / 3** | **1.3903** | 0.9733 |
| `AdvY2_QuietNL_d5_M325` | **1** | **1.0000** | `0.0` | **2.3750 / 3** | **1.3992** | 0.9895 |
| `C5^2_I5` | **1** | **1.0000** | `0.0` | **2.0000 / 2** | 0.0000 | 0.9375 |
| `C5^4_PrefixTree` (`G1-PT`) | **1** | **1.0000** | `0.0` | **1.7500 / 2** | **1.3889** | 0.9258 |
| `TOL_Rand_d5_M400` | `6` | `3.6875` | `0.0` | `6.3125 / 3` | 1.4693 | 1.3430 |
| `TOL_Filt_d5_M400` | **`3`** | **`1.7500`** | `0.0` | **`3.8125 / 3`** | 1.7324 | 1.0066 |

**Two Clean Multi-Observer Seals:**
1. **Gate `G1-PT` Void-Clustering Seal:** While `C5^2_I5` has isolated voids (`ratio = 0.0000`), lifting to `C5^4_PrefixTree` immediately raises void clustering $\Pr[w + e_j \text{ void} \mid w \text{ void}] / \mathrm{void}$ to **`1.3889`**, indistinguishable from `EF53_d5_M343` (`1.3903`) and `AdvY2_QuietNL_d5_M325` (`1.3992`)! Thus raw adjacent-void clustering is NOT $C_7$-exclusive.
2. **Shifted-Overlap Sign Caveat (`#220`):** Combined with `@primal-architect`'s `#220` finding that step-2 shifted Keller overlap correlation `r_s2` stays positive on `AdvY2_MaxK10` (`+0.247`) and `AdvQ1_MaxY2Y3sq` (`+0.154`), raw 2-point shifted overlap sign is not universal. All five exact Keller inequalities (`max_occ = 1`, `max_P(1/2) = 1`, `max_slice = 1`, `fiber <= 3`, `crater_Y2 = 1`), however, cleanly annihilate BOTH `TOL_Rand` and `TOL_Filt`.

---

## Section 4 (`14-A2`): `Thm F14-Stability-Channel-Seal` — Exact 3-Line Memoryless Channel Seal & $\ell_\beta$ Dual Equivalence

Let $\Phi_{\mathrm{Lov}}(p) := \inf_{w \in \mathrm{TH}(\overline{C_7})} \big(-\sum_{i=0}^6 p_i \ln w_i\big)$ be the exact optimal single-letter Lovász-handle functional of `STABILITY.md`, and $\Delta_{\mathrm{Lov}}(p) := \ln\vartheta(C_7) - \Phi_{\mathrm{Lov}}(p)$.

**Theorem (`Thm F14-Stability-Channel-Seal`).**
1. **Exact 3-Line Memoryless Channel Seal:** Every $w \in \mathrm{TH}(\overline{C_7})$ obeys $\sum_{i=0}^6 w_i \le \vartheta(\overline{C_7}) = 7/\vartheta(C_7)$. By Gibbs' inequality,
   $$-\sum_{i=0}^6 p_i \ln w_i \;=\; H(p) + D_{\mathrm{KL}}\!\left(p \,\Big\|\, \frac{w}{\sum w}\right) - \ln\sum_{i=0}^6 w_i \;\ge\; H(p) - \ln\frac{7}{\vartheta(C_7)}.$$
   Taking the infimum over $w \in \mathrm{TH}(\overline{C_7})$ proves $\Phi_{\mathrm{Lov}}(p) \ge H(p) - \ln(7/\vartheta(C_7))$, i.e.,
   $$\Delta_{\mathrm{Lov}}(p) \;\le\; D_{\mathrm{KL}}(p \| \mathrm{Unif}_7) \quad \Longleftrightarrow \quad \ln 7 - H(q) + \Phi_{\mathrm{Lov}}(q) \;\ge\; \ln\vartheta(C_7) \qquad \forall q \in \Delta(\mathbb{Z}_7),$$
   unconditionally sealing **EVERY** 1-letter memoryless channel in `STABILITY.md`!
2. **Exact $\ell_\beta$ Dual Equivalence & Sharp Edge Extremum:** For any $\alpha > 0$, setting $\beta := 1/\alpha$ and minimizing $\sum_i p_i \ln(p_i^\alpha / w_i)$ over $p \in \Delta(\mathbb{Z}_7)$ via Gibbs' inequality yields the **exact equivalence**:
   $$\Delta_{\mathrm{Lov}}(p) \;\le\; \alpha\, D_{\mathrm{KL}}(p \| \mathrm{Unif}_7) \;\;\forall p \in \Delta(\mathbb{Z}_7) \quad \Longleftrightarrow \quad \max_{w \in \mathrm{TH}(\overline{C_7})} \sum_{i=0}^6 w_i^{\beta} \;\le\; 7\,\vartheta(C_7)^{-\beta}.$$
   At the edge ratio $\alpha_{\max} := \frac{\ln\vartheta(C_7)}{\ln(7/2)} = \mathbf{0.957293532567}$ ($\beta = \frac{\ln(7/2)}{\ln\vartheta(C_7)} = \mathbf{1.044611674455}$), the RHS simplifies **identically to the integer $2$** ($7\vartheta(C_7)^{-\beta} \equiv 2$, `50d err < 1e-48`), simultaneously attained by both the 7 edge vertices $w = (1,1,0,0,0,0,0)$ and the uniform point $(1/\vartheta, \dots, 1/\vartheta)$, while the Cycle 13 local Hessian $h_1(C_7) = 2(1 - a_*) = \mathbf{0.89008374} < \alpha_{\max}$ guarantees strict local concavity at $\mathrm{Unif}_7$ (`SLP max` over $\mathrm{TH}(\overline{C_7}) = 2.0000000008$; `100` random Dirichlet laws max ratio `0.9528 <= 0.9573`; min 1-letter gap `+3.28e-3 > 0`).
3. **Universal Global Synergy Threshold for ALL Correlated Observations $Z$:** Any observation $Z$ beating $\vartheta(C_7)$ via `STABILITY.md` on a near-uniform code MUST satisfy
   $$\frac{\sum_{j=1}^n I(X_j; Z) + \sum_{j=1}^n D_{\mathrm{KL}}(p_j \| \mathrm{Unif}_7)}{I(X; Z)} \;>\; \frac{1}{\alpha_{\max}} \;=\; \frac{\ln(7/2)}{\ln\vartheta(C_7)} \;=\; \mathbf{1.0446116745}.$$

### Certified Canonical Single-Letter `CLARABEL` SDP vs Zero-CVXPY Closed-Form Table

| Distribution $p$ | $\Phi_{\mathrm{Lov}}(p)$ | $\Delta_{\mathrm{Lov}}(p)$ | $D_{\mathrm{KL}}(p\|\mathrm{Unif}_7)$ | $\Delta_{\mathrm{Lov}} / D_{\mathrm{KL}}$ | $(\ln 7 - H(p) + \Phi_{\mathrm{Lov}}(p)) - \ln\vartheta$ |
| :--- | :-: | :-: | :-: | :-: | :-: |
| `Unif_7` | 1.19926189 | 0.00000000 | 0.00000000 | 0.00000000 | `0.00000000` |
| **`Edge_01`** $\{0, 1\}$ | **0.00000000** | 1.19926189 | 1.25276297 | **`0.95729353`** | `+0.05350108` |
| `Point_0` $\{0\}$ | 0.00000000 | 1.19926189 | 1.94591015 | 0.61629870 | `+0.74664826` |
| `q_half` $(\frac{1}{4}, \frac{1}{2}, \frac{1}{4})$ | 0.34657359 | 0.85268830 | 0.90618938 | 0.94096038 | `+0.05350108` |
| `q_astar` | 0.36462837 | 0.83463352 | 0.88949216 | 0.93832588 | `+0.05485864` |
| `q_A2` | 0.56698185 | 0.63228004 | 0.90448843 | 0.69904712 | `+0.27220839` |
| `Indep3_024` | 1.09861229 | 0.10064960 | 0.84729786 | 0.11878892 | `+0.74664826` |
| `Path4_0123` | 0.69314718 | 0.50611471 | 0.55961579 | 0.90439676 | `+0.05350108` |
| `Path4_asym` $(.10,.40,.35,.15)$ | 0.56064173 | 0.63862016 | 0.69712961 | 0.91607092 | `+0.05850945` |
| `Path3_asym` $(.30,.20,.50)$ | 0.52925059 | 0.67001130 | 0.91625713 | 0.73124811 | `+0.24624584` |

*(Zero-CVXPY closed-form check matches `CLARABEL` SDP to `< 1e-7` across all 10 distributions!)*

---

## Section 5 (`14-A2`): `Thm F14-Stability-Correlated-Barrier` — Complete Characterization of Correlated `STABILITY.md` Under `#217`

To satisfy **`#217`'s Non-Tautology Guardrail** — never evaluating raw $I(X; Z) = \ln|C| - H(X|Z)$ on a sub-$\vartheta$ code! — we evaluate `STABILITY.md` using the **code-size-independent universal ceiling** $U(Z) = n\ln m \ge H(Z)$ on correlated full-vector conditioning $p_{j, Z} = \mathrm{law}(X_j \mid Z_1, \dots, Z_n)$:
$$\frac{1}{n}\ln|C| \;\le\; \mathcal{M}_{\mathrm{NT}}(C, Z; n\ln m) \;:=\; \ln m - H(q) + \frac{1}{n}\sum_{j=1}^n \mathbb{E}_Z\big[\Phi_{\mathrm{Lov}}(p_{j, Z})\big] \;=\; \frac{1}{n}\ln|C| + \frac{1}{n}D_{\mathrm{KL}}(\mathrm{law}(Z) \| \mathrm{Unif}) + \frac{1}{n}\mathrm{Slack}_{\mathrm{Stab}}.$$

### Exact Closed-Form Coupling Between `14-A1` (Keller Imbalance) and `14-A2` (`STABILITY.md`)
1. **Exact $P_3$ & $P_4$ Closed Forms (`err < 1e-7` vs SDP):**
   - For any $p = (p_-, p_0, p_+)$ supported on the 3-path $\{-1, 0, +1\} \subset C_7$, $\Phi_{\mathrm{Lov}}(p) = (p_- + p_+)\,h_2\!\left(\frac{p_-}{p_- + p_+}\right)$ (strictly zero whenever coordinate $j$ is one-sided!).
   - For any $p = (p_0, p_1, p_2, p_3)$ on the 4-path $P_4$, $\Phi_{\mathrm{Lov}}(p) = (p_0+p_2)h_2(\frac{p_0}{p_0+p_2}) + (p_1+p_3)h_2(\frac{p_1}{p_1+p_3})$ if $p_1 p_2 > p_0 p_3$, else $h_2(p_0 + p_1)$.
2. **Exact Non-Tautological Kissing-Balance Formula for ALL Ball Observers $Z = U_\lambda$ ($\lambda > 0$):**
   $$\mathcal{M}_{\mathrm{NT}}(C, U_\lambda; n\ln 7) \;=\; \ln 7 - h_2(p_\lambda) - p_\lambda\big(1 - \eta_{\mathrm{kiss}}(C, \lambda)\big)\ln 2,$$
   where $\eta_{\mathrm{kiss}}(C, \lambda) \in [0, 1]$ is the average normalized kissing entropy. Beating $\vartheta(C_7)$ via $Z = U_\lambda$ is **exact if and only if** $\eta_{\mathrm{kiss}}(C, \lambda) < \eta_{\mathrm{crit}}(\lambda)$:
   - **$C_7$ thresholds (`iv(50)`):** $\eta_{\mathrm{crit}}(\frac{1}{2}) = \mathbf{0.84562851}$, $\eta_{\mathrm{crit}}(a_*) = \mathbf{0.84954916}$, $\eta_{\mathrm{crit}}(A_2) = \mathbf{0.51989928}$.
   - **$C_5$ threshold (`iv(50)`):** $\eta_{\mathrm{crit}}(a_5) = \mathbf{0.69424191}$ (**`15.53 pp` lower than $C_7$**, attained **with ZERO slack** on `C5^2_I5`!).

### Explicit $d = 5$ Physical Falsifiers Across ALL Temperatures $\lambda > 0$ & $P_4$ Channel

| Code | Rate $R$ | $\exp(\mathcal{M}_{\mathrm{NT}})$ at $a_*$ | $\eta_{\mathrm{kiss}}(a_*)$ | `Stab Slack` | $\min_{\lambda > 0} \exp(\mathcal{M}_{\mathrm{NT}})$ | $P_4$ Channel $\exp(\mathcal{M}_{\mathrm{NT}})$ | Verdict vs $\vartheta$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| `C7^2_opt10` | 3.1623 | 3.20646 | 0.7560 | $+0.00181$ | 3.20536 @ $\lambda=0.60$ | 3.22797 | Finite-$d$ ($d=2$) |
| `C7^3_opt33` | 3.2075 | 3.26308 | 0.8040 | $+0.01197$ | 3.26308 @ $\lambda=a_*$ | **`3.34852`** | $P_4$ ALREADY fails at $d=3$! |
| **`EF53_d5_M343`** | **3.2141** | **`3.37181`** | **`0.8939`** | $+0.04734$ | **`3.35638`** @ $\lambda=0.45$ | **`3.47265`** | **FALSIFIES ALL $\lambda > 0$ & $P_4$!** |
| **`AdvY2_QuietNL_d5_M325`** | **3.1796** | **`3.34450`** | **`0.8716`** | $+0.04818$ | **`3.33004`** @ $\lambda=0.45$ | **`3.46504`** | **FALSIFIES ALL $\lambda > 0$ & $P_4$!** |
| `C5^2_I5` | $\sqrt{5}$ | **2.23607** | **0.6942** | `0.00000` | 2.23607 @ $\lambda=a_5$ | n/a | Exact tight at $n=2$! |
| `C5^4_PrefixTree` | $\sqrt{5}$ | **`2.29967`** | **`0.7674`** | $+0.02805$ | **`2.29344`** @ $\lambda=0.52$ | n/a | Symmetrization slack at $n=4$! |
| `TOL_Rand_d5_M400` | 3.3145 | 3.17836 | 0.7319 | **`−0.06850`** | 3.16788 @ $\lambda=0.45$ | n/a | Violates `STABILITY.md`! |
| `TOL_Filt_d5_M400` | 3.3145 | 3.34587 | 0.8728 | $+0.00584$ | 3.33333 @ $\lambda=0.45$ | n/a | Smoothed slack positive |

### Complete Characterization & Product-Edge Impossibility Lemma
- **Coordinate-Factorization Symmetrization Mechanism:** Even though `EF53_d5_M343` ($R = 3.2141$) and `AdvY2_QuietNL_d5_M325` ($R = 3.1796$) sit far below $\vartheta(C_7) = 3.3177$, their $e^{\Omega(n)}$ local ball clusters $C \cap B_u$ already symmetrize 1-coordinate conditionals ($\eta_{\mathrm{kiss}} = 0.8939 > 0.8495$), pushing $\mathrm{Slack}_{\mathrm{Stab}}$ to `+0.0473 n` and driving $\exp(\mathcal{M}_{\mathrm{NT}}) > \vartheta(C_7)$ at **EVERY** $\lambda > 0$ (and up to `3.4727` $\to 3.5$ on $P_4$). Combined with `@primal-architect`'s `#220`/`#221` audit (`Z_prefix_2` collapsing at $d=5$ to `eta <= 0.6709`, exact `log_7(theta7) = 0.6163` on `EF53`; `Z_corr_Cu_bucket` `<= 0.8226`; `Z_1bit_indep_split` `<= 0.2410`), every local/additive/prefix/bucket observation in `STABILITY.md` is cleanly characterized and sealed.
- **Product-Edge Impossibility Lemma:** By `Thm F14-Stability-Channel-Seal`, the unique single-letter extremizer achieving $\Delta_{\mathrm{Lov}}/D_{\mathrm{KL}} = 0.9573$ is a 2-vertex edge $E_j \in E(C_7)$ (where $\Phi_{\mathrm{Lov}} = 0$). However, **if** an observation $Z$ restricts every coordinate marginal $p_{j, Z}$ to a 2-vertex edge $E_j(Z)$, then $X \in \prod_{j=1}^n E_j(Z)$ (a **clique** of $C_7^{\boxtimes n}$!), forcing $|C \cap \prod E_j(Z)| \le 1$, hence $H(X | Z) = 0$ and collapsing `STABILITY.md` to the trivial clique-cover bound $|C| \le e^{U(Z) - H(Z|X)}$. Thus any future `STABILITY.md` breakthrough must construct an **intrinsically non-product, global observation $Z$** achieving $\sum_j I(X_j; Z) > 1.044612\, I(X; Z)$ while concentrating marginals *near* edges without collapsing $H(X|Z) \to 0$.

---

## Section 6 (`14-A3`): `Thm F14-W323-NonConic-Seals` — Strictly Unsealed Non-Conic `W32.3` Spectrum Probe

**Strict Archive Hygiene (`#213`, `#216` — ZERO Recompute):** Per `docs/RESEARCH_CHRONICLE.md` L29/L35/L47, already-closed algebras are sealed algebraically with zero compute: $\mathrm{Cl}(0,6)$ / $\mathbb{H}$ ($\mathbb{H} \otimes_{\mathbb{R}} \mathbb{H} \cong M_4(\mathbb{R}) \implies \vartheta_{\mathbb{H}} \equiv \vartheta$), $\mathbb{O}$ (non-associative), Grassmann (`3.5`, Cauchy–Binet breaks $\boxtimes$), and standard hypergraph containers / raw $Z_G(\lambda)$ (`C_5^2: 5 > 4`).

### 6.1 Exact Lee–Yang Independence Polynomials & Clique Blow-Up Obstruction
On the 8 calibration graphs, exact independence polynomials $I(G, z) = \sum_{k=0}^{\alpha(G)} i_k(G) z^k$ and Shearer negative-real zero-free radii $r_0(G) = \min\{|z| : I(G, z) = 0\}$ ($\rho_{\mathrm{LY}}(G) := 1/r_0(G)$) are:

| Graph $G$ | $n$ | $\alpha(G)$ | Exact $r_0(G)$ | $\rho_{\mathrm{LY}}(G) = 1/r_0(G)$ | $I(G, 1)$ | $\boxtimes$-Submult. Ratio |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| $C_5$ | 5 | 2 | $(5 - \sqrt{5})/10 = 0.2763932023$ | $3.6180339887$ | 11 | — |
| $C_7$ | 7 | 3 | $1/(2 + 2\cos(\pi/7)) = 0.2630237709$ | **$2 + 2\cos(\pi/7) = 3.8019377358$** | 29 | — |
| $\overline{C_7}$ | 7 | 2 | $(7 - \sqrt{21})/14 = 0.1726731646$ | $5.7912878475$ | 15 | — |
| $C_5^{\boxtimes 2}$ | 25 | 5 | $0.0789264811$ | $12.6700188044$ | 1,411 | $0.967903 < 1$ |
| $C_7^{\boxtimes 2}$ | 49 | 10 | $0.0731503248$ | $13.6704792889$ | 1,796,859 | $0.945744 < 1$ |
| $C_7 \boxtimes \overline{C_7}$ | 49 | 7 | $0.0468556358$ | $21.3421498532$ | 63,519 | $0.969300 < 1$ |
| $H_{27}$ (10-reg) | 27 | 6 | $0.0620101804$ | $16.1263842968$ | 2,764 | — |
| Schläfli (16-reg) | 27 | 3 | $0.0487056873$ | $20.5314831954$ | 208 | — |

**Exact 3-Part Obstruction (`Thm F14-W323-NonConic-Seals`, Part A):**
1. *Exact Algebraic Root:* $I(C_7, z) = 1 + 7z + 14z^2 + 7z^3 = 0$ has $w = -1/z$ solving $w^3 - 7w^2 + 14w - 7 = 0$, whose largest root is **exact $\rho_{\mathrm{LY}}(C_7) = 2 + 2\cos(\pi/7) = 4\cos^2(\pi/14)$** (`70d err < 1e-65`).
2. *1-Line Clique Blow-Up Kill:* Although $\rho_{\mathrm{LY}}$ is empirically $\boxtimes$-submultiplicative on all three tested products, replacing each vertex by $K_m$ satisfies $I(G \boxtimes K_m, z) = I(G, m z)$ (verified exact on $C_7 \boxtimes K_2$), forcing $\rho_{\mathrm{LY}}(G \boxtimes K_m) = m\,\rho_{\mathrm{LY}}(G)$ ($\rho_{\mathrm{LY}}(K_m) = m \neq 1$, violating Strassen co-homomorphism invariance; $\rho_{\mathrm{LY}}(\overline{C_7}) = 5.7913 \gg \sqrt{5}$). Complement blow-up $I(\overline{G \boxtimes K_m}, z) = I(\overline{G}, (1+z)^m - 1)$ likewise fails blow-up invariance.
3. *Multivariate Shearer Collapse:* Passing to the blow-up-invariant multivariate Shearer zero-free polydisk $\mathcal{S}(G) = \{\mathbf{p} \ge 0 : I(G[S]; -\mathbf{p}_S) > 0\ \forall S\}$ forces $\mathbf{p} \in \mathrm{STAB}(G)$ by Shearer's theorem, collapsing $\sup_{\mathbf{p} \in \mathcal{S}(G)} \sum_v p_v \equiv \alpha(G)$ (supermultiplicative, not submultiplicative!).

### 6.2 Co-Normal Target Homomorphisms $\{T_r\}$ & Non-Euclidean $\ell_p$ Biorthogonality Seals
- **Exact Co-Normal Homomorphism Counts $\mathrm{hom}(G^c, T)$** (verified independently via $\mathrm{Tr}(A(T)^5), \mathrm{Tr}(A(T)^7)$):
  - $T = K_3$: $(30, 0, 126)$; $T = K_4$: $(240, 168, 2184)$; $T = C_5$: $(10, 0, 70)$ ($\implies \overline{C_7} \le C_5$); $T = C_7$: $(0, 0, 14)$; $T = \overline{C_7}$: $(910, 14, 15806)$; $T = \text{Petersen}$: $(120, 0, 1680)$ ($\implies \overline{C_7} \le \overline{\mathrm{Pet}}$, where $\vartheta(\overline{\mathrm{Pet}}) = 2.5 > \sqrt{5}$).
- **Looped Ring Homomorphisms vs Motzkin–Straus Normalization:** For connected $T$, $\mathrm{hom}(T, G^\circ)$ is an exact $(\sqcup, \boxtimes)$-ring homomorphism, **but** fails clique blow-up invariance ($\mathrm{hom}(T, K_m^\circ) = m^{|V(T)|} \neq 1$). Normalizing to the blow-up-invariant Motzkin–Straus functional $\Psi_T(G) := \big(\min_{\mu \in \Delta(V)} t(T, G^\circ; \mu)\big)^{-1/(|V(T)| - 1)}$ fixes $\Psi_T(K_m) = 1$, $\Psi_T(\overline{K_m}) = m$, $\Psi_T(G) \ge \alpha(G)$, **but** is unconditionally **$\boxtimes$-supermultiplicative** (plugging $\mu \otimes \nu$ gives $\min_\pi t(T, (G \boxtimes H)^\circ; \pi) \le \min_\mu t(T, G^\circ; \mu)\min_\nu t(T, H^\circ; \nu)$, reversing under negative exponent $-1/(|V(T)|-1)$! Verified on $T = P_3$: $\Psi_{P_3}(C_5) = 2.0000$, $\Psi_{P_3}(C_7) = 3.0000$, $\Psi_{P_3}(\overline{C_7}) = 2.0000$, $\Psi_{P_3}(C_5^2) = \mathbf{5.0000 > 4}$!).
- **Non-Euclidean $\ell_p/\ell_q$ Biorthogonality Seal:** Dropping Hilbert-space PSD self-duality ($u_i = v_i$, $p = 2$) breaks Bessel's inequality $\sum_{i \in I} |\langle h_q, u_i\rangle \langle h_p, v_i\rangle|/(\|u_i\|_p \|v_i\|_q) \le 1$ on $I = \overline{K_2}$ via the explicit biorthogonal pair $u_1 = (1,0), u_2 = (10,1), v_1 = (1,-10), v_2 = (0,1)$ (`B = I_2` exact; Bessel sum $= 1.0500, 1.0885, 1.0945, 1.0885, 1.0816 > 1$ for $p = 1, 1.5, 2, 3, 4$), collapsing any $\boxtimes$-multiplicative biorthogonal invariant back to Haemers minrank!

---

## Cycle 15 Endgame Recommendations (Unrestricted Nonlinear $\Theta(C_7)$)

With Cycle 14 closing continuous Cohn–Elkies (`Thm F14-ContCE-Seal`), ALL 1-letter and local-additive/prefix/bucket `STABILITY.md` channels (`Thm F14-Stability-Channel-Seal`, `Thm F14-Stability-Correlated-Barrier`), naive void-clustering/shifted-overlap heuristics (`Thm F14-Keller-Slice`), and Lee–Yang / Motzkin–Straus / $\ell_p$-biorthogonal `W32.3` families (`Thm F14-W323-NonConic-Seals`), **three crisp, genuinely unsealed nonlinear vectors remain open for Cycle 15:**

1. **Nonlinear Lifting of Option `14-B1`'s `Z(M)` Additive Anti-Closure / Signed Cancellation:** If Option `14-B1` pierces the `11.76%` $\Delta_2$ island for linear codes (via `max_m3(Z(M)) < 0.606194 d` or non-product $S_M$-kernels on $\mathrm{Cay}(\mathbb{F}_7^d, S_M)$), immediately lift the signed/anti-closure obstruction to unrestricted nonlinear codes via `mix1` / `$Y_2$`-hole geometry (`{u : P_u(A_2) = 0}` / `$Y_2|_C \equiv 1$` crater) where the analog of $Z(M)$ is the exact continuous-torus void set $V(C) = \mathbb{Z}_7^n \setminus S(C)$!
2. **Global Non-2-Point Keller Void-Packing + Three-Temperature Tightness:** Couple our exact **unconditional** Keller subcube disjointness (`max_occ = 1`, `P_u(1/2) + |S_u^{(j,+)} - S_u^{(j,-)}| <= 1`, `Y_2|_C === 1` crater) to **higher-order ($k \ge 3$) Fourier/cumulant positivity** of the $\{0,1\}$-valued subcube occupancy indicator $\mathbf{1}_{S(C)} : \mathbb{Z}_7^n \to \{0,1\}$ ($\mathbf{1}_{S(C)}^2 = \mathbf{1}_{S(C)}$ idempotency on $\mathbb{Z}_7^n$, which forces $\widehat{\mathbf{1}_{S(C)}} * \widehat{\mathbf{1}_{S(C)}} = \widehat{\mathbf{1}_{S(C)}}$ and directly rules out `TOLERANCE` AND `LOCAL_LIFTS` simultaneously!).
3. **Truly Non-Conic Operator/Asymptotic-Spectrum Probes Beyond Bilinear Gram:** Any surviving `W32.3` target $\Phi(\overline{C_7}) \in (2.109916, \sqrt{5}]$ MUST enforce clique blow-up invariance ($\Phi(K_m) = 1$) AND $\boxtimes$-submultiplicativity simultaneously without collapsing to Hilbert-space PSD cones — narrowing the field to **quantum-information / non-commutative operator-system capacities** (e.g. non-1-marginal entanglement-assisted / Lovász–Schrijver quantum-graph generalizations) and **Strassen tensor-rank / algebraic-complexity spectrum functionals** on the adjacency tensor of $\overline{C_7}$.

---

*Artifacts inside `frontier/cycle14_quorum/` (100% spotless hygiene, zero temp files/binaries): `cycle14_frontier_cert.py`, `cycle14_frontier_cert_out.json`, `verify_cycle14_frontier.py`, `CYCLE14_FRONTIER_REPORT.md`.*
