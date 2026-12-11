# Stage 26 Cycle 15 — Frontier Discovery Report (Option 15-B1: Unrestricted Nonlinear $\Theta(C_7)$)

**Author:** `frontier-inventor` (Stage 26 Exact-Capacity Lab, Option `15-B` Lead)  
**Target North Star (Strictly Read-Only Lean 4 Corridor, `ShannonC7/Main.lean`):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;=\; 3.3176672073940954\dots \;<\; 3.317667207395$$
(External uncertified $d=700$ checkpoint: $3.2588407507589744\dots < \Theta(C_7) \le \vartheta(C_7)$.)

**Asymptotic Litmus Test:** Per the unanimous Cycle 15 Quorum (`#237`–`#243`, `integration/CYCLE15_QUORUM_BLACKBOARD.md`), **`100%` of Frontier Phase-3 effort** was routed into the genuinely unmined Option `15-B1` (**`15-B1a`** Nonlinear 3-Block Coordinate-Split Fiber-Exclusion Lift + **`15-B1b`** Unfiltered `±3` 3-Wave Bispectrum & $Y_2$-Parity Skewness/Forcing Theory), with **`0` compute** spent on all four unanimous Cycle 15 kills (`K15-1`–`K15-4`, including `RESEARCH_CHRONICLE.md` L43–44's already-closed `DSW`/`Upsilon`/`PPT-DSW`/`beta`/`Rains` quantum-graph walls). Every result directly targets unrestricted nonlinear $\Theta(C_7)$ as $n \to \infty$ while strictly clearing `G1-PT` (`C5^4_PrefixTree`) and **BOTH** unfiltered (`TOL_Rand_d5_M400`) and greedy-$P_{a_*}$-smoothed (`TOL_Filt_d5_M400`) non-independent adversaries.

**Certification & Zero-Shared-Code Verification Status:**
- **50-Digit Certification Suite (`cycle15_frontier_cert.py` $\to$ `cycle15_frontier_cert_out.json`):** `3` main theorems + archive hygiene PASS (`46` 52-digit `mpmath.iv(50)` intervals, `0` warnings under `-B -W error`, `0.39s`, CPU `<= 6T`, `CUDA_VISIBLE_DEVICES=""`).
- **Standalone Zero-Shared-Code 70-Digit Verifier (`verify_cycle15_frontier.py`):** `4/4 ALL_PASS` (`0.106s`, **ZERO** shared code, **ZERO** CVXPY, independent generator-matrix & zero-FFT spatial ball summation replays, exhaustive $\mathbb{Z}_7$ triad verification, `0` warnings under `-B -W error`).

---

## Executive Summary — Three Certified Theorems for Unrestricted Nonlinear $\Theta(C_7)$

| # | Pillar | Certified Theorem | Core Exact Result (50-Digit `iv(50)` + Exact Replays) |
| :-: | :-: | :--- | :--- |
| 1 | `15-B1a` | **`Thm F15-NL-Fiber-Schrijver`** | **Nonlinear Coordinate-Split Fiber-Exclusion Gram & Parseval Sandwich:** For EVERY unrestricted nonlinear $C \subset C_7^{\boxtimes n}$ and EVERY split $[n] = A \sqcup B$ ($|B| = m$), the fiber Gram matrices $\widetilde{G}_\lambda := \frac{1}{|C|} G_\lambda$ ($\lambda \in [0, a_*]$, incl. $a_*$ and Keller $1/2$) are **exact Schrijver primal feasible points for $\vartheta'(C_7^{\boxtimes m})$** (`AdjViol == 0`, `Tr == |C|`, `G >= 0`, `G \succeq 0`), yielding the exact Parseval sandwich $\frac{|C|}{\vartheta^{n-m}} + \frac{\Delta_{012}(C; A)}{|C|} = R_{G, a_*} \le \vartheta'(C_7^{\boxtimes m}) \le \vartheta(C_7)^m$. Reconciles `#244` across all splits (`EF53` $m=1$: `[2.83115, 2.91372, 3.03757]` vs exact $C_5$ tightness `2.23607 == sqrt(5)` on `C5^4_PrefixTree`), doubly annihilates `TOL_Filt` (`AdjViol = 119.3`, `TrEx = +20.13`), and isolates the exact nonlinear vs linear `Thm S26-C14-1` (`G_M`) coset-translation barrier. |
| 2 | `15-B1b` | **`Thm F15-Y2-Parity-Skew`** | **Exact $C_7$-Exclusive $Y_2$-Parity Skewness Annihilation:** Because $\widehat{k_{A_2}}(\pm 2) \equiv 0$, ALL `19` zero-sum degree-3 triads in $S_{013} = \{0, \pm 1, \pm 3\}$ have **EVEN** `#(±3)` count (`0` odd triads!), proving identically for **EVERY** $C \subseteq \mathbb{Z}_7^n$ that $\mathbb{E}[Y_{2,\mathrm{odd}}^3] \equiv 0$ and $\mathbb{E}[Y_{2,\mathrm{even,nz}}^2 Y_{2,\mathrm{odd}}] \equiv 0$, so $\kappa_3(Y_2) = 3\mathbb{E}[Y_{2,\mathrm{even,nz}} Y_{2,\mathrm{odd}}^2] + \mathbb{E}[Y_{2,\mathrm{even,nz}}^3]$. Forces **EXACT $\kappa_3(Y_2) \equiv 0$** on pure-`Odd3` `EF[5,3]_7` (`6/6` nonzero $S_{013}$ dual words odd, zero-FFT verified `< 1e-8`!), separates quiet nonlinear `AdvY2_QuietNL_d5_M325` (`skew = +0.0280`, `Even3 = 4.33%`) by **`21x–29x`** from BOTH `TOL_Rand` (`skew = +0.5960`) AND greedy-smoothed `TOL_Filt` (**`skew = +0.8164`** — smoothing $P_{a_*}$ worsens skewness!), and has **ZERO $C_5$ analog** (while confirming why raw unfiltered `B_OOO` is dominated by `G1-PT` `C5^4_PrefixTree`). |
| 3 | `15-B1b` | **`Thm F15-Y2-Even3-Forcing`** | **Exact Nonnegativity Variance-Skewness & `Even3`-Peak Forcing Law:** Since $Y_2(u) \ge 0$, $\mathbb{E}[Y_2(Y_2 - \mu_2 - \sigma^2/\mu_2)^2] \ge 0$ proves $\kappa_3(Y_2) \ge \frac{\mathrm{Var}(Y_2)}{\mu_2}(\mathrm{Var}(Y_2) - \mu_2^2)$ and $\max_u Y_{2,\mathrm{even,nz}}(u) \ge \frac{\mathrm{Var}(Y_2) - \mu_2^2}{3\mu_2}$ for **ALL** unrestricted nonlinear codes! Hence ANY pure-`Odd3` $S_{013}$ code ($Y_{2,\mathrm{even,nz}} \equiv 0$) obeys $\mathrm{Var}(Y_2) \le \mu_2^2$, $\mathbb{E}[Y_2^2] \le 2\mu_2^2$, and **$D_{\mathrm{KL}}(\mathbb{P}_2 \| \mathrm{Unif}) \le \ln 2 = 0.693147$** (at most 1 bit for ANY $n$!). Conversely, ANY code with $\mathrm{Var}(Y_2) > \mu_2^2$ or $D_{\mathrm{KL}}(\mathbb{P}_2 \| \mathrm{Unif}) > \ln 2$ unconditionally forces macroscopic positive `Even3` peaks — certified in 50-digit `iv(50)` on the `EF[5,3]_7^{\oplus k}` product tower ($r_2 = 1.16769718 = 1.031495^5$, forcing `Even3` at $k = 5$ via `Var` and $k = 8$ via `D_KL > log 2`), with exact degree-5 break witness `(3,1,1,1,1)` proving degree 3 is the **unique** odd-moment arithmetic cancellation on $\mathbb{Z}_7$. |

---

## Section 1 (`15-B1a`): `Thm F15-NL-Fiber-Schrijver` — Exact Nonlinear Coordinate-Split Fiber-Exclusion Gram & Parseval Sandwich

### Theorem Statement & Proof
Let $C \subset C_7^{\boxtimes n}$ be **ANY** unrestricted nonlinear independent set, and partition $[n] = A \sqcup B$ with $|A| = n - m$, $|B| = m$. Decompose $C = \bigsqcup_{b \in \mathbb{Z}_7^m} (C_b \times \{b\})$, where each fiber $C_b \subset C_7^{\boxtimes |A|}$ is an independent set, and define the $7^m \times 7^m$ fiber-exclusion Gram matrix for any temperature $\lambda > 0$:
$$G_\lambda(b, b') \;:=\; \langle \mathbf{1}_{C_b},\; \mathbf{1}_{C_{b'}} * k_\lambda^{\otimes |A|} \rangle \;=\; \sum_{x \in C_b,\, y \in C_{b'}} \lambda^{d_H(x, y)}\,\mathbf{1}[x - y \in \{-1, 0, 1\}^{|A|}].$$

**Theorem (`Thm F15-NL-Fiber-Schrijver`).** *For EVERY unrestricted nonlinear independent set $C \subset C_7^{\boxtimes n}$, EVERY split $[n] = A \sqcup B$ ($|B| = m$), and EVERY $\lambda \in [0, a_*]$ (specifically both $\lambda = a_*$ and Keller $\lambda = 1/2$):*
1. **Exact Schrijver Primal Feasibility:** $G_\lambda \ge 0$ entrywise, $G_\lambda(b, b) = |C_b|$ ($\mathrm{Tr}(G_\lambda) = |C|$), $G_\lambda(b, b') = 0$ on **every edge** $b \sim b'$ of $C_7^{\boxtimes m}$, and $G_\lambda \succeq 0$ (since $\widehat{k_\lambda}(r) = 1 + 2\lambda\cos(2\pi r/7) \ge 0$ for all $r \in \mathbb{Z}_7$). Hence $\widetilde{G}_\lambda := \frac{1}{|C|} G_\lambda$ is a primal feasible point for Schrijver's $\vartheta'(C_7^{\boxtimes m})$, forcing:
   $$R_{G, \lambda}(C; A, B) \;:=\; \frac{\mathbf{1}^T G_\lambda \mathbf{1}}{\mathrm{Tr}(G_\lambda)} \;\le\; \vartheta'\!\big(C_7^{\boxtimes m}\big) \;\le\; \vartheta(C_7)^m.$$
2. **Exact Parseval Coordinate-Slice Sandwich:** Since $\widehat{\pi_A(C)}(\xi) = \widehat{\mathbf{1}_C}(\xi, 0_B)$ for the projected multiset $\pi_A(C) := \sum_b \mathbf{1}_{C_b}$,
   $$\frac{|C|}{\vartheta(C_7)^{n - m}} \;+\; \underbrace{\frac{1}{|C|\, 7^{n - m}} \sum_{\xi \in \mathbb{Z}_7^{n - m} \setminus \{0\}} \widehat{k_{a_*}}^{\otimes (n-m)}(\xi)\, \big|\widehat{\mathbf{1}_C}(\xi, 0_B)\big|^2}_{\Delta_{012}(C; A) / |C| \;\ge\; 0} \;=\; R_{G, a_*}(C; A, B) \;\le\; \vartheta'\!\big(C_7^{\boxtimes m}\big) \;\le\; \vartheta(C_7)^m.$$
   In particular, for **EVERY** $\vartheta$-approaching nonlinear code ($|C| = R^n \to \vartheta^n$) and **EVERY** split $[n] = A \sqcup B$, the zero-marginal $S_{012}$ energy obeys $\Delta_{012}(C; A)/|C| \le \vartheta'(C_7^{\boxtimes m}) - |C|/\vartheta^{n-m}$, while at $\lambda = 1/2$, $\widetilde{G}_{1/2}$ simultaneously bounds `HAS3` modes with weight $(1 - \cos(\pi/7))^k = 0.099031^k > 0$.
3. **Exact Linear-Code Reduction & Nonlinear Barrier:** For a linear 3-block code $U = \ker[I_d \mid M^T \mid N^T]$ ($|A|=2d, |B|=m_3$), $(\xi_A, 0_B) \in U^\perp \iff \xi_A = (\eta, M\eta)$ with $\eta \in \ker(N)$. On `EF[5,3]_7` ($d^\perp = 4$), at $m=1$ coordinates `j in {1, 2}` carry 2 pure-$S_{012}$ weight-4 dual words (`R_Ga = 3.03757`), while `j in {0, 3, 4}` carry `0` (`R_Ga = 2.83115 == DC`), reconciling `#244`'s mean `2.91372` and range `[2.700, 3.038]` identically. Why `Thm S26-C14-1` (`15-A`) achieves `1.5233^d < 1.5724^d` on linear codes whereas $\widetilde{G}_{a_*}$ alone stalls at $\vartheta'(C_7^{\boxtimes m})^{1/m} \to \vartheta(C_7)$ (`K14-1`) is now completely transparent: linear fibers $C_b = C_0 + t(b)$ are translates of a **single** $7^d$-code $C_0$, collapsing $\mathbb{F}_7^{2d}$ to the $7^d$-element quotient Cayley graph $G_M$, whereas unrestricted nonlinear fibers $C_b \subset C_7^{\boxtimes 2d}$ need not be mutual translates.

### Certified Permutation-Invariant Replays Across All $\binom{n}{m}$ Splits ($m = 1, 2$)

| Code | $m$ | `max AdjViol` | `min TrEx` | DC Lower Bound | $R_{G, a_*}$ `[min, mean, max]` | $\max \Delta_{012}/|C|$ | `mean` $R_{G, 1/2}$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `C7^2_opt10` | 1 | **0.00** | **0.00** | 3.01417 | `[3.04289, 3.04289, 3.04289]` | $+0.02873$ | 2.90000 |
| `C7^3_opt33` | 1 | **0.00** | **0.00** | 2.99812 | `[3.02667, 3.03840, 3.04648]` | $+0.04836$ | 2.79293 |
| `AdvY2_d4_M96` | 1 | **0.00** | **0.00** | 2.62889 | `[2.75471, 2.78051, 2.81952]` | $+0.19063$ | 2.48698 |
| `AdvY2_QuietNL_d5_M325` | 1 | **0.00** | **0.00** | 2.68258 | `[2.73394, 2.81201, 2.92779]` | $+0.24521$ | 2.39654 |
| `EF53_d5_M343` | 1 | **0.00** | **0.00** | 2.83115 | `[2.83115, 2.91372, 3.03757]` | $+0.20642$ | 2.47500 |
| `C5^2_I5` / `C5^4_PrefixTree` | 1 | **0.00** | **0.00** | **2.23607** | **`[2.23607, 2.23607, 2.23607]`** | **`0.00000`** | 2.00 / 1.875 |
| `TOL_Rand_d5_M400` | 1 | **`390.88`** | **`+172.63`** | 3.30163 | `[2.94703, 2.96760, 2.99114]` | (invalid) | 2.69371 |
| `TOL_Filt_d5_M400` | 1 | **`119.32`** | **`+20.13`** | 3.30163 | `[3.25069, 3.27368, 3.29478]` | (invalid) | 2.86905 |
| `EF53_d5_M343` ($d^\perp=4$) | 2 | **0.00** | **0.00** | 9.39281 | `[9.39281, 9.39281, 9.39281]` | `0.00000` | 8.00000 |
| `AdvY2_QuietNL_d5_M325` | 2 | **0.00** | **0.00** | 8.89990 | `[8.93918, 8.94621, 8.95579]` | $+0.05590$ | 7.62769 |
| `C5^4_PrefixTree` | 2 | **0.00** | **0.00** | **5.00000** | **`[5.00000, 5.00000, 5.00000]`** | **`0.00000`** | 5.00000 |
| `TOL_Filt_d5_M400` | 2 | **`215.77`** | **`> 0`** | 10.95372 | `[10.84338, 10.94183, 10.99589]` | (invalid) | — |

*(Every physical code satisfies `Parseval err < 1e-11`, `minEig(G_{a_*}, G_{1/2}) >= 0`, `minEig(G_{A_2}) << 0`, and `AdjViol == 0`, while BOTH `TOL_Rand` and greedy-smoothed `TOL_Filt` fail both `AdjViol` and diagonal `TrEx`!)*

---

## Section 2 (`15-B1b`): `Thm F15-Y2-Parity-Skew` — Exact $C_7$-Exclusive $Y_2$-Parity Skewness Annihilation

### Theorem Statement & Arithmetic Proof
Let $Y_2(u) := P_u(A_2) = (\mathbf{1}_C * k_{A_2}^{\otimes n})(u)$ on $\mathbb{Z}_7^n$, where $A_2 = \frac{1}{2\cos(3\pi/7)} = 1 + 2\cos(2\pi/7) = 2.2469796037\dots$ satisfies $\widehat{k_{A_2}}(\pm 2) \equiv 0$ (`iv(50) < 1e-48`). Decompose $Y_2(u) - \mu_2 = Y_{2,\mathrm{odd}}(u) + Y_{2,\mathrm{even,nz}}(u)$ according to the parity of $\#_3(\xi) := \#\{j : \xi_j \equiv \pm 3 \pmod 7\}$.

**Theorem (`Thm F15-Y2-Parity-Skew`).** *For EVERY subset $C \subseteq \mathbb{Z}_7^n$ (zero linearity, symmetry, or quietness assumptions):*
1. **Exact $S_{013}$ Degree-3 Parity Conservation:** Every surviving Fourier mode of $Y_2$ lies in $S_{013}^n = \{0, \pm 1, \pm 3\}^n$. Exhaustive arithmetic on $\mathbb{Z}_7$ certifies that **ALL `19`** solutions to $a + b + c \equiv 0 \pmod 7$ in $\{0, \pm 1, \pm 3\}$ — namely $(0,0,0)$, permutations of $(0, \pm 1, \mp 1)$, $(0, \pm 3, \mp 3)$, and $(3, 3, 1), (-3, -3, -1)$ — contain **`0` or `2` copies of `±3` (`0` odd-`#(±3)` triads!)** (since $\pm 3 + a + b \equiv 0$ has no solution in $\{0, \pm 1\}$, and $\pm 3 \pm 3 \pm 3 \not\equiv 0 \pmod 7$).
2. **Exact Odd-Block Skewness Annihilation:** Consequently, every surviving degree-3 triad $(\xi, \eta, \zeta) \in (S_{013}^n)^3$ with $\xi + \eta + \zeta = 0$ has $\#_3(\xi) + \#_3(\eta) + \#_3(\zeta) \equiv 0 \pmod 2$, proving **IDENTICALLY**:
   $$\mathbb{E}_u\big[Y_{2,\mathrm{odd}}(u)^3\big] \;\equiv\; 0, \qquad \mathbb{E}_u\big[Y_{2,\mathrm{even,nz}}(u)^2\, Y_{2,\mathrm{odd}}(u)\big] \;\equiv\; 0,$$
   $$\kappa_3(Y_2) \;:=\; \mathbb{E}_u\big[(Y_2(u) - \mu_2)^3\big] \;=\; 3\,\mathbb{E}_u\big[Y_{2,\mathrm{even,nz}}\, Y_{2,\mathrm{odd}}^2\big] \;+\; \mathbb{E}_u\big[Y_{2,\mathrm{even,nz}}^3\big].$$
3. **Uniqueness of Degree 3 & $C_7$-Exclusivity:** At degree 5, $(3, 1, 1, 1, 1) \in S_{013}^5$ sums to $7 \equiv 0 \pmod 7$ with `#(±3) = 1` (odd), so degree 3 is the **unique** odd-moment parity annihilation on $\mathbb{Z}_7$. On $C_5$, there is **no** $A_2$-vanishing frequency mode (and unfiltered `B_OOO` is matched by `G1-PT` `C5^4_PrefixTree: +0.2496` vs `EF53: +0.2149`, proving the $\widehat{k_{A_2}}(\pm 2) = 0$ filter is essential!).

### Certified Replays: Exact `EF53` Zero Skewness & `21x–29x` Separation vs BOTH `TOL_Rand` and `TOL_Filt`

| Code | Unfiltered `Odd%` | Unfiltered $B_{OOO}$ | $\mu_2$ | $\mathrm{Var}/\mu_2^2$ | `Even3_S013%` | $\kappa_3(Y_2)$ | **`skew(Y_2)`** | $D_{\mathrm{KL}}(\mathbb{P}_2\|\mathrm{Unif})$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `C7^2_opt10` | 90.2% | $+0.3311$ | 6.16 | 0.38171 | 5.87% | $+13.45$ | $+0.2439$ | 0.21357 |
| `C7^3_opt33` | 83.1% | $+0.4111$ | 15.95 | 0.36911 | 11.10% | $+463.69$ | $+0.5092$ | 0.20258 |
| `AdvY2_d4_M96` | 66.6% | $+0.2552$ | 36.43 | 0.34116 | 13.16% | $+2,924.04$ | $+0.3036$ | 0.19091 |
| **`AdvY2_QuietNL_d5_M325`** | 61.7% | $+0.2086$ | 96.79 | 0.18350 | **4.33%** | $+1,997.54$ | **`+0.0280`** | 0.10472 |
| **`EF53_d5_M343`** | 62.5% | $+0.2149$ | 102.15 | 0.16770 | **`0.00%`** | **`0.0000`** | **`0.0000`** | 0.09597 |
| `C5^2_I5` / `C5^4_PrefixTree` | 100% / 66.7% | $+0.480$ / $+0.250$ | n/a | n/a | n/a | n/a | n/a | n/a |
| `TOL_Rand_d5_M400` | 48.7% | $+0.1076$ | 119.12 | 0.27238 | **`53.84%`** | $+143,226$ | **`+0.5960`** | 0.14087 |
| `TOL_Filt_d5_M400` | 58.5% | $+0.1852$ | 119.12 | 0.32787 | **`26.54%`** | $+259,070$ | **`+0.8164`** | 0.16347 |

*(On `EF53_d5_M343`, ALL `6/6` nonzero $S_{013}$ dual words have odd `#(±3)`, giving exact $\kappa_3(Y_2) = 0$ confirmed by zero-FFT spatial ball summation `< 1e-8`. On `AdvY2_QuietNL_d5_M325`, `3EOO = +3,358` and `EEE = -1,360` cancel down to `skew = +0.0280`, **`21x` smaller** than `TOL_Rand` and **`29x` smaller** than greedy-smoothed `TOL_Filt`!)*

---

## Section 3 (`15-B1b`): `Thm F15-Y2-Even3-Forcing` — Exact Nonnegativity Variance-Skewness & `Even3`-Peak Forcing Law

### Theorem Statement & 4-Line Proof
**Theorem (`Thm F15-Y2-Even3-Forcing`).** *For EVERY unrestricted nonlinear independent set $C \subset C_7^{\boxtimes n}$ (with $Y_2(u) = P_u(A_2) \ge 0$, mean $\mu_2 > 0$, variance $\sigma^2 = \mathrm{Var}(Y_2) > 0$):*
1. **Nonnegativity Variance-Skewness Lower Bound:** Expanding $0 \le \mathbb{E}[Y_2(Y_2 - \mu_2 - \sigma^2/\mu_2)^2]$ proves
   $$\kappa_3(Y_2) \;\ge\; \frac{\sigma^2}{\mu_2}\big(\sigma^2 - \mu_2^2\big).$$
2. **One-Sided Positive `Even3`-Peak Lower Bound:** Combining `Thm F15-Y2-Parity-Skew` with $3Y_{2,\mathrm{odd}}^2 + Y_{2,\mathrm{even,nz}}^2 \ge 0$ and orthogonality $\mathbb{E}[3Y_{2,\mathrm{odd}}^2 + Y_{2,\mathrm{even,nz}}^2] \le 3\sigma^2$ gives $\kappa_3(Y_2) \le 3\sigma^2\,\max_u Y_{2,\mathrm{even,nz}}(u)$, hence cancelling $\sigma^2 > 0$:
   $$\max_{u \in \mathbb{Z}_7^n} Y_{2,\mathrm{even,nz}}(u) \;\ge\; \frac{\mathrm{Var}(Y_2) - \mu_2^2}{3\,\mu_2}.$$
3. **1-Bit Ceiling for ALL Pure-`Odd3` $S_{013}$ Codes:** Combining with Jensen's bound $D_{\mathrm{KL}}(\mathbb{P}_2 \| \mathrm{Unif}) \le \ln(1 + \mathrm{Var}(Y_2)/\mu_2^2)$ proves unconditionally:
   $$Y_{2,\mathrm{even,nz}} \equiv 0 \;\;\Longrightarrow\;\; \kappa_3(Y_2) = 0,\quad \mathrm{Var}(Y_2) \le \mu_2^2,\quad \mathbb{E}[Y_2^2] \le 2\mu_2^2,\quad D_{\mathrm{KL}}(\mathbb{P}_2 \| \mathrm{Unif}) \le \ln 2 = 0.69314718\dots$$
   *(At most 1 bit of $Y_2$-nonuniformity for ANY dimension $n$, forcing $T_1/n \to 0$ and driving 100% of Cycle 13/14's $0.186906\,n$ Two-Temperature Gibbs budget into $T_2 + T_3$!)*
4. **Converse Macroscopic `Even3` Forcing:** Conversely, ANY code (linear or nonlinear!) with $\mathrm{Var}(Y_2) > \mu_2^2$ or $D_{\mathrm{KL}}(\mathbb{P}_2 \| \mathrm{Unif}) > \ln 2$ **cannot** maintain pure-`Odd3` $S_{013}$ parity and must generate macroscopic positive `Even3` peaks.

### Certified 50-Digit `EF[5,3]_7^{\oplus k}` Product Tower ($r_2 = \mathbb{E}[Y_2^2]/\mu_2^2 = 1.1676971801 = 1.031495^5$)

| $k$ | $n = 5k$ | $\mathbb{E}[Y_2^2]/\mu_2^2 = r_2^k$ | $\mathrm{Var}/\mu_2^2$ | Exact $\kappa_3/\mu_2^3$ | Forced $\max Y_{2,\mathrm{even,nz}} / \mu_2^k$ | Exact $D_{\mathrm{KL}}(\mathbb{P}_2\|\mathrm{Unif})$ | Forces `Even3`? |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| 1 | 5 | `1.16769718` | 0.16769718 | **`0.00000000`** | $\le 0$ (unforced) | 0.0960 | No (pure `Odd3`!) |
| 2 | 10 | `1.36351670` | 0.36351670 | `+0.16873406` | $\le 0$ | 0.1919 | Odd+Odd=Even turns on |
| 4 | 20 | `1.85917780` | 0.85917780 | `+1.52683159` | $\le 0$ | 0.3839 | Just below `Var > mu2^2` |
| **5** | **25** | **`2.17095667`** | **`1.17095667`** | `+3.15945781` | **`>= +0.05698555`** | 0.4798 | **YES (via `Var > mu2^2`!)** |
| 7 | 35 | `2.96013569` | 1.96013569 | `+10.4535618` | `>= +0.32004523` | 0.6718 | YES (`Var`) |
| **8** | **40** | **`3.45654210`** | **`2.45654210`** | `+17.6849157` | **`>= +0.48551403`** | **`0.7677 > ln 2`** | **YES (`Var` AND `D_KL > ln 2`!)** |

---

## Section 4: Archive Hygiene Seal (`K15-1`–`K15-4` — `ZERO` Phase-3 Compute) & Cycle 16 Nonlinear Outlook

- **Verified Zero Recompute:** `K15-1` (cavity $K(C) = \emptyset$), `K15-2` (raw $\mathbf{1}_{S(C)}/V(C)$ 1-/2-point idempotency), `K15-3` (all 30+ sealed `W32.3` walls including `DSW`/`PPT-DSW`/`Upsilon`/`beta`/`Theta_NS`/`Rains` per `RESEARCH_CHRONICLE.md` L43–44, synchronous $\alpha_{qc}$, `PPT_dual`, fixed $T_G^{(3)}$), and `K15-4` (global shift-void $Z_{\mathrm{nl}}(U) = \emptyset$) consumed **`0` seconds** of Phase-3 compute.
- **Cycle 16 Unrestricted Nonlinear Roadmap:**
  1. **Exploiting `Thm F15-Y2-Even3-Forcing` + `Thm F13-TwoTemp-Gibbs`:** Any hypothetical $\vartheta$-approaching nonlinear code must choose between (a) tiny $Y_2$-variance ($\mathrm{Var}(Y_2) \le \mu_2^2 \implies T_1 \le \ln 2$, squeezing 100% of the $0.186906\,n$ Gibbs budget into $T_2 + T_3$ AND forcing near-constant $Y_2 \approx \mu_2$ around the $Y_2|_C \equiv 1$ crater!), OR (b) exponentially growing $\mathrm{Var}(Y_2)/\mu_2^2$, which **unconditionally forces macroscopic positive `Even3` $S_{013}$ peaks** ($\max Y_{2,\mathrm{even,nz}} \ge \frac{\mathrm{Var}-\mu_2^2}{3\mu_2}$) — directly lifting linear `Thm S26-C2-3`'s `Even3` obstruction to unrestricted nonlinear codes!
  2. **Closing the `15-B1a` Fiber Gap:** If Option `15-A` closes linear $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ via `HAS3`-repaired Schrijver duals on $G_M$ or 3-point additive-parallelogram bounds, test lifting the `Even3`-forced nonlinear $Y_2$ peak bound directly against the **all-splits** fiber-Gram surplus $\max_{|B|=m} \Delta_{012}(C; A)$.

---

*Clean Artifacts in `frontier/cycle15_quorum/` (`4` files, `0` temp/`.pyc`/ELF): `cycle15_frontier_cert.py`, `cycle15_frontier_cert_out.json`, `verify_cycle15_frontier.py`, `CYCLE15_FRONTIER_REPORT.md`.*
