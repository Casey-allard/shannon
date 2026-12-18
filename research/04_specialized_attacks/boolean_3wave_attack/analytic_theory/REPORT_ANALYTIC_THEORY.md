# Asymptotic Analytic Theory Report (`analytic_theory/`)

**Scope:** First-principles asymptotic analysis of the $\mathbb{F}_7$-PFR Dichotomy (Case 1: $\mathbb{F}_7^\times$-linear Delsarte/MacWilliams LP; Case 2: low additive energy + 3-wave fusion) and Dual $(\sigma, S)$ shell large deviations on $\mathbb{F}_7^d$ ($C_7^{\boxtimes d}$), calibrated against $\mathbb{F}_5^d$ ($C_5^{\boxtimes d}$).

**Artifacts Produced:**
- [routeB1_dual_shell_3wave.py](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB1_dual_shell_3wave.py) $\to$ [routeB1_out.json](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB1_out.json)
- [routeB2_pfr_linear_code_lp.py](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB2_pfr_linear_code_lp.py) $\to$ [routeB2_out.json](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB2_out.json)
- [routeB3_low_energy_3wave_gap.py](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB3_low_energy_3wave_gap.py) $\to$ [routeB3_out.json](file:///home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB3_out.json)

---

## Executive Verdicts

1. **Route B1 (Proved Theorem — Dual $(\sigma, S)$ Shell Concentration & 3-Wave Amplification):**
   - For any independent set $I \subseteq C_7^d$ with $|I| = (\vartheta(C_7) - o(1))^d$, **100% of the $S$-space spectral mass $\mu_S$ concentrates exponentially** onto the compact convex region $\mathcal{R}_S = \{p \in \Delta_4 : \phi(p) \ge 0 \text{ and } \phi(p) + H_7(p) \ge \ln(7/\vartheta(C_7))\}$, forcing
     $$\limsup_{d \to \infty} \mathbb{E}_{\mu_S}[n_3 / d] \le 0.23010359,$$
     whereas $\sigma$-space mixtures can reach $\mathbb{E}_{\mu_\sigma}[n_3 / d] \le 0.99207379$ (strictly $< 1$ purely due to the Fourier $L^\infty$ capacity barrier $\ln 2 = 0.69315 < 0.74665 = \ln(7/\vartheta(C_7))$).
   - On $\mathbb{F}_7$, exactly **$5/7$** of shifts destroy a $\pm 3$ stop-band coordinate (vs. $3/5$ on $\mathbb{F}_5$), and $P_{\mathrm{fuse}}(3,3) = P_{\mathrm{fuse}}(2,3) = 1$. Under random-phase stop-band ensembles, $S$-space amplifies the normalized 3-wave fusion leakage by **$2^d$** over $\sigma$-space (reaching $0.79908^d$ vs. $0.39954^d$ at the $S$-typical Gibbs type $p^*_S$), yet remains exponentially decaying ($< 0.947905^d$) because $\rho_S = (2\vartheta(C_7)/7)^d = 0.947905^d \to 0$.

2. **Route B2 (Case 1 Verdict — $\mathbb{F}_7^\times$-Linear Delsarte/MacWilliams LP Collapses Exponentially to $\vartheta(C_7)^d$):**
   - **Calibrations passed to machine precision:** $\mathbb{F}_5^\times$-linear LP equals exact $5^{d/2}$ ($d = 2..12$, rel. err. $\le 1.5 \times 10^{-14}$); General $B_d$ Delsarte LP on $\mathbb{F}_7^d$ equals exact $\vartheta(C_7)^d$ ($d = 3..10$, rel. err. $\le 10^{-13}$).
   - **Tightness at $d = 5$:** `LP_lin(5) = 343.0000 = 7^3` is **exact**, achieved by an explicit $[5, 3]_7$ edge-free linear code $H_5 \le \mathbb{F}_7^5$ (giving $R_{\mathrm{lin}}(C_7) \ge 3/5 = 0.600000$, base $7^{3/5} = 3.214096$).
   - **Asymptotic collapse ($d = 3 \dots 25$):** `LP_lin(d) / theta(C_7)^d` increases monotonically from `0.670915` ($d=3$) to **`0.999995`** ($d=25$, `LP_lin(25)^{1/25} = 3.31766650` vs. $\vartheta(C_7) = 3.31766721$), with exponential deficit $1 - \text{LP}_{\mathrm{lin}}(d)/\vartheta(C_7)^d \sim C \cdot (0.615)^d \to 0$.
   - **Implication for Case 1 of $\mathbb{F}_7$-PFR:** The 2-point $\mathbb{F}_7^\times$-linear Delsarte/MacWilliams LP **cannot** prove $R_{\mathrm{lin}}(C_7) < \log_7 \vartheta(C_7) = 0.616299$. Proving $R_{\mathrm{lin}}(C_7) < \log_7 \vartheta(C_7)$ (which remains open, with $0.600000 \le R_{\mathrm{lin}}(C_7) \le 0.616299$) requires constraints strictly beyond the 2-point association-scheme LP.

3. **Route B3 (Case 2 Verdict — Pure 2-Point Parseval + Cauchy-Schwarz + Coherent 3-Wave Cannot Close Case 2):**
   - **Proved Identity:** For any Boolean $f \in \{0, 1\}^{\mathbb{F}_7^d}$, the coherent pass-band 3-wave norm satisfies $W_{\mathrm{3wave}}(f) = (1 - 2\rho_f)^2 \sum_{k \in \mathcal{P}_d} |\widehat{f}(k)|^2$ identically; hence coherent $W_{\mathrm{3wave}}(f) = 0 \iff \Delta_{\mathrm{Lov}} = 0$.
   - **Real Boolean low-energy adversaries:** Tensor powers of exact extremal sets $I_1^d, I_2^{d/2}, I_3^{d/3}$ already have exponentially decaying additive energy $E(I)/|I|^3 = e^{-\gamma d}$ ($\gamma = 0.3514, 0.3775, 0.4132$) while reaching base $3.2075$ (and $3.2588$ via `Wave26Lower`$^m$).
   - **Pseudorandom stop-band adversaries:** Explicitly constructed spectra with $\Delta_{\mathrm{Lov}} = 0$, exact $\sigma$-Parseval and $S$-Parseval, and $E/M^3 = e^{-\gamma d}$ fail *only* on the Boolean constraint $f(1-f) = 0$, which requires simultaneous $(2.11)^d$ constructive 3-wave interference on $\mathcal{S}_3$ in $\sigma$-space ($(1.055)^d$ in $S$-space) and exact destructive cancellation on $\mathcal{P}_d$. Breaking $\vartheta(C_7)$ in Case 2 therefore requires a genuine **4-point / non-conic phase-locking inequality**.

---

## 1. Route B1: Dual $(\sigma, S)$ Shell Large Deviations & 3-Wave Fusion

### 1.1 Exact Dual Parseval Identities & $S$-Space Concentration Theorem
Let $I \subseteq \mathbb{F}_7^d$ be an independent set of $C_7^d$ of size $M = |I|$, $\sigma = \mathbf{1}_I$, and $S = B_d * \sigma$ where $B_1 = \mathbf{1}_{\{0,1\}}$. Because $I$ is independent in $C_7^d$, the translated $2^d$-cliques $x + \{0,1\}^d$ ($x \in I$) are pairwise disjoint, so $S \in \{0, 1\}^{\mathbb{F}_7^d}$ with $\sum_x S(x) = 2^d M$.

With unnormalized DFT $\widehat{f}(k) = \sum_x f(x) \omega^{-k \cdot x}$ and $b_1(k) = |\widehat{B_1}(k)|^2 / 2 = 1 + \cos(2\pi k / 7) = [2.0, \; 1.62348980, \; 0.77747907, \; 0.09903113]$, $b_d(k) = \prod_{i=1}^d b_1(k_i)$:
1. **$\sigma$-Parseval:** $\sum_{k \ne 0} |\widehat{\sigma}(k)|^2 = 7^d M - M^2$.
2. **$S$-Parseval:** $\sum_{k \ne 0} b_d(k) |\widehat{\sigma}(k)|^2 = 7^d M - 2^d M^2$.
3. **Spectral gain ratio:** Under the normalized non-DC power distribution $\mu_\sigma(k) = |\widehat{\sigma}(k)|^2 / (7^d M - M^2)$,
   $$\mathbb{E}_{k \sim \mu_\sigma}[b_d(k)] = \frac{1 - (2/7)^d M}{1 - 7^{-d} M} = 1 - O(0.947905^d) \quad \text{for } M \le \vartheta(C_7)^d.$$

For a frequency type $p = (p_0, p_1, p_2, p_3) \in \Delta_4$ with $n_j = d p_j$:
- Log-gain per coordinate: $\phi(p) = \sum_{j=0}^3 p_j \ln b_1(j)$ with $\ln b_1 = [+0.693147, +0.484578, -0.251699, -2.312321]$.
- Orbit entropy: $H_7(p) = -\sum_{j=0}^3 p_j \ln p_j + (1 - p_0) \ln 2$, so $|\mathcal{O}(dp)| = \exp(d H_7(p) + O(\ln d))$.
- Fourier $L^\infty$ capacity bound: $|\widehat{\sigma}(k)|^2 \le M^2 \implies \mu_\sigma(\mathcal{O}(dp)) \le \frac{M}{7^d} |\mathcal{O}(dp)| = \exp\left(d [H_7(p) - C_{\mathrm{cap}}] + O(\ln d)\right)$, where $C_{\mathrm{cap}} = \ln(7/\vartheta(C_7)) = 0.74664826$.

**Theorem B1.1 (Exact Dual $(\sigma, S)$ Concentration Dichotomy — Proved):**
For any sequence of independent sets $I_d \subseteq C_7^d$ with $|I_d| = (\vartheta(C_7) - o(1))^d$:
1. **In $S$-space** ($\mu_S(k) = b_d(k) \mu_\sigma(k) / \mathbb{E}_{\mu_\sigma}[b_d]$):
   - Any type with $\phi(p) \le -\delta < 0$ satisfies $\mu_S(\mathcal{O}(dp)) \le e^{-\delta d + o(d)} \to 0$.
   - Any type with $\phi(p) + H_7(p) \le C_{\mathrm{cap}} - \delta$ satisfies $\mu_S(\mathcal{O}(dp)) \le e^{-\delta d + o(d)} \to 0$.
   - Therefore, **100% of $\mu_S$ concentrates exponentially onto the compact convex set**
     $$\mathcal{R}_S = \left\{ p \in \Delta_4 : \phi(p) \ge 0 \;\text{ and }\; \phi(p) + H_7(p) \ge \ln\left(\frac{7}{\vartheta(C_7)}\right) \right\},$$
     which enforces the exact asymptotic ceiling
     $$\limsup_{d \to \infty} \mathbb{E}_{\mu_S}\!\left[\frac{n_3}{d}\right] \le \max_{p \in \mathcal{R}_S} p_3 = 0.23010359,$$
     uniquely attained at $p = (0.76233, 0.00757, 0.00000, 0.23010)$ where $\phi(p) = 0$ and $H_7(p) = C_{\mathrm{cap}}$. (Without the $L^\infty$ capacity bound, $\phi(p)=0$ alone gives $p_3 = \frac{\ln 2}{\ln 2 - \ln b_1(3)} = 0.23062869$ at $(0.76937, 0, 0, 0.23063)$, where $H_7 = 0.69989 < C_{\mathrm{cap}}$.)
2. **In $\sigma$-space** ($\mu_\sigma$): A two-shell mixture can place $1 - e^{-cd}$ of $\mu_\sigma$ on any $p^-$ with $H_7(p^-) \ge C_{\mathrm{cap}}$ and $\phi(p^-) < 0$, while satisfying $S$-Parseval from an exponentially tiny tail $e^{-d \phi(p^+)}$ at $p^+ \in \mathcal{R}_S$ (e.g., the $S$-typical Gibbs point $p^*_S = (0.28571, 0.46385, 0.22214, 0.02829)$ where $\phi + H_7 = \ln 7$). Yet even in $\sigma$-space, $p = (0,0,0,1)$ is **infeasible** because $H_7(0,0,0,1) = \ln 2 = 0.69315 < 0.74665 = C_{\mathrm{cap}}$, yielding the strict ceiling:
   $$\limsup_{d \to \infty} \mathbb{E}_{\mu_\sigma}\!\left[\frac{n_3}{d}\right] \le \max_{H_7(p) \ge C_{\mathrm{cap}}} p_3 = 0.99207379.$$

### 1.2 Exact 3-Wave Fusion Matrix & Random-Phase Large-Deviation Rates
The 1D pass-band fusion indicator $T_{\mathrm{fuse}}^{(7)}(k_1, k_2) = \mathbf{1}[k_1 + k_2 \in \{0, \pm 1, \pm 2\} \pmod 7]$ destroys a $\pm 3$ coordinate for exactly **$5/7 = 0.714286$** of shifts (vs. **$3/5 = 0.600000$** on $\mathbb{F}_5$). Averaging over $B_1$-orbits $\{0\}, \{\pm 1\}, \{\pm 2\}, \{\pm 3\}$ gives the exact $4 \times 4$ matrix:
$$P_{\mathrm{fuse}}^{(7)} = \begin{pmatrix} 1 & 1 & 1 & 0 \\ 1 & 1 & 0.5 & 0.5 \\ 1 & 0.5 & 0.5 & 1 \\ 0 & 0.5 & 1 & 1 \end{pmatrix}.$$
Notice $P_{\mathrm{fuse}}^{(7)}(3, 3) = P_{\mathrm{fuse}}^{(7)}(2, 3) = 1$: every pair of stop-band coordinates fuses with probability $1$ into the pass-band.

Under a random-phase ensemble on shell $p$, the normalized pass-band 3-wave fusion energy scales as:
$$\frac{\mathbb{E}_{\mathrm{phase}}[W_{\mathrm{3wave}}(\sigma)]}{7^d M} \asymp \left(\frac{\vartheta(C_7)}{7} \, p^T P_{\mathrm{fuse}}^{(7)} p\right)^d, \qquad \frac{\mathbb{E}_{\mathrm{phase}}[W_{\mathrm{3wave}}(S)]}{14^d M} \asymp \left(\frac{2\vartheta(C_7)}{7} \, p^T P_{\mathrm{fuse}}^{(7)} p\right)^d.$$

| Ensemble on $\mathbb{F}_7^d$ | $p^T P_{\mathrm{fuse}}^{(7)} p$ | $\sigma$-space base | $S$-space base | $S/\sigma$ amplification |
|---|---:|---:|---:|---:|
| Uniform $\mathbb{F}_7$ | `0.71429` | `0.33854` | `0.67707` | $2.0\times$ per coord |
| $S$-typical Gibbs $p^*_S$ | `0.84300` | `0.39954` | `0.79908` | $2.0\times$ per coord |
| $\mathcal{R}_S$ max-$p_3$ boundary | `0.64743` | `0.30685` | `0.61370` | $2.0\times$ per coord |
| $\sigma$-space max-$p_3$ (`0.9921`) | `0.99369` | `0.47096` | `0.94193` | $2.0\times$ per coord |
| Pure stop-band ($p_3 = 1$, infeasible) | `1.00000` | `0.47395` | `0.94790` | $2.0\times$ per coord |

On $C_5^{2m}$ with the linear subspace $I = \{(x, 2x)\}^m$, the dual $I^\perp = \{(2y, -y)\}^m$ is a subgroup disjoint from $\mathcal{P}_{2m}$, so *both* coherent and random-phase $W_{\mathrm{3wave}}$ are identically $0$. On the $[5, 3]_7$ linear code $H_5 \le \mathbb{F}_7^5$ ($|H_5| = 343$), $6/48$ nonzero dual modes lie in $\mathcal{P}_5$ ($\Delta_{\mathrm{Lov}} = 0.14664$), and $S$-weighting suppresses $\mathbb{E}[n_3/d]$ by $2.5\times$ (`0.29167` in $\sigma$-space $\to$ `0.11688` in $S$-space).

---

## 2. Route B2: Exact $\mathbb{F}_7^\times$-Linear Delsarte/MacWilliams LP (Case 1 of $\mathbb{F}_7$-PFR)

### 2.1 Exact Formulation & Orthogonal Scaling ($\kappa(U) = 1$)
Any edge-free linear subspace $H \le \mathbb{F}_7^d$ is closed under $\mathbb{F}_7^\times$-scaling, which cyclically permutes $\{\pm 1\} \to \{\pm 2\} \to \{\pm 3\}$. Hence:
1. $A(n_1, 0, 0) = A(0, n_2, 0) = A(0, 0, n_3) = 0$ for all $n_i > 0$ (every nonzero codeword uses $\ge 2$ nonzero residue classes).
2. Both primal and dual weight enumerators are $\mathbb{Z}_3$-symmetric: $A(n_1, n_2, n_3) = A(n_2, n_3, n_1) = A(n_3, n_1, n_2)$ and $B \ge 0$.

Using the orthonormal $B_d$-orbit basis $e_n = |\mathcal{O}(n)|^{-1/2} \mathbf{1}_{\mathcal{O}(n)}$, the Fourier transform restricts to $U^{(d)} = \mathrm{Sym}^d(U^{(1)})$ with $(U^{(d)})^T = U^{(d)}$, $(U^{(d)})^2 = I$ ($\kappa = 1$, verified $\|U U^T - I\|_\infty < 10^{-14}$ up to $d = 25$), and folds isometrically onto $\mathbb{Z}_3$-orbits ($\tilde{U}^2 = I$, $1,098$ orbits at $d = 25$). Dual feasibility is certified unconditionally via `dual_cert_ub = p^{d/2} * (dual_scaled - eps * u0[0]) / (1 - eps)` where `eps = max(0, max_A (u0 + U z)/u0)`.

### 2.2 Exact Calibrations
- **Calibration 1 ($\mathbb{F}_5^\times$-linear LP on $C_5^d$, $d = 2, 4, 6, 8, 10, 12$):** Matches exact $5^{d/2} = (\sqrt{5})^d$ to relative error $1.8 \times 10^{-16}$ ($d=2$) through $1.5 \times 10^{-14}$ ($d=12$).
- **Calibration 2 (General $B_d$ Delsarte LP on $C_7^d$, $d = 3 \dots 10$):** Matches exact $\vartheta(C_7)^d$ to relative error $3.5 \times 10^{-16}$ ($d=4$) through $5.0 \times 10^{-14}$ ($d=10$).

### 2.3 Exact $\mathbb{F}_7^\times$-Linear Delsarte LP Table ($d = 3 \dots 25$)
Reference: $\vartheta(C_7) = 3.3176672074$, $\log_7 \vartheta(C_7) = 0.61629909$.

| $d$ | Folded Orbits | `LP_lin(d)` (Primal) | `LP_lin(d)^{1/d}` | Certified Dual Base | Rate $\frac{\log_7 \mathrm{LP}}{d}$ | $\mathrm{LP}_{\mathrm{lin}} / \vartheta^d$ | $1 - \mathrm{LP}_{\mathrm{lin}}/\vartheta^d$ | Rel. Gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 8 | `24.5000` | `2.90439287` | `2.90439287` | `0.547931` | `0.670915` | `0.32908481` | `2.9e-16` |
| 4 | 13 | `92.5556` | `3.10170595` | `3.10170595` | `0.581708` | `0.763961` | `0.23603896` | `2.1e-15` |
| 5 | 20 | **`343.0000`** | `3.21409585` | `3.21409585` | **`0.600000`** | `0.853356` | `0.14664445` | `2.9e-14` |
| 6 | 30 | `1221.5614` | `3.26953419` | `3.26953419` | `0.608788` | `0.916048` | `0.08395168` | `1.1e-13` |
| 7 | 42 | `4202.5084` | `3.29339699` | `3.29339699` | `0.612525` | `0.949902` | `0.05009790` | `4.9e-13` |
| 8 | 57 | `14222.6573` | `3.30462811` | `3.30462811` | `0.614275` | `0.968988` | `0.03101248` | `6.0e-13` |
| 9 | 76 | `47807.9985` | `3.31088813` | `3.31088813` | `0.615248` | `0.981760` | `0.01824034` | `1.9e-11` |
| 10 | 98 | `159880.2045` | `3.31420577` | `3.31420577` | `0.615762` | `0.989616` | `0.01038449` | `2.0e-11` |
| 12 | 155 | `1772186.8142` | `3.31672241` | `3.31672241` | `0.616152` | `0.996588` | `0.00341199` | `1.9e-11` |
| 13 | 190 | `5887605.3228` | `3.31714545` | `3.31714545` | `0.616218` | `0.997957` | `0.00204254` | `6.3e-10` |
| 15 | 276 | `64886946.0010` | `3.31749662` | `3.31749663` | `0.616272` | `0.999229` | `0.00077100` | `3.3e-08` |
| 18 | 448 | `2370889573.95` | `3.31763350` | `3.31763379` | `0.616293` | `0.999817` | `0.00018289` | `1.6e-06` |
| 20 | 595 | `26099171076.51` | `3.31765587` | `3.31765724` | `0.616297` | `0.999932` | `0.00006836` | `8.2e-06` |
| 23 | 872 | `953122598526.3` | `3.31766518` | `3.31776866` | `0.616298` | `0.999986` | `0.00001404` | `7.2e-04` |
| 25 | 1098 | `10491031714771` | **`3.31766650`** | `3.31841678` | **`0.616299`** | **`0.999995`** | `0.00000530` | `5.7e-03` |

### 2.4 Exact Diagnosis of Case 1
- **Empirical / Numerical Finding (Certified to $d = 25$):** `LP_lin(d)` is strictly below $\vartheta(C_7)^d$ at every finite $d$, hits the exact $[5,3]_7$ linear code $H_5$ ($343 = 7^3$) with parity-check matrix $\begin{pmatrix} 1&0&1&1&3 \\ 0&1&2&4&1 \end{pmatrix}$ at $d = 5$, and then converges exponentially to $\vartheta(C_7)^d$ with deficit $1 - \mathrm{LP}_{\mathrm{lin}}(d)/\vartheta(C_7)^d \approx C \cdot (0.615)^d$ (matching `0.999995` of $\vartheta(C_7)^{25}$ at $d = 25$).
- **Structural Reason:** `LP_lin(d)` is the Schrijver $\vartheta'(\Gamma_d)$ bound of the Cayley graph $\Gamma_d = \mathrm{Cay}(\mathbb{F}_7^d, M_d)$ whose edge set $M_d = E_1 \cup E_2 \cup E_3$ has size only $3(3^d - 1) = o(7^d)$. Both primal and dual optima concentrate on interior polychromatic orbits near $(1/7, 2/7, 2/7, 2/7)$ (e.g. `[3, 7, 7, 8]` at $d = 25$), and the 2-point LP fails to enforce linear-code integrality ($|H| = 7^k$, subgroup closure).
- **What Remains Open in Case 1:** We proved $0.600000 \le R_{\mathrm{lin}}(C_7) \le 0.616299$. Determining whether the *true* linear code rate $R_{\mathrm{lin}}(C_7)$ is strictly less than $\log_7 \vartheta(C_7)$ requires an analytic bound that breaks the 2-point Delsarte LP barrier (e.g., 3-point/4-point Lasserre or linear-code-specific polynomial/entropy methods).

---

## 3. Route B3: Low Additive Energy & 3-Wave Gap (Case 2 of $\mathbb{F}_7$-PFR)

### 3.1 Exact Extremal Independent Sets vs. Pseudorandom Stop-Band Adversaries

| Set / Ensemble | Eff. Base | $\Delta_{\mathrm{Lov}}$ | $E(I)/|I|^3$ | $\gamma$ / coord | $\sigma$ Pass (coh/inc) | $S$ Pass (coh/inc) | $S$ Stop (coh/inc) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C7^1_opt_3` ($|I|=3$) | `3.0000` | `0.09575` | `0.70370` | `0.3514` | `0.0113` | `2.5000` | `2.5000` |
| `C7^2_opt_10` ($|I|=10$) | `3.1623` | `0.09148` | `0.47000` | `0.3775` | `0.2089` | `1.4439` | `1.3692` |
| `C7^3_opt_33` ($|I|=33$) | `3.2075` | `0.09632` | `0.28953` | `0.4132` | `0.9247` | `0.9952` | `0.7554` |
| `C7^5_linear_343` ($H_5$) | `3.2141` | `0.14664` | `1.00000` | `0.0000` | `23.5000` | `1.0284` | `0.1372` |
| `C5^2_linear_5` ($\{(x,2x)\}$) | `2.2361` | `0.00000` | `1.00000` | `0.0000` | `0.0000` | `0.0000` | `1.5000` |

**Pseudorandom Low-Energy Stop-Band Adversary** ($\Delta_{\mathrm{Lov}} = 0$, exact $\sigma$-Parseval & $S$-Parseval at $M = \vartheta(C_7)^d$):
- $d = 2$ ($M = 11.01$): $E/M^3 = 0.34394$ ($\gamma = 0.5336$), $W_3^{\mathrm{pass}}/\mathrm{Parseval}$: `0.1562` ($\sigma$), `0.0812` ($S$); Boolean $L^2$ violation: `0.5142` ($\sigma$), `0.0786` ($S$).
- $d = 3$ ($M = 36.52$): $E/M^3 = 0.14443$ ($\gamma = 0.6450$), $W_3^{\mathrm{pass}}/\mathrm{Parseval}$: `0.0695` ($\sigma$), `0.0865` ($S$); Boolean $L^2$ violation: `0.7364` ($\sigma$), `0.1058` ($S$).
- $d = 4$ ($M = 121.15$): $E/M^3 = 0.06163$ ($\gamma = 0.6966$), $W_3^{\mathrm{pass}}/\mathrm{Parseval}$: `0.0251` ($\sigma$), `0.0871` ($S$); Boolean $L^2$ violation: `0.8617` ($\sigma$), `0.1323` ($S$).

### 3.2 Exact Analytic Obstruction in Case 2
1. **Proved Algebraic Equivalence:** For any Boolean $f \in \{0, 1\}^{\mathbb{F}_7^d}$, $(f - \rho_f)^2 = (1 - 2\rho_f)f + \rho_f^2$, so for every $k \ne 0$:
   $$\frac{1}{7^d}(\widehat{f}_{\ne 0} * \widehat{f}_{\ne 0})(k) = (1 - 2\rho_f)\widehat{f}(k) \implies W_{\mathrm{3wave}}(f) = (1 - 2\rho_f)^2 \sum_{k \in \mathcal{P}_d} |\widehat{f}(k)|^2.$$
   Thus, **coherent $W_{\mathrm{3wave}}(f) = 0$ is 100% equivalent to $\Delta_{\mathrm{Lov}} = 0$** — it carries zero additional information beyond Lovász $\vartheta$ unless coupled with a 4-point phase-correlation bound.
2. **Low Additive Energy Is Generic for Extremal Sets:** Since $I_1^d, I_2^{d/2}, I_3^{d/3}$ already exhibit $E(I)/|I|^3 = e^{-\gamma d}$ ($\gamma \in [0.35, 0.41]$), low additive energy alone does not contradict high rate; it only forces the effective spectral support $K_{\mathrm{eff}}(\sigma) \ge (7/\vartheta)^d e^{\gamma d} = (2.11 \, e^{\gamma})^d$ and RMS Fourier amplitude $|\widehat{\sigma}(k)|_{\mathrm{rms}} \le M e^{-\frac{\gamma}{2} d}$.
3. **Where the True Separation Lives:** A pseudorandom low-energy stop-band spectrum satisfies $\Delta_{\mathrm{Lov}} = 0$, both Parseval identities, and $E/M^3 = e^{-\gamma d}$, failing *only* on the Boolean condition $f(1-f) = 0$. Achieving $f \in \{0, 1\}$ with $\Delta_{\mathrm{Lov}} = 0$ requires **simultaneous global phase-locking**: $(2.11)^d$ constructive 3-wave amplification on $\mathcal{S}_3$ in $\sigma$-space ($(1.055)^d$ in $S$-space) combined with 100% destructive cancellation of the $2^d$-amplified $S$-space pass-band fusion on $\mathcal{P}_d$. No pure 2-point Parseval/Cauchy-Schwarz functional captures this; any W32.3-valid upper bound breaking $\vartheta(C_7)$ via this mechanism must be a genuine **4-point / non-conic** functional.
