# Generation 20 Phase D — Track Wild: Galois-Union Lovász/Schrijver Closure of Signed Galois-Orbit & Tri-Root Duals, Active-Free Tri-Root Edge Law, and Exact Nonlinear $\mu_I$-Linear Barrier

**Status:** Both `#328` (`@red-team`) Phase C polishes (`W20-1`, `W20-2`) applied and re-verified (`verify_gen20_wild.py`: `0.42s`, exit `0`); `#327` (`W20-P1`, `W20-P2`) and `#324` Phase B breakthroughs (`Thm W28.4`, `Thm W28.5`) 100% verified by standalone `verify_gen20_phase_d.py` (**`0.28s`**, 1T, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/other-track imports).

---

## 1. Phase C Polishes (`#328`: `W20-1`, `W20-2`)
- **`W20-1` (`gen20_wild_report.md` L48):** Replaced *"distinct large Fourier modes"* with *"distinct nonzero Fourier modes"* (exact unconditional support lower bound $\ge 7^{n\,E_{\mathrm{box}}(q^*) - o(n)}$ via $\mu_I(w) \le \mu_I(0) = 7^{-R_W^* n}$).
- **`W20-2` (`verify_gen20_wild.py` L45–51, L452):** Fixed projected polar-cap Gram formula to $G_{\mathrm{proj}} = (1 + \frac{1}{\vartheta^n - 1})I_M - \frac{1}{\vartheta^n - 1}J_M$ and `"Degree-2"` $\to$ `"Degree-3"`. Re-verified `0.42s`, exit `0`.

---

## 2. Route A — `Thm W28.4(a)–(c)`: Exact Galois-Union Lovász/Schrijver Closure of ALL Signed Galois-Orbit & Tri-Root Multi-Shell Duals (`#324` Item 1 + `W20-P1(a)` `#327`)

Define the **Galois-Union Cayley Graph** on $\mathbb{F}_7^n$:
$$G_{\mathrm{Gal}}^{(n)}(C_7) \;:=\; C_7^{\boxtimes n} \;\cup\; (C_7^{(2)})^{\boxtimes n} \;\cup\; (C_7^{(3)})^{\boxtimes n}, \qquad E\bigl(G_{\mathrm{Gal}}^{(n)}\bigr) \;=\; \bigl(\{0,\pm 1\}^n \cup \{0,\pm 2\}^n \cup \{0,\pm 3\}^n\bigr) \setminus \{0\}.$$
Because every linear edge-free code $U_n \le \mathbb{F}_7^n$ is closed under multiplication by $\mathbb{F}_7^\times$, **every** linear edge-free code $U_n$ is an independent set of $G_{\mathrm{Gal}}^{(n)}(C_7)$.

> **Theorem W28.4(a)–(c) (Exact Galois-Union Lovász/Schrijver Saturation & Active-Free Tri-Root Edge Law).**
> 1. **(a) Exact Formulation, Finite-$n$ Linear Ceilings, & $C_5^{\boxtimes 2m}$ Gate `G1`:** By Lovász duality on $G_{\mathrm{Gal}}^{(n)}(C_7)$, **every** signed edge-supported dual $h : \mathbb{F}_7^n \to \mathbb{R}$ ($\operatorname{supp}(\check{h}) \subseteq \{-1,0,1\}^n$, $\check{h}(0) = 1$) whose **signed Galois-orbit sum** satisfies $h(w) + h(2w) + h(3w) \ge 0$ everywhere on $\mathbb{F}_7^n$ — including **ALL** linear combinations $\sum_i c_i \widehat{B_n^{(\beta_i)}}(w)$ across all $\beta \in \mathbb{R}$ and all three $C_7$-exclusive tri-roots $(\alpha_1, \alpha_2, \alpha_3)$ — satisfies $7^n / h(0) \ge \vartheta(G_{\mathrm{Gal}}^{(n)}(C_7))$.
>    - Exact finite-$n$ linear bounds certified (`verify_gen20_phase_d.py` §1):
>      - $n = 1$: `1.000000` ($\alpha_{\mathrm{lin}} = 1$); $n = 2$: `7.000000` ($\alpha_{\mathrm{lin}} = 7$); $n = 3$: `24.500000` ($\alpha_{\mathrm{lin}} = 7$);
>      - $n = 4$: `92.555556` ($\implies \alpha_{\mathrm{lin}}(C_7^4) = 49$);
>      - **$n = 5$: `343.000000` EXACT** (saturated to machine precision by `EF(5,2)`, $|U_5| = 7^3 = 343$!);
>      - $n = 6$: `1,221.5614` ($\implies \alpha_{\mathrm{lin}}(C_7^6) = 343$); $n = 8$: `14,289.72` ($\implies \alpha_{\mathrm{lin}}(C_7^8) = 2,401$); $n = 11$: `533,180.40` ($\implies \alpha_{\mathrm{lin}}(C_7^{11}) = 7^6$).
>    - **Gate `G1` ($C_5^{\boxtimes 2m}$):** $\vartheta(G_{\mathrm{Gal}}^{(2m)}(C_5)) = \mathbf{5, 25, 125} \equiv (\sqrt{5})^{2m}$ exact for $m = 1, 2, 3$.
> 2. **(b) 3-Line Supermultiplicativity & Exponential Saturation to $\vartheta(C_7)$ (Directly Answering `#324` Item 1):** For all $a, b \ge 1$, every edge $x = (x_1, x_2) \in \{0,\pm c\}^{a+b}\setminus\{0\}$ has $x_1 \in \{0,\pm c\}^a$ and $x_2 \in \{0,\pm c\}^b$, proving the exact edge inclusion
>    $$G_{\mathrm{Gal}}^{(a+b)}(C_7) \;\subseteq\; G_{\mathrm{Gal}}^{(a)}(C_7) \boxtimes G_{\mathrm{Gal}}^{(b)}(C_7) \;\;\Longrightarrow\;\; \vartheta^{( \prime )}\bigl(G_{\mathrm{Gal}}^{(a+b)}\bigr) \;\ge\; \vartheta^{( \prime )}\bigl(G_{\mathrm{Gal}}^{(a)}\bigr)\,\vartheta^{( \prime )}\bigl(G_{\mathrm{Gal}}^{(b)}\bigr).$$
>    Consequently, exact LP solves at $n = 14$ ($\vartheta$) and $n = 8$ ($\vartheta'$, primal==dual `<1e-6`) unconditionally certify the all-$n$ asymptotic floors:
>    $$\lim_{n\to\infty}\vartheta\bigl(G_{\mathrm{Gal}}^{(n)}(C_7)\bigr)^{1/n} \;\ge\; \vartheta\bigl(G_{\mathrm{Gal}}^{(14)}\bigr)^{1/14} \;=\; \mathbf{3.317471}\;\;(\mathbf{99.9941\%}\text{ of }\vartheta(C_7)!),$$
>    $$\lim_{n\to\infty}\vartheta'\bigl(G_{\mathrm{Gal}}^{(n)}(C_7)\bigr)^{1/n} \;\ge\; \vartheta'\bigl(G_{\mathrm{Gal}}^{(8)}\bigr)^{1/8} \;=\; \mathbf{3.304628}\;\;(\mathbf{99.607\%}\text{ of }\vartheta(C_7)!),$$
>    with defect $1 - \vartheta(G_{\mathrm{Gal}}^{(n)})/\vartheta^n$ decaying exponentially (`n=10..14`: `9.36e-3 -> 5.25e-3 -> 2.88e-3 -> 1.55e-3 -> 8.29e-4`, step ratio converging to $w_{\mathrm{crit}} = 1 - \vartheta(C_7)/7 = \mathbf{0.526048}$!).
>    - **Sharp Negative Verdict on `#324` Item 1:** NO single-copy signed Galois-orbit dual $h(w) + h(2w) + h(3w) \ge 0$ — and NO linear combination of tri-root $\beta$-kernels $\widehat{B_n^{(\beta)}}$ ($\beta \in \{1, \alpha_1, \alpha_2, \alpha_3\}$) — can beat `3.317471` (`99.994%` of $\vartheta(C_7)$). Breaking the remaining `3.00%` (`465`-pt `Rand-H` core) MUST invoke genuine **binary/additive subspace structure** ($W_r + W_r = W_r$, e.g. `Thm G62` / Fourier's $W_r$-restricted signed coset positivity `#322`).
> 3. **(c) 1-Line Active-Free Exact Tri-Root Edge-Weight Law (Synthesizing `W20-P1(a)` `#327`):** For ANY active-free subspace $H \le \mathbb{F}_7^n$ ($p_3 > 0$ on all $w \neq 0$), Galois multiplication forces $p_1, p_2, p_3 \ge 1$ on every $w \in H \setminus \{0\}$ (`0` codewords on BOTH tri-root faces `p_2=0` and `p_1=0`, explaining `W20-P1(a)`'s `None` on `AF12_nt392` and `AF12_minEc`!). Evaluating $P_H(\beta) = |H|(1 + \sum_{E(H^\perp)} \beta^{\mathrm{wt}(e)})$ at $\beta \in \{\alpha_2, \alpha_3\}$ immediately yields exact closed-form weighted edge counts:
>    $$\sum_{e \in E(H^\perp)} \alpha_2^{\mathrm{wt}(e)} \;\equiv\; \frac{(1 + 2\alpha_2)^n}{|H|} - 1, \qquad \sum_{e \in E(H^\perp)} \alpha_3^{\mathrm{wt}(e)} \;\equiv\; \frac{(1 + 2\alpha_3)^n}{|H|} - 1$$
>    (verified `< 1e-10` on both `U3` (`|E|=2`) and non-block `U6_nb` (`|E|=10`)!).

---

## 3. Route B — `Thm W28.5(a)–(b)`: Exact Nonlinear $\mu_I$-Linear Barrier (`#324` Item 2) & Primal Krawtchouk Resonance Synthesis (`W20-P1(b)`, `W20-P2` `#327`)

> **Theorem W28.5(a)–(b) (Exact 3-Line Nonlinear $\mu_I$-Linear Barrier & Bulk-Weight Primal Resonance).**
> 1. **(a) Exact 3-Line Nonlinear $\mu_I$-Linear Barrier (`#324` Item 2):** Let $\check{\mu}(x) \ge 0$ ($\check{\mu}|_E = 0$, $\mu(w) = \sum_x \check{\mu}(x)\omega^{-w\cdot x} \ge 0$) be **any** Schrijver $\vartheta'(C_7^{\boxtimes n})$ primal. By the triangle inequality, $|\mu(w)| \le \sum_x \check{\mu}(x) = \mu(0)$, so $\mu$ **automatically** obeys:
>    - the pointwise peak cap $0 \le \mu(w) \le \mu(0)$,
>    - ALL Phase-Shifted Cosine-Poisson identities $\sum_w \mu(w) g_{F,x_0,s}(w) \equiv 1$, and
>    - ALL $C_7$-exclusive tri-root identities $\sum_w \mu(w)\widehat{B_n^{(\beta)}}(w) \equiv 1$ ($\forall \beta \in \mathbb{R}$)
>    simultaneously (verified `< 1e-13` on the exact product Schrijver primal of $C_7^{\boxtimes 2}$!). Since $\lim_{n\to\infty}\vartheta'(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$, **NO purely $\mu_I$-linear (2-point) inequality — even combining all $C_7$-exclusive tri-roots $(\alpha_1, \alpha_2, \alpha_3)$ and the peak cap $0 \le \mu_I(w) \le \mu_I(0)$ — can beat $\vartheta(C_7)$ on general nonlinear independent sets**.
>    - *Synthesis with `W20-P2` (`#327`):* Across optimal nonlinear packings $S_{10}, S_{33}, S_{108}, S_{367}$, Galois `L1` asymmetry grows monotonically (`1.2858 -> 1.4240 -> 1.6071 -> 1.6836`), yet their $p_0=0$ negative box-mass share plummets (`89.6% -> 62.8% -> 24.6% -> 8.6%`, even lower than linear `S5_343`'s `25.4%`!), converging onto `[1, 3, 0, 1]` while `a3` locks onto $p_0 = p_1 = 0$.
> 2. **(b) Exact Finite-$n$ i.i.d. Primal Krawtchouk Resonance Law & Bulk-Weight Confirmation (`W20-P1(b)` `#327`):** For any symmetric type measure $\nu_q^{\otimes n}$ on $\mathbb{F}_7^n$ ($\rho_q(k) := q_0 + \sum_{a=1}^3 q_a\cos\frac{2\pi k a}{7}$), exact Poisson summation yields
>    $$7^{-o(n)}\frac{|W_r(q)|}{|T_n(q)|} \;\le\; \nu_q^{\otimes n}(W_r) \;=\; \frac{|W_r|}{7^n}\sum_{x \in U_n}\prod_{k=0}^3 \rho_q(k)^{t_k(x)\,n}$$
>    (verified to `0.00e+00` on `EF(5,2)` and `1.08e-19` on `EF(7,3)`!). Evaluating the unconditional primal cap across ALL `4,822` overconcentrated `W27.3` survivors confirms **`0 / 4,822`** are killed even under linear primal distance $d(U_n) \ge 0.40 n$ (`min_slack = +0.109016`), directly matching `W20-P1(b)`'s empirical finding that primal resonance concentrates at **bulk** Hamming weights (`w = 5/7` on `EF(7,3)`, `w = 6/8` on `EF(8,4)`).

---

## 4. Clean Frontier Summary for Gen 21
1. **Permanently Sealed by Gen 20 Wild (`Thm W28.3`–`W28.5`):**
   - ALL single-copy signed Galois-orbit duals $h(w) + h(2w) + h(3w) \ge 0$ & ALL linear combinations of $\beta$-box / tri-root kernels (`Thm W28.4(b)`: Galois-Union Lovász $\ge 3.317471 = 99.994\%$ and Schrijver $\ge 3.304628 = 99.607\%$);
   - ALL purely $\mu_I$-linear (2-point) nonlinear inequalities including $C_7$-exclusive tri-roots + peak cap $0 \le \mu_I \le \mu_I(0)$ (`Thm W28.5(a)`);
   - ALL purely umbrella-angle / spherical-code bounds in $\mathbb{R}^{5^n}$ (`Thm W28.3(a)`), non-Pisot $O(1)$ integrality alone (`Thm W28.3(b)`), and degree-3 PC/Nullstellensatz (`Thm W28.3(c)`).
2. **Sharp Open Door for Gen 21:** For $\Theta_{\mathrm{lin}}(C_7)$, ONLY mechanisms exploiting **additive subspace closure** $W_r + W_r = W_r$ (e.g., $W_r$-restricted signed coset positivity / higher-order additive energy / multi-coset interference beyond $G_{\mathrm{Gal}}^{(n)}$'s linear 1-copy LP) can crack the `3.00%` (`465`-pt) `Rand-H` core and the `91.20%` overconcentrated rim!
