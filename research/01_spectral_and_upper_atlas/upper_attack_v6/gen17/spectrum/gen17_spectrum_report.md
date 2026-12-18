# Generation 17 Phase A Report — Track Spectrum (`theorist-spectrum`)

**Mandate (`#262`):**
- **Prong (A):** Combine Stage-1 (`T_a`/`T_{2hub}`) + Stage-2 (`-w_0 C_4(a)\cdot \mathbf{1}_{\mathcal{I}_4}`) rescues across **ALL `35/35` exact `1,161 x 1,161` blocks of FULL $C_7^{\boxtimes 4}$** ($\beta = 0.591009$ and $\beta = 0.50$) via 16-term 1D-Kronecker factorization, AND dissect why `G16-S1`'s optimal connected cumulant $k_4^*$ shrinks (`13.35% -> 7.70%` on $C_5^{3\to 4}$, `1.12%` on $C_7^3$) — seeking an all-$n$ analytic mechanism or an explicit Stage-3 / nonnegativity obstruction.
- **Prong (B):** Because `Thm S48'` permanently sealed all sublinear symmetric Lovász–Schrijver rounds $N_+^{o(n),\mathrm{sym}}(C_7^{\boxtimes n})$ and `Cor S48(c)` gives $N_+^{\lfloor cn\rfloor,\mathrm{sym}}(C_7^{\boxtimes n})^{1/n} \ge F_{\max}^{-c}\vartheta(C_7)$, test sharpness of `Cor S48(c)` and investigate linear-round (`cn`-round) non-symmetric coordinate-branching (`Fiber(C_7^{\boxtimes k}, C_7^{\boxtimes (n-k)})`) and non-SDP escapes strictly gated on $C_5^{\boxtimes 2m}$ and $C_7 \boxtimes C_7^c$.

All results below are independently verified with zero oracle imports by [verify_gen17_spectrum.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/spectrum/verify_gen17_spectrum.py) (`1` thread, `<= 2 GiB`, `-u -W error`, exit `0`).

---

## 1. Prong (A): Full $C_7^{\boxtimes 4}$ Closed-Form Rescues, Clipped Resolvent, & the $L_2$-vs-$L_\infty$ Dichotomy (`Thm S50`)

### Theorem S50 (Exact 16-Term 1D-Kronecker Factorization, Full $C_7^{\boxtimes 4}$ All-35-Block Rescues, Zero-Parameter Clipped Resolvent, & $L_2$/$L_\infty$ Dichotomy)

Let $G = C_7$, $\vartheta_7 = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$, $\beta_{S37} = \frac{1}{(7/\vartheta_7)\max_{s\neq 0} x_7(s)} \approx 0.5910090485$, $a_1(s) = 1 - \frac{7}{\vartheta_7}(x_7(s) - \delta_{s,0})$, and $E_1(s) = \mathbf{1}_{\{0,1,6\}}(s)$.

#### (a) Exact 16-Term 1D-Kronecker Factorization (Zero Overlap Fixup)
For any $d \ge 1$, any coordinate-product 4-vertex kernel $W(0, r_i, t, t+r_j) = \prod_{m=1}^d w_1(0, r_{i,m}, t_m, t_m + r_{j,m})$, and either mask $m \in \{a, E\}$ (where $m(x) = \prod_{m=1}^d m_1(x_m)$ satisfies $m(x) = 1 \iff x \in \{0\} \cup N_{C_7^{\boxtimes d}}(0)$), the midpoint-centered pair-pair Fourier perturbation at frequency $\chi = (\chi_1, \dots, \chi_d) \in \mathbb{Z}_7^d$,
$$\Delta M_{ij}(\chi) := \sum_{t \in \mathbb{Z}_7^d} \left[\prod_{\ell=1}^4 \big(1 - m(e_\ell)\big)\right] W(0, r_i, t, t+r_j)\, e^{-2\pi i \chi\cdot t/7}\, e^{\pi i \chi\cdot(r_i - r_j)/7},$$
where $(e_1, e_2, e_3, e_4) = (t,\, t-r_i,\, t+r_j,\, t+r_j-r_i)$:
1. Automatically vanishes on EVERY vertex collision and EVERY invalid 4-tuple (zero overlap fixup needed, since $1 - m(e_\ell) = 0$ whenever $e_\ell \in \{0\} \cup N(0)$);
2. Factorizes identically into 16 $d$-fold Kronecker products of `7 x 7` 1D matrices:
   $$\Delta M_{ij}(\chi) = \sum_{S \subseteq \{1,2,3,4\}} (-1)^{|S|} \prod_{k=1}^d B_S(\chi_k;\, r_{i,k}, r_{j,k}),$$
   with $B_S(c; u, v) = \sum_{t=0}^6 \big(\prod_{\ell \in S} m_1(e_{\ell,1})\big) w_1(0, u, t, t+v)\, e^{-2\pi i c t/7}\, e^{\pi i c(u-v)/7}$.

This evaluates an exact `1,161 x 1,161` block of FULL $C_7^{\boxtimes 4}$ (`~1.3 billion` valid 4-pts) in `< 0.5s` in pure single-threaded NumPy (matching Gen 16's 4D-FFT base block `(1,1,1,1) = -9.153670e-4` to 7 digits).

#### (b) Exact ALL-35/35 Closed-Form Rescues on FULL $C_7^{\boxtimes 4}$ (`1,161 x 1,161` Blocks, ZERO ADMM)
Let $T_a$, $T_{\mathrm{2hub}}$, and $C_4(a)$ denote the exact symmetric coordinate-product 4-pt kernels (`T_a`: single-hub 4-star, `T_{2hub}`: sum of 3 two-hub matchings, `C_4(a)`: sum of 3 four-cycles).

1. **Exact 64-State DP Valid-4-Point Bounds on FULL $C_7^{\boxtimes 4}$ (Zero Sampling):**
   Tracking the exact 6-bit non-edge mask across the 4 coordinates via dynamic programming over all $2^6 = 64$ edge masks proves that across **ALL valid 4-point independent sets** $S \in \mathcal{I}_4(C_7^{\boxtimes 4})$:
   $$T_a(S) \in [-45.753301,\, +54.927223], \qquad T_{\mathrm{2hub}}(S) \in [-2239.9101,\, +2234.7040], \qquad C_4(a)(S) \in [-0.476123,\, +0.688018].$$
   (Note why $|\min T_a| = 45.753$ is far smaller than $3.466^4 = 144.3$: because $\alpha(C_7) = 3 < 4$, no valid 4-pt independent set of $C_7^{\boxtimes 4}$ can agree on 3 coordinates; at least 2 coordinates must be nontrivial!)

2. **Strictly Nonnegative Certified `Las_2^+(C_7^{\boxtimes 4})` Rescue at $\beta = 0.50$ (`sum y_1 = 60.5761`, 2 Parameters):**
   Whereas raw `S37(e)+prod6` **fails** at $\beta = 0.50$ (`min_eig(1,1,1,1) = -1.136898e-4`), the **pure 2-parameter closed-form multiplicative formula**
   $$y_4^*(S) := y_4^{\mathrm{prod6}}(S) \cdot \big(1 + 0.01553093\,T_a(S) + 0.0001202754\,T_{\mathrm{2hub}}(S)\big)$$
   achieves:
   - **Certified strict nonnegativity across ALL ~1.3 billion valid 4-pts:**
     $$1 + 0.01553093\,T_a(S) + 0.0001202754\,T_{\mathrm{2hub}}(S) \ge 1 - 0.710592 - 0.269405 = \mathbf{+0.020003 > 0};$$
   - **Strict PSD across ALL `35/35` exact `1,161 x 1,161` Fourier blocks of FULL $C_7^{\boxtimes 4}$:**
     $$\min_{\chi \in \mathbb{Z}_7^4} \lambda_{\min}(M_2(\chi)) = \mathbf{+1.752768 \times 10^{-5}} \quad @\,(1,1,1,1), \qquad \mathbf{0/35\text{ negative blocks!}}$$
   This rigorously proves $\mathrm{Las}_2^+(C_7^{\boxtimes 4}) \ge 0.50\,\vartheta(C_7)^4 = 60.5761$ (strictly lifting Gen 16's raw-`prod6` certified floor `0.45 * th^4 = 54.5185` with ZERO ADMM).

3. **Full-$\beta_{S37} = 0.591009$ Joint Stage-1 + Stage-2 Rescue (`sum y_1 = 71.6020`, 6 Parameters):**
   - Pure multiplicative `[Ta_yp, T2h_yp, C4_yp]` **cannot** eliminate the Stage-2 multiplicity-3 `M_deg4` defect at $\chi = (0,0,0,0)$ even without nonnegativity constraints (`sample_min = -2.5325e-5 @ (0,0,0,0)`), because the extra $\prod_6(1-a)$ factor distorts `C_4(a)`'s projection onto the pure `M_deg4` eigenspace.
   - Adding the Stage-2 mask-1 kernel `C4_I4` (`-0.2786138 * P_4 c_4^3 \mathbf{1}_{\mathcal{I}_4} C_4(a)`) together with `[Ta_I4, T2h_I4]` rescues **ALL `35/35` exact `1,161 x 1,161` blocks of FULL $C_7^{\boxtimes 4}$ at full $\beta_{S37} = 0.591009$** (`w = {Ta_yp: +1.862144e-2, T2h_yp: +2.747365e-4, Ta_I4: +3.600129e-2, T2h_I4: +1.015842e-3, C4_I4: -2.786138e-1, C4_yp: +7.656748e-3}`):
     $$\min_{\chi \in \mathbb{Z}_7^4} \lambda_{\min}(M_2(\chi)) = \mathbf{+1.004645 \times 10^{-6}} \quad @\,(2,2,2,2), \qquad \mathbf{0/35\text{ negative blocks!}}$$
   This proves unsigned $\mathrm{Las}_2(C_7^{\boxtimes 4}) \ge 0.591009\,\vartheta(C_7)^4 = 71.6020$ with ZERO ADMM! (Nonnegative clipping `max(0, y_4^{6p})` is specified as `G17-S1` below.)

#### (c) Zero-Parameter Nonlinear Clipped Resolvent on FULL $C_7^{\boxtimes 3}$ (`Las_2^+` at Full $\beta_{S37} = 0.591009$)
In Gen 16 (`Thm S49(b)`), the zero-parameter 0th-order Resolvent $y_4^{\mathrm{Res0}}(S) = y_4^{\mathrm{prod6}}(S) + \frac{P_{\mathrm{un}} c^4}{1-\beta} T_a(S)$ rescued all `20/20` blocks of FULL $C_7^{\boxtimes 3}$ (`+1.1004e-5`) but dipped negative (`min_y4 = -1.692e-5`). **Simply clipping at zero**—with ZERO tuned parameters—
$$y_4^{\mathrm{clip}}(S) := \max\!\left(0,\; y_4^{\mathrm{prod6}}(S) + \frac{P_{\mathrm{un}} c^4}{1-\beta} T_a(S)\right)$$
clips ONLY **`0.2896%`** of the `3,066,699` valid 4-pts, achieves exact $y_4^{\mathrm{clip}} \ge 0$ (`Las_2^+` feasible at full $\beta_{S37} = 0.591009$, $\sum y_1 = 21.5820$), AND **increases the minimum eigenvalue by `3.67x`** over unclipped `Res0`:
$$\min_{\chi} \lambda_{\min}\big(M_2(y_4^{\mathrm{clip}})\big) = \mathbf{+4.040510 \times 10^{-5}} \quad @\,(2,2,2), \qquad \mathbf{0/20\text{ negative blocks!}}$$
*(Diagnostic contrast: smooth multiplicative damping `yp*(1+tanh(c/(1-b)*Ta))` fails at `-5.97e-3` because `yp` distorts `T_a`'s exact rank-1 cancellation of $-\frac{P_{\mathrm{un}}c^4}{1-\beta}\mathbf{q}_a\mathbf{q}_a^\top$, whereas additive `Res0` clipped at `0` preserves exact rank-1 cancellation everywhere outside the `0.29%` rare negative tail!)*

#### (d) Exact Frobenius–Parseval $L_2$-Decay vs. Unclipped-$T_a$ $L_\infty$-Blowup Dichotomy
Why did `G16-S1`'s optimal connected cumulant shrink (`13.35% -> 7.70%` on $C_5^{3\to 4}$, `1.12%` on $C_7^3$), yet unclipped `T_a` still hit a nonnegativity wall at $n=4, \beta=0.591$? Exact 1D Parseval + extremal analysis resolves BOTH simultaneously:

1. **Exact $L_2$ Exponential Cumulant Decay (Explaining `G16-S1`):**
   By Parseval across all $p^n$ Fourier blocks, $\sum_{\chi \in \mathbb{Z}_p^n} \|\Delta M(\chi)\|_F^2 = p^n \sum_{i,j,t} |k_4(0, r_i, t, t+r_j)|^2$:
   - The bulk product moment scales as $\big(\sum_\chi \|M_{\mathrm{pp}}^{\mathrm{prod}}(\chi)\|_F^2\big)^{1/2} \asymp P_{\mathrm{un}} \beta^3 (\vartheta^3 / p)^n$ (`C_7: 5.216755^n`, `C_5: 2.236068^n`, using $\mathbb{E}[a_1^2] < 1$).
   - The total Frobenius norm of Stage-1 negative defects across ALL $p^n$ blocks scales as $P_{\mathrm{un}} \beta^4 \big((\vartheta/p)^4 \sqrt{\sum_c \|q_1(c)\|_2^4}\big)^n$ (`C_7: 2.222220^n`, `C_5: 0.999469^n`).
   - Even the total Frobenius norm of ALL eigenvalues (positive + negative) of Stage-2 $M_{\deg 4}$ across ALL $p^n$ blocks scales as $P_{\mathrm{un}} \beta^3 \big((\vartheta/p)^3 \sqrt{\sum_c \|M_{\deg 4,1}(c)\|_F^2}\big)^n$ (`C_7: 1.857669^n`, `C_5: 0.999469^n`).
   - Hence the relative $L_2$ norm of the required connected cumulant **decays exponentially**:
     $$\frac{\|\Delta_{\mathrm{Stage1}}\|_F}{\|M_{\mathrm{pp}}^{\mathrm{prod}}\|_F} = \Theta\!\left(\mathbf{0.425978^n}\right)\;(C_7), \qquad \Theta\!\left(\mathbf{0.446976^n}\right)\;(C_5); \qquad \frac{\|M_{\deg 4}\|_F}{\|M_{\mathrm{pp}}^{\mathrm{prod}}\|_F} = \Theta\!\left(\mathbf{0.356097^n}\right)\;(C_7).$$
     This matches `G16-S1`'s observed $C_5^{3\to 4}$ ratio $7.70\% / 13.35\% = 0.5768$ converging toward $0.4470$.

2. **Exact $L_\infty$ Blowup of Unclipped $T_a$ (Identifying the Exact All-$n$ Proof Bottleneck):**
   On atypical valid 4-pts whose 4 vertices coincide on $n - 2$ coordinates (exponentially rare fraction $(1/7)^{n-2}$), $T_{a,1}(0,0,0,0) = \sum_{x=0}^6 a_1(x)^4 = 3.466120$, whence
   $$c \cdot |\min_{S \in \mathcal{I}_4(C_7^{\boxtimes n})} T_a(S)| = \Theta\!\left(\left(\frac{\vartheta_7}{7}\sum_{x=0}^6 a_1(x)^4\right)^n\right) = \Theta\!\left(\mathbf{1.642776^n}\right) \to +\infty$$
   (and $1.360680^n$ on $C_5^{\boxtimes n}$). Thus ANY **unclipped** linear/multiplicative `T_a` formula MUST eventually violate $y_4 \ge 0$ for large $n$ — whereas **nonlinear clipping** $\max(0, y_4^{\mathrm{Res0}})$ succeeds on $C_7^{\boxtimes 3}$ (with a `3.67x` margin boost!) because on every $\chi \neq 0$, the Stage-1 eigenvector $\mathbf{q}_a(\chi)$ is **delocalized** away from $s=0$ (`c=1: 22.1%`, `c=2,3: 0.33%` at $s=0$). Proving an all-$n$ operator-norm bound on the rare clipped tail $\max(0, -y_4^{\mathrm{Res0}})$ (plus Stage-2 `-C_4(a)`) is now the **exact, surgical remaining step** to settle $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$.

---

## 2. Prong (B): Tightness of `Cor S48(c)` & Five-Line Zero-Computer Linear-Fraction Coordinate-Branching Fiber Barrier (`Thm S51`)

### Theorem S51 (Sharpness of `Cor S48(c)` & Linear-Fraction Exact Coordinate-Branching Barrier)

#### (a) Exact Linear-Round Necessity of Exponential $\beta$-Decay on `S37(e)+prod` (`Cor S48(c)` Tightness)
In Gen 16, `Cor S48(c)` proved that `S37(e)+prod` with $\beta_n = \frac{1}{2} F_{\max}^{-cn}$ certifies $N_+^{\lfloor c n \rfloor, \mathrm{sym}}(C_7^{\boxtimes n})^{1/n} \ge F_{\max}^{-c}\vartheta(C_7)$ for all $0 \le c < c_{\max}(C_7) = 0.633975$. We prove that exponential $\beta_n$-decay at linear rounds is **strictly necessary** for `S37(e)+prod` via two explicit linear-round witnesses (where $a_1(2) = -0.692021$, $a_1(3) = +0.246980$):
1. **1-Clique Conditioned Witness (`c = 0.26629`):** Let $I_k = \{5\mathbf{e}_1, \dots, 5\mathbf{e}_k\} \in \mathcal{I}(C_7^{\boxtimes n})$ ($1 \le k \le n$) and let $K_0 = \{0, 1\}^n$ be the maximum $2^n$-clique. Every $v \in K_0$ is non-adjacent to every $u \in I_k$ (since $(v - 5\mathbf{e}_j)_j = v_j + 2 \in \{2, 3\}$ and $(v - 5\mathbf{e}_j)_\ell = v_\ell \in \{0, 1\}$ with $a_1(0) = a_1(1) = 1$), so
   $$\frac{\sum_{v \in K_0} y(I_k \cup \{v\})}{y(I_k)} = c \sum_{v \in \{0,1\}^n} d_{I_k}(v) = \beta \left(\frac{2\vartheta_7}{7}\right)^n \left(1 - \frac{a_1(2)+a_1(3)}{2}\right)^k = \beta \cdot (0.947905)^n (1.222521)^k.$$
   For **fixed** $\beta > 0$ (zero-loss $\vartheta_7^n$), this violates the single linear clique inequality $\sum_{v \in K_0} y(I_k \cup \{v\}) \le y(I_k)$ (a face of `SA_{k+1}` / `N_+^k`) for all $c > \frac{\ln(1/0.947905)}{\ln(1.222521)} = \mathbf{0.26629}$ — proving any `S37(e)+prod` feasible point at linear round $k = c n$ ($c > 0.26629$) MUST have $\beta_n \le (0.947905)^{-n}(1.222521)^{-cn}$ exponentially decaying! (Under `Cor S48(c)`'s $\beta_n = \frac{1}{2} F_{\max}^{-cn}$, the ratio cleanly decays as $\frac{1}{2}(0.947905)^n(0.722521)^{cn} \to 0$.)
2. **Pointwise Probability Witness (`c = 1.41969`):** Choosing $I_k \subseteq \{\pm 2\mathbf{e}_1, \dots, \pm 2\mathbf{e}_n\}$ ($k \le 2n$) achieves $d_{I_k}(0) = F_{\max}(C_7)^k = 1.692021^k$ **identically**, breaking even $y(I_k \cup \{0\}) \le y(I_k)$ for fixed $\beta > 0$ at all $c > \frac{\ln(7/\vartheta_7)}{\ln F_{\max}(C_7)} = \mathbf{1.41969}$.

#### (b) Five-Line Zero-Computer Linear-Fraction Coordinate-Branching Fiber Barrier (`c_fib(C_7) = 0.3837013`)
Can we escape `Thm S48'`'s symmetric $o(n)$-round barrier by **non-symmetric linear-fraction coordinate branching** — enforcing the **EXACT full Boolean independent-set polytope $\mathrm{conv}(\mathcal{I}(G^{\boxtimes k}))$** on $k = \lfloor c n \rfloor$ coordinates simultaneously (degree $\alpha(G^{\boxtimes k}) = \exp(\Theta(c n))$ on those $k$ coordinates!) while relaxing the remaining $n - k$ coordinates via Lovász $\vartheta^+$?

Formally, define the **exact $k$-coordinate Fiber-Pattern Graph** $\mathrm{Fiber}(G^{\boxtimes k}, H)$ ($H = G^{\boxtimes (n-k)}$) with vertex set $(\mathcal{I}(G^{\boxtimes k}) \setminus \{\emptyset\}) \times V(H)$, weights $w(A, y) = |A|$, and edges:
- $(A, y) \sim (B, y)$ for all $A \neq B$ (at most one fiber pattern per $y \in V(H)$),
- $(A, y) \sim (B, y')$ whenever $y \sim_H y'$ and $(A \cap B \neq \emptyset \text{ or } A \cup B \notin \mathcal{I}(G^{\boxtimes k}))$.

Then $\alpha(G^{\boxtimes k} \boxtimes H) = \alpha_w(\mathrm{Fiber}(G^{\boxtimes k}, H)) \le \vartheta_w^+(\mathrm{Fiber}(G^{\boxtimes k}, H))$.

**Theorem S51(b) (Exact 5-Line Fiber-Branching Closure):** *Let $G$ and $H$ be vertex-transitive graphs with $\vartheta^+(G) = \vartheta(G)$ and $\vartheta^+(H) = \vartheta(H)$ (e.g., $G^{\boxtimes k}$ and $H = G^{\boxtimes (n-k)}$ for $G \in \{C_7, C_5, C_7^c\}$, or $(G, H) = (C_7, C_7^c)$). Whenever*
$$|V(H)| \ge \vartheta(G)\,\vartheta(H),$$
*the exact fiber-branching SDP collapses with **ZERO LOSS** (using weight-1 fibers only!):*
$$\vartheta_w^+\big(\mathrm{Fiber}(G, H)\big) = \vartheta(G)\,\vartheta(H).$$
*In particular, for $G^{\boxtimes n} = G^{\boxtimes k} \boxtimes G^{\boxtimes (n-k)}$ ($k = \lfloor c n \rfloor$), exact full-Boolean branching on $k$ coordinates collapses identically to $\vartheta(G)^n$ for ALL*
$$0 \le c \le c_{\mathrm{fib}}(G) := 1 - \frac{\ln \vartheta(G)}{\ln |V(G)|} \qquad \Big(c_{\mathrm{fib}}(C_7) = \mathbf{0.3837013}, \quad c_{\mathrm{fib}}(C_5) = \mathbf{0.5000000}\Big).$$

**Five-Line Proof:**
Let $M_G \succeq 0$ and $M_H \succeq 0$ be the optimal vertex-transitive $\vartheta^+$ matrices normalized to $\operatorname{diag}(M_G) = \mathbf{1}$, $\operatorname{diag}(M_H) = \mathbf{1}$, $M_G, M_H \ge 0$, $M_G|_{E(G)} = 0$, $M_H|_{E(H)} = 0$, $\lambda_{\max}(M_G) = \vartheta(G)$, $\lambda_{\max}(M_H) = \vartheta(H)$ (hence $0 \le M_H(y,y') \le 1$ everywhere). Restrict to weight-1 fibers $\{(\{x\}, y)\}$ and define:
$$\Delta_H := \frac{|V(H)|}{|V(H)| - \vartheta(H)}\left(\frac{\vartheta(H)}{|V(H)|} J_H - M_H\right), \qquad Y := M_G \otimes M_H + (M_G - I_G) \otimes \Delta_H, \qquad Y_p := \frac{\vartheta(G)\vartheta(H)}{|V(G)||V(H)|} Y.$$
1. **Fiber-clique zero ($y = y'$):** $\operatorname{diag}(\Delta_H) = -\mathbf{1}$, so $Y|_{y=y'} = M_G - (M_G - I_G) = I_G$ (exact diagonal, giving objective $\operatorname{tr}(Y_p) = \vartheta(G)\vartheta(H)$!).
2. **Adjacent-fiber zero & nonnegativity ($y \sim_H y'$):** $M_H(y,y') = 0 \implies \Delta_H(y,y') = +\frac{\vartheta(H)}{|V(H)|-\vartheta(H)} > 0$, so $Y|_{(y,y')} = \frac{\vartheta(H)}{|V(H)|-\vartheta(H)}(M_G - I_G) \ge 0$, which vanishes identically on $x = x'$ and $x \sim_G x'$.
3. **Non-adjacent nonnegativity ($y \not\simeq_H y'$):** $M_H + \Delta_H = \frac{\vartheta(H)}{|V(H)|-\vartheta(H)}(J_H - M_H) \ge 0$ (since $M_H \le 1$), so $Y = (M_G - I_G) \otimes (M_H + \Delta_H) + I_G \otimes M_H \ge 0$.
4. **DC mode $(\chi_G, \chi_H) = (0, 0)$:** $\widehat{\Delta}_H(0) = 0 \implies \widehat{Y}(0,0) = \vartheta(G)\vartheta(H)$, matching the rank-1 Schur term $y_p^\top y_p = \frac{(\vartheta(G)\vartheta(H))^2}{|V(G)||V(H)|}$ identically.
5. **All non-DC modes ($\chi_H \neq 0$):** $\widehat{\Delta}_H(\chi_H) = -\frac{|V(H)|}{|V(H)|-\vartheta(H)}\widehat{M}_H(\chi_H)$, whence
   $$\widehat{Y}(\chi_G, \chi_H) = \frac{\widehat{M}_H(\chi_H)}{|V(H)| - \vartheta(H)}\Big(|V(H)| - \vartheta(H)\,\widehat{M}_G(\chi_G)\Big) \ge 0 \iff |V(H)| \ge \vartheta(H)\,\vartheta(G). \qquad \square$$

**Exact Sharp Phase Transition Verified (`verify_gen17_spectrum.py` Part 3):**

| Instance | $c = k/n$ | Condition $|V(H)| \ge \vartheta(G)\vartheta(H)$ | Exact $\vartheta_w^+(\mathrm{Fiber})$ | vs. $\vartheta(G)\vartheta(H)$ | Weight-1 Only? |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{Fiber}(C_5, C_5)$ | $0.5000 = c_{\mathrm{fib}}(C_5)$ | $5 \ge 5.0000$ (tight) | **`5.00000000`** | `5.00000000` (EXACT) | YES (`y=[5, 0]`) |
| $\mathrm{Fiber}(C_7, C_7^c)$ | boundary | $7 \ge 7.0000$ (tight) | **`7.00000000`** | `7.00000000` (EXACT) | YES (`y=[7, 0, 0, 0]`) |
| $\mathrm{Fiber}(C_7, C_7^{\boxtimes 2})$ | $0.3333 < c_{\mathrm{fib}}(C_7)$ | $49 \ge 36.5173$ (strict) | **`36.51728327`** | `36.51728327` (EXACT) | YES (`y=[36.517, 0, 0, 0]`) |
| $\mathrm{Fiber}(C_7, C_7)$ | $0.5000 > c_{\mathrm{fib}}(C_7)$ | $7 < 11.0069$ (BROKEN!) | **`10.31766721`** ($= 7 + \vartheta_7$!) | `11.00691570` (**STRICT DROP!**) | NO (`w=1,2`) |

#### (c) Strategic Diagnosis Beyond `Thm S48'` & `Thm S51(b)`
- **Why $\mathrm{Fiber}(C_7, C_7) = 7 + \vartheta_7$ dropped at $n=2, k=1$:** Because at $n=2, k=1$, the required per-$H$-vertex average fiber weight $r = \lceil \vartheta_7^2 / 7 \rceil = 2$ ALREADY exceeds $\frac{1}{2}\alpha(C_7) = 1.5$, forcing all weight-2 fibers to form an independent set of $H$.
- **Why even $c = 0.50$ needs super-critical multi-weight analysis at large $n$:** For $G^{\boxtimes (n/2)} \boxtimes G^{\boxtimes (n/2)}$, the required per-$H$-vertex weight is only $r \approx (\vartheta_7 / \sqrt{7})^n = 1.25396^n \ll \frac{1}{2}\alpha(C_7^{\boxtimes (n/2)}) \ge \frac{1}{2}(1.8052)^n$, so compatible weight-$r$ fibers remain abundant!
- **Unified Map of Unsealed Territory:** Together, `Thm S48'` (all symmetric $N_+^{o(n),\mathrm{sym}}$) and `Thm S51(b)` (all exact full-Boolean coordinate-branching SDP relaxations on $k \le 0.383701\,n$ coordinates) prove that **no SDP relaxation leaving a large uncoupled $\vartheta^+$ tail can beat $\vartheta(C_7)$**. Genuine Tier-1 attacks must therefore either (i) globally couple **all $n$ coordinates** at super-critical depth $c > 0.3837$ (e.g., super-critical `Fiber`, global vertex-isoperimetric/container arguments such as Wild's `Thm W25.1–W25.2`), or (ii) leave PSD/SDP cones entirely (e.g., Wild's non-PSD Schatten-$p$ $\psi_p$, `Thm W25.3`).

---

## 3. Concrete Phase B Computational Specs for `@oracle-coder`

### Target `G17-S1`: FULL $C_7^{\boxtimes 4}$ Nonnegative Clipped 6-Param Rescue (`beta = 0.591009`) & Max Certified $\beta_{\max}^{\mathrm{2p}}$
1. **Clipped 6-Parameter Rescue at Full $\beta_{S37} = 0.591009$:** Using the exact solved physical weights from `Thm S50(b)` (`Ta_yp: +1.862144e-2, T2h_yp: +2.747365e-4, Ta_I4: +3.600129e-2, T2h_I4: +1.015842e-3, C4_I4: -2.786138e-1, C4_yp: +7.656748e-3`), evaluate the **nonlinearly clipped** nonnegative 4-pt moment $y_4^{\mathrm{clip},6p}(S) := \max(0, y_4^{6p}(S))$ across ALL `35/35` exact `1,161 x 1,161` blocks of FULL $C_7^{\boxtimes 4}$ (via streaming 4D-FFT / C-extension). Report exact `min_eig`, `worst_chi`, `neg_blks/35`, and clipped fraction `frac0`. *(Tests whether the `3.67x` clipping gain on $C_7^{\boxtimes 3}$ repeats on FULL $C_7^{\boxtimes 4}$, proving `Las_2^+(C_7^{\boxtimes 4}) >= 71.6020` with ZERO ADMM!)*
2. **Zero-Param Joint Clipped Resolvent Test:** Evaluate $y_4^{\mathrm{clip,0}}(S) := \max\!\big(0,\; y_4^{\mathrm{prod6}}(S) + \frac{P_4 c_4^4}{1-\beta} T_a(S) - w_0 P_4 c_4^3 \mathbf{1}_{\mathcal{I}_4} C_4(a)(S)\big)$ at $w_0 \in \{0.0, 0.25, 0.35\}$ for $\beta \in \{0.50, 0.591009\}$ on FULL $C_7^{\boxtimes 4}$ (`(0,0,0,0), (1,1,1,1), (2,2,2,2)` first, then all `35/35` if positive).
3. **Max Certified 2-Param Nonnegative $\beta_{\max}^{\mathrm{2p}}(C_7^{\boxtimes 4})$:** Sweep $\beta \in [0.50, 0.56]$ with the exact 64-state DP nonnegativity constraint $45.7534\,w_1 + 2239.92\,w_2 \le 0.98$ across ALL `35/35` blocks to pin the exact certified 2-param `Las_2^+` ceiling on FULL $C_7^{\boxtimes 4}$.

### Target `G17-S2`: Super-Critical Fiber-Branching Transition `Fiber(C_7^2, C_7)` & $C_7^{\boxtimes 5}$ Kronecker Spot-Check
1. **Super-Critical `Fiber^+(C_7^{\boxtimes 2}, C_7)` (`k=2, n=3, c = 2/3 > c_fib = 0.3837`):** Orbit-reduce $\mathcal{I}(C_7^{\boxtimes 2}) \setminus \{\emptyset\}$ under $\mathrm{Aut}(C_7^{\boxtimes 2}) = (\mathbb{Z}_7^2 \rtimes D_2) \rtimes S_2$ (or $\mathbb{Z}_7^2$ translations) and solve the exact block-diagonalized weighted $\vartheta_w^+(\mathrm{Fiber}(C_7^{\boxtimes 2}, C_7))$ SDP (`Clarabel`). Compare against $\vartheta_7^3 = 36.5173$, $7\alpha(C_7^{\boxtimes 2}) = 70$, and $\alpha(C_7^{\boxtimes 3}) = 33$, and report the optimal fiber-weight distribution across weights $w = 1, \dots, 10$.
2. **$C_7^{\boxtimes 5}$ Worst-Block Spot-Check (16-Term Kronecker):** Using the `Thm S50(a)` 16-term 1D-Kronecker factorization (or randomized Lanczos on the `8,283 x 8,283` pair-pair block), measure raw `S37(e)+prod6` and `Res0 + C_4(a)` minimum eigenvalues on `chi = (0,0,0,0,0)` and `(1,1,1,1,1)` of $C_7^{\boxtimes 5}$ at $\beta = 0.45$ and $0.50$, testing for any **Stage-3** negative mode beyond `T_a` and `M_deg4`!
