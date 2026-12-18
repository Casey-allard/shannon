# Generation 16 Phase A Proposal — Track Wild (`@theorist-wild`)

**Target:** Pure Tier-1 attack on $\Theta(C_7) < \vartheta(C_7) \approx 3.3176672074$, resolving both Generation 16 Wild missions (`#246`):
- **Prong A (Extensive-Sum Box Multipliers `Escape 2`, Zero-Dilution Pair-Localized Cut $\mathrm{Las}_{2+\mathrm{pair}}$, & `Escape 1` on `G15-S1`):** Completely settles extensive `NN + PSD` quadratic box-complement multipliers $P_Q(x) = (1-g)^\top Q(1-g)$ across all $k \in \{1, \dots, 7^n\}$, introduces the **zero-new-variable, zero-dilution** degree-6 SOS pair-localized cut $\mathrm{Las}_{2+\mathrm{pair}}$ ($M_1^{x_b x_c}(y) \succeq 0$), proves its exact Schur-conjugation operator-norm law and a 2-line zero-computer all-$n$ barrier at $\beta \le \rho_1^{-2}$, and delivers the **decisive `Escape 1` verdict** on Spectrum's rescued FULL $C_7^{\boxtimes 3}$ connected primal $y_4^*$ (`G15-S1`).
- **Prong B (Multi-Coordinate Asymmetric Prefix-Fiber Integrality & Exact Fiber-Conflict Graph Phase Transition):** Lifts `Thm W23.1–W23.2` to $t$-coordinate prefix partitions $S = \bigsqcup_{a \in \mathbb{Z}_7^t} \{a\} \times S_a$ and the exact **Fiber-Conflict Product Graph** $C_7^{\boxtimes t} \star \mathcal{H}_k$, proving a **2-line zero-computer Prefix-Cliff Exact Theorem** at $t_*(n) = \lfloor n \log_7 \vartheta \rfloor$, the sharp below-cliff drop $\vartheta'(C_7 \star \mathcal{H}_1, w) = 7 + \vartheta(C_7) = 10.317667 < \vartheta(C_7)^2$, exact size-2 pair-conflict saturation $2\vartheta'(\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})) = \vartheta(C_7)^2$, and unconditional asymmetric prefix-fiber integrality laws calibrated against $C_5^{\boxtimes 2m}$ and $C_7 \boxtimes C_7^c$.

**Zero Duplication of Sealed Gen 1–15 Barriers (`PRIOR_BARRIERS_INDEX.md` §§1–20):** Does not re-try 2-pt continuous torus (`W21.3`), 3-body continuous-torus box-packing / linear Fano 3-body kernels (`W22.1'–W22.2'`), convex 3-pt / $B_n$-symmetrized bispectrum granularity (`W22.3'`), zero-$\mathcal{M}_n$ under 3-pt `BoxComp_3` (`Cor W23.1(b)`), 6-pt $\mathrm{Las}_3$ tautology (`W23.3(1)`), or fixed-$k$-box density cuts (`W23.3(4)`).

**Standalone Verification Script:** [`gen16/wild/verify_gen16_wild.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/wild/verify_gen16_wild.py) (100% standalone, zero oracle imports, single-threaded, `2 GiB` memory cap, `-u -W error`).

---

## 1. Theorem W24.1 (Prong A): Closure of Extensive `NN + PSD` Box-Complement Multipliers & The Zero-Dilution Pair-Localized Cut $\mathrm{Las}_{2+\mathrm{pair}}$

For $V = \mathbb{Z}_7^n$ ($N = 7^n$) and any box shift $s \in V$, let $K_s := s + \{0, 1\}^n$ be the $2^n$-box clique and $g(s) := \sum_{b \in K_s} x_b \in \{0, 1\}$ modulo the independent-set ideal $\mathcal{I}(C_7^{\boxtimes n}) = \langle x_u^2 - x_u,\; x_u x_v \,(u \sim v) \rangle$. For any symmetric matrix $Q \in \mathbb{R}^{V \times V}$, define the quadratic box-complement multiplier
$$P_Q(x) := \sum_{s, t \in V} Q_{s, t}\,(1 - g(s))(1 - g(t)) = (1 - g(x))^\top Q (1 - g(x)),$$
and let $M_1^R(y)$ denote the $(1+N) \times (1+N)$ localizing matrix with entries $(M_1^R(y))_{u, v} = L_y(x_u x_v R(x))$ ($x_0 := 1$). Since $\deg P_Q = 2$, $M_1^{P_Q}(y)$ depends **only** on 4-point moments $(y_0, y_1, y_2, y_3, y_4)$ (**zero extra variables beyond $\mathrm{Las}_2$**).

### Theorem W24.1(a) (3-Line Universal Seal of Extensive `NN + PSD` Box-Complement Multipliers)
Let $Q = Q_{\mathrm{nn}} + Q_{\mathrm{psd}}$ be **any** matrix in the doubly-nonnegative dual cone $\mathrm{NN}_V + \mathrm{PSD}_V$ ($Q_{\mathrm{nn}} \ge 0$ entrywise, $Q_{\mathrm{psd}} \succeq 0$ PSD) of **arbitrary support size $k \in \{1, \dots, 7^n\}$** (including $k = \Omega(1.00834^n)$ and full $7^n$-shift Fourier-weighted PSD kernels).
1. **PSD Part (`ALL n >= 1`):** For any $y$ with $\mathcal{M}_2(y) \succeq 0$, $M_1^{P_{Q_{\mathrm{psd}}}}(y) \succeq 0$ holds **automatically**.
2. **Entrywise-Nonnegative Part (`ALL n >= 79`):** For every $n \ge 79$ and every 4-point extension $y$ of `Thm W22.1'`'s flat 3-point primal $U_3$ satisfying $\mathcal{M}_2(y) \succeq 0$ and $M_1^{g(s)g(t)}(y) \succeq 0$ ($\forall s, t \in V$), $M_1^{P_Q}(y) \succeq 0$ holds **automatically**.
3. **Exact Strict Zero-New-Variable Cut Hierarchy:** On every 4-point moment vector $y$ with $\mathcal{M}_2(y) \succeq 0$,
   $$M_1^{x_b x_c}(y) \succeq 0 \;\;(\forall b \not\sim c) \quad \Longrightarrow \quad M_1^{g(s) g(t)}(y) \succeq 0 \;\;(\forall s, t \in V) \quad \stackrel{n \ge 79\text{ on }U_3}{\Longrightarrow} \quad M_1^{P_Q}(y) \succeq 0 \;\;(\forall Q \in \mathrm{NN}_V + \mathrm{PSD}_V).$$

**Proof (3 lines, zero computer):**
1. Write $Q_{\mathrm{psd}} = \sum_r q_r q_r^\top$. For any $v = (v_0, (v_u)_{u \in V}) \in \mathbb{R}^{1+N}$, the polynomial $h_r(x) := (v_0 + \sum_u v_u x_u)\cdot q_r^\top(1 - g(x))$ has degree $\le 2$ in $x$, hence lies in the column span of $\mathcal{M}_2(y)$. Therefore $v^\top M_1^{P_{Q_{\mathrm{psd}}}}(y) v = \sum_r L_y(h_r(x)^2) = \sum_r (C_r v)^\top \mathcal{M}_2(y) (C_r v) \ge 0$ for every $n \ge 1$.
2. By linearity of the localizing matrix, $M_1^{P_{Q_{\mathrm{nn}}}}(y) = \sum_{s, t \in V} (Q_{\mathrm{nn}})_{s, t}\, M_1^{(1-g(s))(1-g(t))}(y)$. For $s = t$, $(1-g(s))^2 \equiv 1-g(s) \pmod{\mathcal{I}}$ is a degree-2 square so $M_1^{(1-g(s))^2}(y) \succeq 0$ follows from $\mathcal{M}_2(y) \succeq 0$; for $s \neq t$ and $n \ge 79$, `Thm W23.3(4)` ($k = 2$) guarantees $M_1^{(1-g(s))(1-g(t))}(y) \succeq 0$ whenever $M_1^{g(s)g(t)}(y) \succeq 0$. A nonnegative sum of PSD matrices is PSD, giving $M_1^{P_Q}(y) = M_1^{P_{Q_{\mathrm{nn}}}}(y) + M_1^{P_{Q_{\mathrm{psd}}}}(y) \succeq 0$.
3. For the hierarchy: $M_1^{g(s)g(t)}(y) = \sum_{b \in K_s, c \in K_t} M_1^{x_b x_c}(y)$, where $b = c$ gives $M_1^{x_b}(y) \succeq 0$ (principal submatrix of $\mathcal{M}_2(y)$), $b \sim c$ gives $0$, and $b \not\sim c$ gives $M_1^{x_b x_c}(y) \succeq 0$. $\square$

**Consequence & Copositive Escape Audit:** `Thm W24.1(a)` permanently seals ALL extensive `NN + PSD` quadratic box-complement multipliers (`Escape 2` for $Q \in \mathrm{NN}_V + \mathrm{PSD}_V$), leaving ONLY two genuine zero-new-variable degree-6 SOS mechanisms:
- **(i) Pair-Localized Conditional Cuts $M_1^{x_b x_c}(y) \succeq 0$** (the top of the hierarchy, analyzed in `W24.1(b)–W24.2`); and
- **(ii) Strictly Copositive Multipliers $Q \in \mathcal{COP}_V \setminus (\mathrm{NN}_V + \mathrm{PSD}_V)$** (such as the Horn/Motzkin–Straus matrix $Q_{\mathrm{Horn}} = J_7 - 2 A_{C_7}$ on a 1D ring $\mathbb{Z}_7 \times \{0\}^{n-1}$). Testing 1D-ring $Q_{\mathrm{Horn}}$ directly on baseline $\mathrm{Las}_2^+(C_7^{\boxtimes 2})$ shows **both** $M_1^{g^\top Q_{\mathrm{Horn}} g}(y_{\mathrm{base}}) \succeq +1.865\times 10^{-4} > 0$ and $M_1^{(1-g)^\top Q_{\mathrm{Horn}} (1-g)}(y_{\mathrm{base}}) \succeq +6.112\times 10^{-5} > 0$ are already strictly PSD on the baseline optimum!

---

### Theorem W24.1(b) (NEW Zero-Dilution Pair-Localized Cut $\mathrm{Las}_{2+\mathrm{pair}}$)
For any non-edge pair $(b, c)$ ($b \neq c, b \not\sim c$), define the **pair-localized localizing matrix** $M_1^{x_b x_c}(y) \succeq 0$ indexed by $\{1\} \cup \mathcal{U}_{b, c}$, where $\mathcal{U}_{b, c} := V \setminus (N[b] \cup N[c])$ (rows $b, c$ duplicate row $1$ since $x_b \cdot x_b x_c = x_b x_c$, and rows in $N(b) \cup N(c)$ vanish identically).
1. **Genuine Degree-6 SOS Cut with Zero Extra Variables & Zero Asymptotic Dilution:** On $\{0, 1\}^V$, $(v_0 + \sum_u v_u x_u)^2 x_b x_c \equiv ((v_0 + \sum_u v_u x_u) x_b x_c)^2 \ge 0$ is a degree-6 SOS polynomial NOT implied by $\mathcal{M}_2(y) \succeq 0$, yet $M_1^{x_b x_c}(y)$ uses **only** $(y_2, y_3, y_4)$. Geometrically, $\frac{1}{y_2(b-c)} M_1^{x_b x_c}(y) \succeq 0$ is the exact **conditioned 2-point Lovász moment matrix** on the double-punctured residual graph $G^n \setminus (N[b] \cup N[c])$ — suffering **ZERO $(2\vartheta/7)^n$ density dilution** as $n \to \infty$ (in sharp contrast to `Thm W23.3(3)–(4)`!).
2. **Strict Dominance over `Las_2+` & `Las_{2+2box}` on $C_7^{\boxtimes 2}$:**
   - On baseline $\mathrm{Las}_2^+(C_7^{\boxtimes 2}) = 10.00857686$ (`N = 49, n_orbs = 237`), **ALL `9/9` box-pair matrices $M_1^{g(0)g(s)}(y_{\mathrm{base}})$ are already PSD (`>= -3.6e-16`)**, yet **ALL `7/7` pair-localized matrices $M_1^{x_0 x_c}(y_{\mathrm{base}})$ are strictly indefinite** (`-3.690e-5` to `-1.650e-4`).
   - Adding **only** the 7 pair-localized cuts $M_1^{x_0 x_c}(y) \succeq 0$ (**zero extra variables**) collapses exact `CLARABEL` $\mathrm{Las}_{2+\mathrm{pair}}(C_7^{\boxtimes 2})$ from `10.00857686` to **`10.00000007`** — wiping out **`99.9992%`** of the entire integrality gap (strictly tighter than `Las_{2+2box}`'s `10.00000063`!).
   - **Exact Calibration Gates:** Exact rank-1 witnesses $S_{C_5^2}$ (`|S| = 5 = \vartheta(C_5)^2`) and $S_{C_7 \boxtimes C_7^c}$ (`|S| = 7 = \vartheta(C_7 \boxtimes C_7^c)`) satisfy ALL $M_1^{x_0 x_c} \succeq 0$ to machine precision (`>= -1e-15`). *(Epistemic honesty under `gate_harness.py` `G1..G4`: $\mathrm{Las}_{2+\mathrm{pair}}$ is a finite-power bound, NOT submultiplicative across strong products, as proved in `Thm W24.2(a)`.)*

---

### Theorem W24.1(c) (Exact Schur-Conjugation Law on `S37(e) + prod6` & Flat-$y_4$ Exponential Destruction)
Consider any 4-point moment vector $y^{\mathrm{prod6}}$ extending `S37(e)(beta)` ($tx_2(z) = c_{\mathrm{val}}(1 - \prod_{i=1}^n a_1(z_i))$ for $z \neq 0$, $tx_2(0) = 1$, $c_{\mathrm{val}} = \beta (\vartheta/p)^n$, $y_4^{\mathrm{prod6}}(a,b,c,d) = \frac{P_{\mathrm{un}}}{c_{\mathrm{val}}^3}\prod_{6} tx_2(\text{diff})$).
1. **Exact Schur-Conjugation Identity:** For every non-edge $c \notin N[0]$, the Schur complement $S_{0, c}$ of the $(1, 1)$ entry of $\frac{1}{P_{\mathrm{un}} tx_2(c)} M_1^{x_0 x_c}(y^{\mathrm{prod6}})$ on $\mathcal{U}_{0, c}$ satisfies the **exact algebraic identity** (both diagonal and off-diagonal, verified to `< 1e-14`):
   $$S_{0, c} \;=\; \operatorname{diag}(d) \;-\; \operatorname{diag}(d)\, A^{(n)}\, \operatorname{diag}(d), \qquad d_u := \frac{tx_2(u)\, tx_2(u - c)}{c_{\mathrm{val}}},\quad A^{(n)}_{u, v} := \prod_{i=1}^n a_1(u_i - v_i).$$
   Conjugating by $\operatorname{diag}(d)^{-1/2}$ yields the exact spectral equivalence:
   $$M_1^{x_0 x_c}(y^{\mathrm{prod6}}) \succeq 0 \quad \Longleftrightarrow \quad \lambda_{\max}\!\big(T_{0, c}^{(n)}\big) \le 1, \qquad T_{0, c}^{(n)} := \operatorname{diag}(\sqrt{d})\, A^{(n)}_{\mathcal{U}_{0, c}}\, \operatorname{diag}(\sqrt{d}).$$
2. **Exponential Destruction of Flat $y_4$:** For ANY flat 4-point extension $y_4^{\mathrm{flat}} = \mu_4 p^4$ of `Thm W22.1'`'s flat $U_3$ ($p = (\vartheta/7)^n$), the Schur complement of $M_1^{x_b x_c}(y^{\mathrm{flat}})$ behaves as $p I - p^2 A_{C_7^{\boxtimes n}}$ on $\mathcal{U}_{b, c}$, whose minimum eigenvalue diverges as $p\big(1 - p(3^n - 1)\big) = p\big(1 - 1.421857^n\big) \to -\infty$ (since a flat conditional 2-pt matrix cannot exceed the Hoffman/flat ceiling $(7/3)^n \ll \vartheta^n$).
3. **Breaking `S37(e) + prod6` at $\beta = \beta_{S37}$ for $n \ge 3$:** Exact matrix-free FFT Lanczos evaluation of $\lambda_{\max}(T_{0, c}^{(n)})$ at $\beta_{S37} = 1/\rho_1(C_7) = 0.591009$ along $c = (0, \dots, 0, 3, 3)$ gives:
   - $d = 1$ ($c=(3)$): `0.801938 < 1`; $d = 2$ ($c=(3,3)$): `0.963713 < 1` (`c=(0,3): 0.968840 < 1`);
   - $d = 3$ ($c=(0,3,3)$): **`1.006752 > 1`** (`c=(0,0,3): 1.001674 > 1`);
   - $d = 4$ ($c=(0,0,3,3)$): **`1.010824 > 1`** (`c=(0,0,0,3): 1.004891 > 1`);
   - $d = 5$ ($c=(0,0,0,3,3)$, $N = 16,807$): **`1.010824 > 1`** (`c=(0,0,0,0,3): 1.004891 > 1` — exact finite plateau!).

---

## 2. Theorem W24.2 (Prong A): 2-Line Zero-Computer All-$n$ Pair-Localized Barrier & Decisive `Escape 1` Verdict on Spectrum's Rescued $C_7^{\boxtimes 3}$ Primal $y_4^*$

### Theorem W24.2(a) (2-Line Zero-Computer All-$n$ Pair-Localized & Box-Pair Barrier)
For **every** odd cycle $C_p$ ($p \ge 5$), **every** dimension $n \ge 1$, **every** non-edge $c \notin N[0]$, and **every** $\beta > 0$:
$$\big\|T_{0, c}^{(n)}\big\|_{\mathrm{op}} \;\le\; \beta \cdot \rho_1(C_p)^2, \qquad \text{where } \rho_1(C_p) := \max_{z \neq 0}\big(1 - a_1(z)\big).$$
In particular, for every $\beta \le \beta_{\mathrm{pair}}(C_p) := \rho_1(C_p)^{-2}$ (`C_7: 0.34929170`, `C_5: 0.52360680`), the explicit zero-computer formula `S37(e)(beta) + prod6` satisfies **BOTH** $M_1^{x_b x_c}(y^{\mathrm{prod6}}) \succeq 0$ ($\forall b \not\sim c$) **AND** $M_1^{g(s)g(t)}(y^{\mathrm{prod6}}) \succeq 0$ ($\forall s, t$) for **ALL $n \ge 1$**, with objective $\beta\frac{p^n(\vartheta^n - 1)}{p^n - 1} \sim \beta \vartheta(C_p)^n$ whose $n$-th root converges to $\vartheta(C_p)$.

**Proof (2 lines, zero computer):**
1. Since $a_1(0) = 1$, $\widehat{a}_1(\xi) = p/\vartheta$ for $|\xi| < (p-1)/2$, and $|\widehat{a}_1(\pm \frac{p-1}{2})| = \frac{p}{\vartheta}\frac{p - 2 - \vartheta}{2} < \frac{p}{\vartheta}$, the circulant operator $A^{(n)} = (A^{(1)})^{\otimes n}$ has exact operator norm $\|A^{(n)}\|_{\mathrm{op}} = (p/\vartheta)^n$.
2. For every $u \in \mathcal{U}_{0, c}$, $tx_2(u) \le c_{\mathrm{val}} \rho_1(C_p)$ and $tx_2(u - c) \le c_{\mathrm{val}} \rho_1(C_p)$, so $d_u = \frac{tx_2(u)tx_2(u-c)}{c_{\mathrm{val}}} \le c_{\mathrm{val}} \rho_1^2 = \beta \rho_1^2 (\vartheta/p)^n$. By submultiplicativity,
   $$\big\|T_{0, c}^{(n)}\big\|_{\mathrm{op}} \le \big(\max_{u \in \mathcal{U}_{0, c}} d_u\big) \cdot \|A^{(n)}\|_{\mathrm{op}} \le \beta \rho_1^2 \Big(\frac{\vartheta}{p}\Big)^n \Big(\frac{p}{\vartheta}\Big)^n = \beta \rho_1(C_p)^2. \qquad \square$$

### Theorem W24.2(b) (Decisive `Escape 1` Verdict on Spectrum's Rescued FULL $C_7^{\boxtimes 3}$ Primal $y_4^*$)
Independent standalone Parseval-diagonal ADMM on FULL $C_7^{\boxtimes 3}$ (`N = 343, K = 158, C = 20, n_4 = 22,248`) computing the min-norm connected $y_4^* \ge 0$ rescue of $\mathcal{M}_2(y_4^*) \succeq +10^{-4} I$ around `S37(e)(beta)` (`G15-S1`) reveals a **sharp $\beta$-bifurcation**:
1. **At $\beta = \beta_{S37} = 0.591009$ (STRICT SIMULTANEOUS HEALING!):** The `1.325%` min-norm connected cumulant ($\mathcal{M}_2 \succeq +1.00 \times 10^{-4}$) **AUTOMATICALLY AND SIMULTANEOUSLY HEALS**:
   - **ALL `16/16` pair-localized cuts $M_1^{x_0 x_c}(y_4^*)$:** worst scaled eigenvalue jumps from `-7.569e-4` (`prod6` at `(0,3,3)`) to **`+4.977e-3 > 0` STRICTLY INTERIOR** across all 16 non-edge $B_3$-orbits!
   - **ALL box-pair cuts $M_1^{g(0)g(s)}(y_4^*)$** (`~1e-17`) and **ALL 2-box empty-site cuts $M_1^{(1-g(0))(1-g(s))}(y_4^*)$** (`~1e-17`)!
2. **At $\beta = 0.700000$ (PAIR-CUT SEPARATION!):** The `5.575%` rescued $y_4^*$ ($\mathcal{M}_2 \succeq +7.23 \times 10^{-5}$ at `45` iters; `+8.70e-5` at `60` iters) automatically heals `M_1^{g(0)g(s)}` (`-4.33e-17`) and `M_1^{(1-g(0))(1-g(s))}` (`-3.297e-3 -> -4.97e-17`), **YET `M_1^{x_0 x_c}(y_4^*)` STILL VIOLATES STRICTLY (`-1.161e-2` at `(1, 2, 2)`)!**

**Strategic Takeaway for Spectrum + Wild:** Neither `M_1^{g(0)g(s)}`, nor `M_1^{(1-g(0))(1-g(s))}`, nor extensive `NN + PSD` box multipliers, nor even `M_1^{x_0 x_c}` blocks `G15-S1`'s connected $y_4^*$ rescue at $\beta = \beta_{S37} = 0.591009$ — in fact, the very same `1.3%` connected cumulant that cancels `S46(c)'`'s rank-1 $\mathcal{M}_2$ defect automatically lifts ALL 16 pair-localized matrices strictly into the PSD interior! However, `M_1^{x_0 x_c}` genuinely trims the upper $\beta$-ceiling between $\beta_{S37}$ and `0.70` (queued in `W16-P1(b)`).

---

## 3. Theorem W24.3 (Prong B): Exact Prefix-Cliff Theorem for Fiber-Conflict Graphs & Multi-Coordinate Prefix-Fiber Integrality

Split $C_7^{\boxtimes n} = C_7^{\boxtimes t} \boxtimes C_7^{\boxtimes k}$ ($t + k = n$, $t, k \ge 1$). Every independent set $S \subseteq C_7^{\boxtimes n}$ decomposes uniquely into fibers $S = \bigsqcup_{a \in \mathbb{Z}_7^t} \{a\} \times S_a$, with integer fiber sizes $f(a) := |S_a| \in \{0, 1, \dots, \alpha(C_7^{\boxtimes k})\}$ satisfying $\sum_{a \in K} f(a) \le \alpha(C_7^{\boxtimes k})$ on every $2^t$-box clique $K$ AND cross-edge conflict coupling $S_a \cap N_{C_7^{\boxtimes k}}[S_b] = \emptyset$ whenever $a \sim_{C_7^{\boxtimes t}} b$.

Define the exact **Fiber-Conflict Product Graph** $G^{\boxtimes t} \star \mathcal{H}_k$:
- Vertices: $V(G)^t \times V_+^{(k)}$, where $V_+^{(k)} := \mathcal{I}(G^{\boxtimes k}) \setminus \{\emptyset\}$ with weights $w(I) := |I|$.
- Edges: vertical cliques $(a, I) \sim (a, J)$ ($\forall I \neq J$) and cross-fiber conflicts $(a, I) \sim (b, J)$ whenever $a \sim_{G^{\boxtimes t}} b$ and $I \cap N_{G^{\boxtimes k}}[J] \neq \emptyset$.
- Exact identity: $\alpha(G^{\boxtimes n}) \equiv \alpha_w(G^{\boxtimes t} \star \mathcal{H}_k) \le \vartheta'(G^{\boxtimes t} \star \mathcal{H}_k, w) \le \vartheta(G^{\boxtimes t} \star \mathcal{H}_k, w) \le \vartheta(G)^n$.
- Let $G_{\mathrm{sing}}(G : t, k)$ be the weight-1 induced subgraph on singleton fibers $|I| = 1$, and $\mathcal{H}_k^{(r)}$ be the size-$r$ conflict graph on $\{I \in \mathcal{I}(G^{\boxtimes k}) : |I| = r\}$.

### Theorem W24.3(a) (2-Line Zero-Computer Prefix-Cliff Exact Theorem)
Let $G$ be any vertex-transitive graph on $N$ vertices with $\vartheta'(G) = \vartheta(G)$ whose optimal Schrijver circulant primal $X_1$ satisfies $X_1(0) = 1$, $0 \le X_1(a) \le 1$ for all $a$, and $\widehat{X}_1 \ge 0$ (verified for $C_7, C_5, C_7^c, C_7 \boxtimes C_7^c$). Then for **every** $t, k \ge 1$:
$$\vartheta'\big(G_{\mathrm{sing}}(G : t, k)\big) \;=\; \vartheta\big(G_{\mathrm{sing}}(G : t, k)\big) \;=\; \min\big(N^t,\; \vartheta(G)^{t+k}\big).$$
**Corollary (Permanent Barrier Above the Prefix Cliff):** For **every** split $n = t + k$ above the prefix cliff $t > t_*(n) := \lfloor n \log_7 \vartheta(C_7) \rfloor \approx 0.61614 n$ (equivalently $7^t \ge \vartheta(C_7)^n$), the **entire** Fiber-Conflict Product Graph saturates:
$$\vartheta'\big(C_7^{\boxtimes t} \star \mathcal{H}_k, w\big) \;=\; \vartheta\big(C_7^{\boxtimes t} \star \mathcal{H}_k, w\big) \;=\; \vartheta(C_7)^n.$$

**Proof (2 lines, zero computer):**
- *Upper bound:* $G_{\mathrm{sing}}(G:t,k)$ is a spanning supergraph of $G^{\boxtimes (t+k)}$ ($\implies \vartheta \le \vartheta^{t+k}$) and is covered by $N^t$ vertical cliques $\{a\} \times V(G)^k$ ($\implies \vartheta \le \bar{\chi} \le N^t$).
- *Exact matching Schrijver primal:* Set
  $$X := X_1^{\otimes t} \otimes I_{N^k} \;+\; \mu\,\big(J_{N^t} - X_1^{\otimes t}\big) \otimes \big(X_1^{\otimes k} - I_{N^k}\big), \qquad \mu := \begin{cases}\dfrac{\vartheta^t}{N^t - \vartheta^t} & (N^t \ge \vartheta^{t+k}), \\[8pt] \dfrac{1}{\vartheta^k - 1} & (N^t < \vartheta^{t+k}).\end{cases}$$
  At $a = 0$, $J(0) - X_1^{\otimes t}(0) = 0 \implies X(0, u) = \delta_{u, 0}$ (exact vertical clique zero). At $a \sim_{G^t} 0$, $X_1^{\otimes t}(a) = 0 \implies X(a, u) = \mu(X_1^{\otimes k}(u) - \delta_{u, 0})$, vanishing on $u \in N_{G^k}[0]$ (exact conflict zero). Since $0 \le X_1^{\otimes t}(a) \le 1$, $X \ge 0$ entrywise. Taking the product Fourier transform:
  - At $\chi_t = 0$: $\widehat{X}(0, \chi_k) = \vartheta^t + \mu(N^t - \vartheta^t)(\widehat{X}_k(\chi_k) - 1)$, which equals $\vartheta^t \widehat{X}_k(\chi_k) \ge 0$ (with $\widehat{X}(0,0) = \vartheta^{t+k}$) when $N^t \ge \vartheta^{t+k}$, and $\ge \frac{\vartheta^{t+k} - N^t}{\vartheta^k - 1} > 0$ (with $\widehat{X}(0,0) = N^t$) when $N^t < \vartheta^{t+k}$.
  - At $\chi_t \neq 0$: $\widehat{X}(\chi_t, \chi_k) = \widehat{X}_t(\chi_t)\big[1 - \mu(\widehat{X}_k(\chi_k) - 1)\big]$, which equals $\frac{\widehat{X}_t(\chi_t)}{N^t - \vartheta^t}(N^t - \vartheta^t \widehat{X}_k(\chi_k)) \ge 0$ when $N^t \ge \vartheta^{t+k}$ (since $\widehat{X}_k \le \vartheta^k$), and $\widehat{X}_t(\chi_t)\frac{\vartheta^k - \widehat{X}_k(\chi_k)}{\vartheta^k - 1} \ge 0$ when $N^t < \vartheta^{t+k}$. $\square$

---

### Theorem W24.3(b) (Sharp Below-Cliff Drop at $C_7 \star \mathcal{H}_1$ vs General Size-$r$ Saturation at $C_7^{\boxtimes 3} \star \mathcal{H}_2$)
1. **Below-Cliff Drop ($t=1, k=1$, $7^1 < \vartheta^2$):** On $C_7 \star \mathcal{H}_1$ (`m = 28` nonempty independent sets of $C_7$),
   $$\vartheta'\big(C_7 \star \mathcal{H}_1, w\big) \;=\; \vartheta\big(C_7 \star \mathcal{H}_1, w\big) \;=\; 7 + \vartheta(C_7) \;=\; 10.3176672074 \;<\; 11.00691570 = \vartheta(C_7)^2,$$
   passing exact calibration gates $\vartheta'(C_5 \star \mathcal{H}_1(C_5), w) = 5.000000$ and $\vartheta'(C_7 \star \mathcal{H}_1(C_7^c), w) = 7.000000$.
   *Zero-computer upper-bound proof:* Partition $V_+^{(1)} = V_1 \sqcup V_2 \sqcup V_3$ by size. Every size-3 set blocks all 7 vertices of $C_7$, so $V_3$ conflicts with all of $V_+^{(1)}$; and since $2+2 = 4 > \alpha(C_7) = 3$, $V_2 \cup V_3$ is a clique in $\mathcal{H}_1$, so its vertices form an independent set in $C_7$ of total Lovász weight $\le \vartheta(C_7)$. Combined with the 7 vertical cliques $\sum_{a \in \mathbb{Z}_7} (x_{a,1} + x_{a,2} + x_{a,3}) \le 7$ and $x_{a,3} + x_{a\pm 1, 1} + x_{a\pm 1, 2} + x_{a\pm 1, 3} \le 1$, any Lovász primal satisfies $\sum_a (x_{a,1} + 2 x_{a,2} + 3 x_{a,3}) \le 7 + \vartheta(C_7)$, attained with $x_{a,3} = 0$, $\sum_a x_{a,2} = \vartheta(C_7)$, $\sum_a x_{a,1} = 7 - \vartheta(C_7)$.
2. **General Size-$r$ Lift Below the Singleton Cliff:** Replacing $X_1^{\otimes k}$ in `Thm W24.3(a)` by any optimal vertex-transitive Schrijver primal $X_r$ of $\mathcal{H}_k^{(r)}$ yields, for **all** $t, k, r \ge 1$:
   $$\vartheta'\big(C_7^{\boxtimes t} \star \mathcal{H}_k, w\big) \;\ge\; r \cdot \min\Big(7^t,\; \vartheta(C_7)^t \cdot \vartheta'(\mathcal{H}_k^{(r)})\Big).$$
   Exact `CLARABEL` on $\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})$ (`N = 49, K = 20, n_orbs = 564`) certifies **$2\vartheta'(\mathcal{H}_2^{(2)}(C_7^{\boxtimes 2})) = 11.00691601 = \vartheta(C_7)^2$** (calibration gate: $2\vartheta'(\mathcal{H}_2^{(2)}(C_5^{\boxtimes 2})) = 5.000000$, $2\vartheta'(\mathcal{H}_2^{(2)}(C_7 \boxtimes C_7^c)) = 7.000000$). Plugging $r = 2, t = 3, k = 2$ into the bound gives $\vartheta'(C_7^{\boxtimes 3} \star \mathcal{H}_2, w) \ge 2\min(343, \vartheta^5/2) = \mathbf{\vartheta(C_7)^5}$ — proving that even **below** the singleton cliff ($7^3 = 343 < 401.943$), size-2 pair fibers alone restore exact $\vartheta(C_7)^5$!

---

### Theorem W24.3(c) (Unconditional Asymmetric Multi-Coordinate Prefix-Fiber Integrality Laws)
For **every** true independent set $S \subseteq C_7^{\boxtimes n}$ of size $M = \rho_n \vartheta^n$ and **every** coordinate split $n = t + k$ ($I \in \binom{[n]}{t}$, $f_I(a) := |S_a| \in \{0, \dots, \alpha(C_7^{\boxtimes k})\}$):
1. **Super-Half Fiber Independence Law:** The high-fiber set $V_{>\alpha_k/2}^{(I)} := \{a \in \mathbb{Z}_7^t : f_I(a) > \alpha(C_7^{\boxtimes k})/2\}$ is an **exact independent set** in $C_7^{\boxtimes t}$ (since $a \sim b \implies f_I(a) + f_I(b) \le \alpha(C_7^{\boxtimes k})$), forcing $|V_{>\alpha_k/2}^{(I)}| \le \alpha(C_7^{\boxtimes t}) \le \vartheta^t$. At $k = 1$, combined with `Thm W23.2(1)` ($|V_3|/M \le 10.44385(1-\rho_n)$), this forces singleton fibers to satisfy $|V_1| \ge (\vartheta - 2 - o(1))\vartheta^{n-1} = 1.317667\,\vartheta^{n-1}$.
2. **Exact Below-Cliff Irrational-Variance Forcing (vs Above-Cliff Equivalence to $u \ge 0$):** Let $\bar{f} := M/7^t = m + \delta$ ($m = \lfloor \bar{f} \rfloor$, $\delta \in [0, 1)$).
   - *Above the cliff ($t > t_*(n)$, $\bar{f} < 1$):* The integer floor $\operatorname{Var}(f_I) \ge \bar{f}(1 - \bar{f})$ is algebraically **equivalent** to nonnegativity of the pair-correlation $u(0, z) \ge 0$ (averaging over $I \in \binom{[n]}{t}$ yields $\mathbb{E}_{q_{\mathrm{disc}}}[\binom{n-W}{t-W}/\binom{n}{t} \mathbf{1}_{1\le W\le t}] \ge 7^{-(n-t)} - M/7^n$, which is strictly weaker than bulk weight $W \approx \frac{6}{7}n$).
   - *Below the cliff ($t \le t_*(n)$, $\bar{f} \ge 1$):* While continuous/fractional $u \ge 0$ allows $\operatorname{Var}(f_I) = 0$ identically (and $C_5^{\boxtimes 2m}$ at $t = m$, $(C_7 \boxtimes C_7^c)^{\boxtimes m}$ at $t = m$, and $S_{5,\mathrm{lin}}$ at $t = 1,2,3$ all have $\bar{f} \in \mathbb{Z} \implies \delta = 0, \operatorname{Var}(f_I) = 0$), integer fiber sizes $f_I(a) \in \mathbb{Z}$ force
     $$\frac{1}{7^{2t}}\sum_{\xi \in \mathbb{Z}_7^t \setminus \{0\}} |\widehat{\mathbf{1}_S}(\xi_I)|^2 \;=\; \operatorname{Var}(f_I) \;\ge\; \delta(1 - \delta) \;>\; 0$$
     whenever $\bar{f} \notin \mathbb{Z}$ — automatically forced at $t = t_*(n)$ across all near-Lovász $C_7^{\boxtimes n}$ packings by the irrationality of $\log_7 \vartheta(C_7) \approx 0.6161369$ (tight equality attained on $S_2$ and $S_4$ at $t=1$: $\operatorname{Var}(f) = 0.2449 = \frac{3}{7}\cdot\frac{4}{7}$!).

---

## 4. Numerical Probe Specification for `@oracle-coder` (`W16-P1` & `W16-P2`)

### Probe `W16-P1` (Prong A — Exact Joint $\mathrm{Las}_{2+\mathrm{pair}}$ Ceiling on FULL $C_7^{\boxtimes 3}$ & Strictly Copositive Search on $C_7^{\boxtimes 2}$)
1. **Part (a) — Independent Verification & Gate Audit of $\mathrm{Las}_{2+\mathrm{pair}}(C_7^{\boxtimes 2})$:** Independently verify exact `CLARABEL` $\mathrm{Las}_{2+\mathrm{pair}}(C_7^{\boxtimes 2}) = 10.00000007$ (vs baseline `10.00857686`), verify `C_5^2 == 5.000000` and `C_7 \boxtimes C_7^c == 7.000000`, and check whether ANY subset of the 7 pair cuts (e.g. a single orbit $c = (2,2)$ or $(3,3)$) already achieves `< 10.001`.
2. **Part (b) — Decisive Joint ADMM on FULL $C_7^{\boxtimes 3}$ (`N = 343, n_4 = 22,248`):** Run Parseval-diagonal ADMM around `S37(e)(beta)` enforcing **BOTH** $\mathcal{M}_2(y_4) \succeq 0$ **AND** all 16 pair-localized cuts $M_1^{x_0 x_c}(y_4) \succeq 0$ across $\beta \in \{0.591009, 0.65, 0.68, 0.70, 0.72, 0.74\}$ to measure the exact upper ceiling $\beta_{\max}^{\mathrm{pair}}(C_7^{\boxtimes 3})$ vs `G15-S1`'s $\beta_{\max}^{\mathrm{Las}_2}(C_7^{\boxtimes 3}) \in [0.70, 0.74]$.
3. **Part (c) — Strictly Copositive $Q \in \mathcal{COP}_V \setminus (\mathrm{NN}_V + \mathrm{PSD}_V)$ Screen on $C_7^{\boxtimes 2}$:** Test Motzkin–Straus $Q_{\mathrm{MS}}^{(2)} = (1 - \frac{1}{4})J_{49} - A_{C_7^2}$, 5-cycle Horn subgraphs inside $\mathbb{Z}_7^2$, and `Q_Horn^{\otimes 2}` on baseline $\mathrm{Las}_2^+(C_7^{\boxtimes 2})$ (both on $g$ and on $1-g$) to determine whether any strictly copositive box multiplier violates $y_{\mathrm{base}}$.

### Probe `W16-P2` (Prong B — Size-3 Conflict Graph $\mathcal{H}_2^{(3)}(C_7^{\boxtimes 2})$ Deciding $C_7^{\boxtimes 2} \star \mathcal{H}_2$ & Exact 10D $S_{10}$ Prefix-Fiber Audit)
1. **Part (a) — Decisive Below-Cliff $C_7^{\boxtimes 4}$ Fiber-Conflict Test ($t = 2, k = 2$):** On $C_7^{\boxtimes 4}$ split as $(t=2, k=2)$, $7^2 = 49$ and $2 \cdot 49 = 98 < 121.152 = \vartheta^4$, so size-1 and size-2 fibers alone CANNOT reach $\vartheta^4$! Compute $\vartheta'(\mathcal{H}_2^{(3)}(C_7^{\boxtimes 2}))$ (size-3 independent sets of $C_7^{\boxtimes 2}$ under conflict $I \cap N[J] \neq \emptyset$, using $B_2 \ltimes \mathbb{Z}_7^2$ symmetry) to test whether $3\vartheta'(\mathcal{H}_2^{(3)}(C_7^{\boxtimes 2})) = \vartheta(C_7)^2$ or drops strictly below $\vartheta(C_7)^2$!
2. **Part (b) — Exact 10D `S_{10}(134,753)` Prefix-Fiber Audit:** Across all splits $t = 1, \dots, 9$ ($k = 10 - t$) of the exact 10D witness `S_{10}`, tabulate exact $\bar{f}$, $\operatorname{Var}(f)$, $\delta(1-\delta)$, $\max f(a)$, $\max g_f(s)$, and $|V_{>\alpha_k/2}|$ (esp. around the prefix cliff $t_* = 6$: $7^6 = 117,649$, $\bar{f} = 1.1454$, $\delta(1-\delta) = 0.1242$).
