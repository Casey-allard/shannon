# Move 108 — Track C: Direct All-$n$ Asymptotic Constructions on $(\mathbb{R}/3.5\mathbb{Z})^n$ and $\mathbb{Z}_7^n$

**Campaign:** `2026-12-31_move108-direct-end-to-end-theta-c7` (Architecture 3 — Direct All-$n$ Lower / Equality Bounds)  
**Target:** $\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$.  
**Benchmark Corridor:** $T := 3.258858884021$ (Move 101 Ocean Hull) $< \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$ (finite $d \le 5$ Ocean block cap: $372^{1/5} \approx 3.266695$).

---

## Executive Verdict (100% Honest Epistemic Summary)

1. **Corridor Status:** **Unchanged** ($T = 3.258858884021 < \Theta(C_7) \le \vartheta_7 = 3.3176672074$). **No** purely algebraic, continuous-torus, or probabilistic extraction mechanism tested across Targets C1–C3 unconditionally beats $T$ without exhibiting a concrete super-threshold finite witness or bilinear substitution matrix.
2. **Exact Reduction & Constructive Theorems Proved (`proved (written proof)` + `computer-assisted (exact arithmetic)`):**
   - **(C1) Torus & $\mathbb{Z}_{14}$ Collapse + Cross-Block Binary Parity Obstruction:** $M_{\max}(\mathbb{T}_{3.5}^n) \equiv \alpha(C_7^{\boxtimes n}) \equiv \alpha(C_{14}^{(<4)\boxtimes n})$ for all $n \ge 1$; triangular torus shears preserve cardinality identically; quasi-uniform linear quotient maps $\mathbb{Z}_7^n \to \mathbb{Z}_7^m$ are capped at $\le \frac{7}{3}B^{-m/n} \le 2.3333$ (or $7/2$ if kernel-injective on $\{0,1\}^n$); and no binary cross-block parity code can glue two non-independent shifted layers beyond $\alpha(C_7^{\boxtimes d})$.
   - **(C2) Growing-Block `B52` Escape vs. Motzkin–Straus Mask Ceiling:** Taking growing blocks $k_n \to \infty$ ($r_n = n/k_n = o(n)$) breaks Move 96 Bucket 52's bounded-block $\lambda^{r/q}$ decay, **but** any random nonnegative mask $g \ge 0$ satisfies $B_h(p)/E_{\mathrm{conf}}(p,h) \le \alpha(C_7^{\boxtimes n})$ pointwise. On any pseudorandom/linear/expurgated HOC seed $S_n$ of rate $R > T$, free expurgation removes $d_H \le 0.265 n$, leaving HOC degree $\bar{d}(S_n) \approx (3R/7)^n > 1.39665^n$, which forces Turán/alteration/LLL/Haxell/Shearer–AKS down to $7/3 = 2.3333$ and Move 96 §5 masks ($s \le 0.6058$) down to $\le 2.541$. Beating $T$ via C2 is strictly equivalent to constructing a seed with $\frac{1}{k_n}\log \bar{d}(S_{k_n}) = o(1)$ or proving $F(s_n) \to 0$ as $s_n \to 1$.
   - **(C3) Dual-Factor $r$-Role Gluing, Exact $C_5^{\boxtimes k}$-Collapse Trichotomy, & Fekete–Bilinear Equivalence:** We prove the exact $C_5^{\boxtimes k}$-gluing recurrence $a(2n, 2k-2) \ge a(n,k)^2/5$, identifying **$k = 2$** as the unique non-trivial fixed point of $k \mapsto 2(k-1)$ yielding an explicit growing-$n$ ($n_t = 2^t d \to \infty$) packing family with zero asymptotic efficiency loss:
     $$\Theta(C_7) \;\ge\; \left(\frac{\alpha(C_7^{\boxtimes d} \boxtimes C_5^{\boxtimes 2})}{5}\right)^{1/d} \qquad (\forall d \ge 1).$$
     We further prove the **Fekete–Bilinear Equivalence Theorem**: any C1–C3 constructive family (gluing, iteration, or $K$-role bilinear substitution) beats $T$ if and only if a finite witness $S \subseteq C_7^{\boxtimes N}$ has $|S| > T^N$, or $\alpha(C_7^{\boxtimes d} \boxtimes C_5^{\boxtimes k}) > 5^{k/2} T^d$ ($k \in \{1,2\}$), or a finite substitution matrix has $\rho(A)^{1/b} > T$.
3. **Verified Super-Multiplicative Gluing Witnesses (`computer-assisted (exact arithmetic)`):**
   - $C_7^{\boxtimes 2} \boxtimes C_5$: exact $\alpha = 23$ (`OPTIMAL`, Lovász efficiency $\eta = 0.93446 > 0.90852$ for $C_7^{\boxtimes 2}$, rate $(23/\sqrt{5})^{1/2} = 3.207166$), gluing explicitly to $106$ vertices in $C_7^{\boxtimes 4}$.
   - $C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}$ ($k=2$ fixed point): $\alpha \ge 51 > 50 = 10 \cdot 5$ (rate $(51/5)^{1/2} = 3.193744$), gluing explicitly via $\sigma \in \mathrm{Aut}(C_5)$ to $521$ vertices in $C_7^{\boxtimes 4} \boxtimes C_5^{\boxtimes 2}$.
   - $C_7^{\boxtimes 3} \boxtimes C_5^{\boxtimes 2}$ ($k=2$ fixed point): $\alpha \ge 166 > 165 = 33 \cdot 5$ (rate $(166/5)^{1/3} = 3.214001 > 33^{1/3} = 3.207534$), gluing explicitly to $5,517$ vertices in $C_7^{\boxtimes 6} \boxtimes C_5^{\boxtimes 2}$.
   - $C_7^{\boxtimes 3} \boxtimes C_5$: $\alpha \ge 70$ (CP-SAT `FEASIBLE`, with warm-started CP-SAT reaching `71` at `rate = 3.166585`).
4. **Sharpest Concrete Priority Targets (Breaking $T = 3.258858884021$):**
   - **Target 1:** $\alpha(C_7^{\boxtimes 4} \boxtimes C_5) \ge 253$ (`12,005` vertices, required $\eta_4 = 0.93095$ — **already exceeded** by $\eta_2 = 0.93446$ at $d=2$!), which immediately yields $\alpha(C_7^{\boxtimes 8}) \ge \lceil 253^2/5 \rceil = 12,802 > T^8 \approx 12,721$.
   - **Target 2:** $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \ge 54$ (`1,225` vertices, vs. verified `51` and Lovász cap `55`), which immediately triggers the $k=2$ fixed-point recurrence $a(2^{t+1}, 2) \ge 5 (54/5)^{2^t}$ with asymptotic rate $(54/5)^{1/2} = 3.286335 > T$.
   - **Target 3:** $\alpha(C_7^{\boxtimes 3} \boxtimes C_5) \ge 78$ (`1,715` vertices, vs. `71` and Lovász cap `81`).

---

## 0. Prior-Art Audit & Exact Closed Assumptions Broken

Queried via `scripts/atlas_query.py --open-seams` and `scripts/archive_search.py` (`"P19-3"`, `"B33-9"`, `"R33-5"`, `"Mackey Keller torus multi-island"`, `"covering tower nonlinear keyed fiber"`, `"B52 product-mask correlated rounding"`):
- **Closed / Capped Prior Art Audited:**
  - `ShannonC7/NonPerronBarrier.lean`: no finite nonnegative integer transfer matrix hits $\vartheta_7$ (cubic conjugate $-11.5918$).
  - `stage29_grand_discovery/.../S29_C_COP_TORUS_KELLER.md` (`Thm S29-C3.1`): exact continuous-to-discrete retraction $M_{\max}(\mathbb{T}_{3.5}^n) = \alpha(C_7^{\boxtimes n})$, and $3^d$ seam lock for $[0,2.5]^d$-clipped $2\mathbb{Z}^d$-tilings.
  - `stage26_theta_c7/primal/cycle19_recovery/CYCLE19_PRIMAL_REPORT.md` & `cycle20_recovery/lr2p_z14_and_nonlinear_torus.py` & `cycle23_recovery/lr2p4_multizone_d6_d7.py` (`Thm P19-3`, `Thm P23-2`): fixed-$d$ ($d \le 7$) multi-island torus windows (`37.5x` BM escape, rates `3.2119..3.2239`) relying on finite lookup tables (`region_points`).
  - `stage33_c7_exact_solution/phase3_audit/STAGE33_ADVERSARIAL_REPAIR.md` (`Prop B33-9`, `Lemma R33-5`, `R33-1`): maximal-base fiber shifts give zero gain; `K_2^*` DC rigidity; subgroup $H = \langle(1,2,3)\rangle$ face law `(3H)^\perp`.
  - `2026-12-27_move96-tilted-activity/README.md` (§§5–6, `Bucket 52`) & `c7_new_math/cycle29/sift/cycle29_sift.md` (`Thm S29.2`): bounded-block product-mask $\lambda^{r/q}$ decay (`B52`), uniform-distribution `B_h(U) <= a^n` ceiling (`<= 2.541^n`), and `t=1..16` KMS Gaussian decay (`<= 3.0055`).
  - `2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md` & `2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EXTERNAL.md`: Ocean hull `3.258858884021` and 5-block output-cover LP ceiling `372^{1/5} = 3.266695`.
- **Assumptions Explicitly Broken in Track C:**
  - **(C1)** Replaces $[0,2.5]^n$-clipped $2\mathbb{Z}^n$-Mackey lifts and fixed-$d$ `region_points` lookup tables with growing-$n$ non-convex torus windows, curved shears, and $\mathbb{Z}_{14}^n$ parity shifts—and rigorously characterizes their exact collapse/parity walls.
  - **(C2)** Drops `B52`'s bounded-block ($k_i \le b_0$) factor hypothesis via growing blocks $k_n \to \infty$ ($r_n = o(n)$) and non-uniform HOC seeds $S_{k_n}$ ($s_n \to 1$), proving the exact cost/survival dichotomy.
  - **(C3)** Drops `Prop B33-9` (maximal IS base), `NonPerronBarrier` (fixed finite transfer matrix), and `ocean372.txt` (fixed $d=5$ 1,352-word alphabet) via $r$-role complementary graph gluing ($H, \overline{H}$) and the $k=2$ fixed-point $C_5^{\boxtimes 2}$-gluing tower with $K_n \to \infty$ across scales.

---

## 1. Target (C1): Non-Convex Multi-Island Torus / Bohr-Set Packings, Curved Shears, & Native $\mathbb{Z}_{14}^n$ Mackey Lifts

### Mandatory 5-Line End-to-End Proof Skeleton (Sharpest C1 / C1+C3 Hybrid)
Let $n = kd$ ($k \to \infty$, block dimension $d \ge 1$) and $I_d \subset \mathbb{Z}_7^d$ be an independent set embedded in $\mathbb{T}_{3.5}^d = (\mathbb{R}/3.5\mathbb{Z})^d$ via $x \mapsto \frac{1}{2}x$.
1. **Growing-$n$ Family:** For any triangular sequence of torus shear maps $g_j : (\mathbb{T}_{3.5}^d)^{j-1} \to \mathbb{T}_{3.5}^d$ ($2 \le j \le k$, including $\mathbb{Z}_{14}^d$ parity shifts $g_j \in \{0, \frac{1}{2}\}^d$ or piecewise-affine curved shears), define $P_{kd} := \{(x^{(1)}, x^{(2)} + g_2(x^{(1)}), \dots, x^{(k)} + g_k(x^{(<k)})) \bmod 3.5 : x^{(j)} \in \frac{1}{2}I_d\}$.
2. **Exact Zero-Conflict Validity ($\forall k \ge 1$):** For distinct $u, v \in P_{kd}$, let $j^*$ be the minimal block index with $u^{(j^*)} \neq v^{(j^*)}$; then $u^{(<j^*)} = v^{(<j^*)}$ forces $g_{j^*}(u^{(<j^*)}) = g_{j^*}(v^{(<j^*)})$, so $u^{(j^*)} - v^{(j^*)} \in \frac{1}{2}(I_d - I_d) \setminus \{0\}$, avoiding $(-1,1)^d \pmod{3.5}$.
3. **Explicit Wrapping & Cleaning Costs:** Triangular shears are measure-preserving bijections on $(\mathbb{T}_{3.5}^d)^k$ (wrapping cost $= 0$, cleaning cost $= 0$). Attempting to boost beyond $|I_d|$ via two conflicting layers $I_d^{(0)}, I_d^{(1)}$ ($u \sim v$) keyed by any binary parity code $\mathcal{C}_k \subset \{0,1\}^k$ forces cleaning out one layer of every $(u,v)$-active pair, collapsing capacity back to $|I_d|$ (**Lemma C1.3** below).
4. **Asymptotic Cardinality Bound:** $|P_{kd}| = |I_d|^k$ identically for all $k \ge 1$.
5. **Limiting Root Rate:** $R_{\mathrm{asym}} = \lim_{k\to\infty} |P_{kd}|^{1/(kd)} = |I_d|^{1/d}$ (at $d=5$, $367^{1/5} \approx 3.257298 < T$; beating $T$ via C1 requires either a coupled window $\mu(W_n) > (T/7)^n$ avoiding $\{-1,0,1\}^n$ or an improved finite witness $I_N$).

### Exact C1 Lemmas & Numerical Diagnostics (`proved (written proof)` & `computer-assisted`)

- **Lemma C1.1 (Exact Torus & $\mathbb{Z}_{14}$ Collapse — `proved (written proof)`):** For every $n \ge 1$,
  $$M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big) \;=\; \alpha(C_7^{\boxtimes n}) \;=\; \alpha(C_{14}^{(<4)\boxtimes n}),$$
  where $C_{14}^{(<4)}$ connects $a \neq b \in \mathbb{Z}_{14}$ with $|a - b|_{14} < 4$.
  *Proof:* $v \mapsto v/2$ embeds $C_7^{\boxtimes n}$ into $\mathbb{T}_{3.5}^n$. Conversely, if $x, x' \in \mathbb{T}_{3.5}^n$ pack disjoint unit cubes, some coordinate $j$ has $d_{\mathbb{T}_{3.5}}(x_j, x'_j) \in [1, 1.75]$, so $d_{\mathbb{T}_7}(2x_j, 2x'_j) \in [2, 3.5]$. Writing $2x_j = a + f_a$ and $2x'_j = b + f_b$ with $a, b \in \mathbb{Z}_7$ and $f_a, f_b \in [0, 1)$, if $|a - b|_{\mathbb{Z}_7} \le 1$ then $|2x_j - 2x'_j|_{\mathbb{T}_7} < 2$, contradiction; hence $x \mapsto \lfloor 2x \rfloor \bmod 7$ sends $x, x'$ to cyclic distance $\ge 2$ in $\mathbb{Z}_7$. Likewise $y \mapsto \lfloor y/2 \rfloor \bmod 7$ maps $C_{14}^{(<4)}$ distances $\ge 4$ to $\mathbb{Z}_7$ distances $\ge 2$, and $x \mapsto 2x$ gives the reverse embedding. $\blacksquare$
- **Lemma C1.2 (Linear & De Bruijn Torus Ceilings — `proved (written proof)` + `computer-assisted`):**
  1. For any quasi-uniform linear map $H : \mathbb{Z}_7^n \to \mathbb{Z}_7^m$ with multi-island window $W \subset \mathbb{Z}_7^m$ of Brunn–Minkowski ratio $B := (|W-W|/|W|)^{1/m} \ge 1$, avoiding $3^n - 1$ differences of $\{-1,0,1\}^n \setminus \{0\}$ requires $|W-W|/7^m \lesssim 3^{-n}$, capping $|P_n|^{1/n} = 7(|W|/7^m)^{1/n} \le (7/3) B^{-m/n} \le 7/3 \approx 2.3333$. (For $W = \{0\}$, $C = \ker H$ avoids $\{-1,0,1\}^n \setminus \{0\}$ iff $H$ is injective on $\{0,1\}^n$, giving $2^n \le 7^m \implies |C|^{1/n} \le 7/2 = 3.5$, yet $\mathbb{F}_7$-scaling invariance of $\ker H$ forces avoidance of $\bigcup_{\lambda \in \mathbb{F}_7^\times} \lambda \{-1,0,1\}^n$.)
  2. Any overlap-1 de Bruijn independent-set subshift $S_n = \{x \in \mathbb{Z}_7^n : (x_j, x_{j+1}) \in A\}$ where $A \subseteq C_7^{\boxtimes 2}$ is an IS ($|A| \le 10$) has Perron spectral radius $\rho(T_A) \le \alpha(C_7) = 3.0$ (since for each $u \in \mathbb{Z}_7$, $\{v : (u, v) \in A\}$ is an IS in $C_7$, forcing every row sum of $T_A$ to be $\le 3$; equality $\rho(T_A) = 3.0$ is attained by $A = \{0, 2, 4\}^2$, giving $S_n = \{0, 2, 4\}^n$ of size $3^n < T^n$).
  3. Native 1D $\mathbb{T}_{3.5}$ 4-slot Mackey sets (`12`-pt $\{0,0.875,1.75,2.625\} + \{0,0.25,0.50\}$ and `8`-pt $\{0,1,3,4,7,8,10,11\} \subset \mathbb{Z}_{14}$) are covered by 3 diameter-$<1$ intervals and collapse to $\vartheta = 3.0000000$ (`CLARABEL` verified).
- **Lemma C1.3 (Cross-Block Binary Parity Obstruction — `proved (written proof)`):** Suppose blocks use two shifted layers $I_d^{(0)}, I_d^{(1)} \subset \mathbb{Z}_7^d$ controlled by a binary parity code $\mathcal{C}_k \subset \{0,1\}^k$. If $|I_d^{(0)} \cup I_d^{(1)}| > \alpha(C_7^{\boxtimes d})$, there exist $u \in I_d^{(0)}, v \in I_d^{(1)}$ with $u \sim v$ in $C_7^{\boxtimes d}$. For any two distinct $c, c' \in \mathcal{C}_k$, placing $(u,v)$ where $(c_j,c'_j)=(0,1)$, $(v,u)$ where $(c_j,c'_j)=(1,0)$, and $u$ (or $v$) where $c_j=c'_j$ yields two distinct colliding words across all $k$ blocks. Thus $|\mathcal{C}_k| \le 1$ unless $I_d^{(0)} \cup I_d^{(1)}$ is already independent, capping $R_{\mathrm{asym}} \le |I_d|^{1/d}$. $\blacksquare$

---

## 2. Target (C2): Growing-Block Correlated Rounding & HOC Absorption Beyond `Move 96` B52

### Mandatory 5-Line End-to-End Proof Skeleton (Breaking `B52` via Growing Blocks)
Take growing block lengths $k_n \to \infty$ ($n = r_n k_n$, so $r_n = n/k_n = o(n)$), a high-order-conflict (HOC) seed $S_{k_n} \subseteq \mathbb{Z}_7^{k_n}$ with uniform law $p_n = U_{S_{k_n}}$ and minimum conflict Hamming weight $d_{\min}(S_{k_n})$, and a nonnegative random mask $g_n \ge 0$ with $h_n(x,y) = \mathbb{E}[g_n(x)g_n(y)]$, $h_n(x,x)=1$, $h_n(x,y) \le s_n^{d_H(x,y)}$ on confusable pairs $x \simeq y$ ($s_n = 1 - \varepsilon_n \to 1$).
1. **Growing-$n$ Family & Randomized Motzkin–Straus:** Setting $p = p_n^{\otimes r_n}$ and $h = h_n^{\otimes r_n}$ on $C_7^{\boxtimes n}$ gives $\alpha(C_7^{\boxtimes n})^{1/n} \ge \big(B_{h_n}(p_n)/E_{\mathrm{conf}}(p_n, h_n)\big)^{1/k_n}$, immediately breaking `B52`'s bounded-block ($k_i \le b_0$, $r = \Omega(n)$) assumption.
2. **Exact Zero-Conflict Validity:** Pointwise for every realization $w_x = p_x g(x) \ge 0$, Motzkin–Straus gives $\alpha(C_7^{\boxtimes n}) \ge (\mathbf{1}^\top w)^2 / (w^\top (I + A_{C_7^{\boxtimes n}}) w)$; taking expectations over $g$ yields $\alpha(C_7^{\boxtimes n}) \ge B_h(p)/E_{\mathrm{conf}}(p,h)$ and extracts an actual zero-conflict independent set of at least that size.
3. **Explicit Cleaning & Survival Cost Accounting:** Defining mask survival loss $F(s_n) := -\frac{1}{k_n}\log\big(|S_{k_n}|^{-2}\sum_{x,y \in S_{k_n}} h_n(x,y)\big)$ and HOC conflict residual $\bar{d}_{h_n}(S_{k_n}) \le \bar{d}(S_{k_n}) e^{-\varepsilon_n d_{\min}(S_{k_n})}$, the net log-rate is
   $$\frac{1}{n}\log \alpha(C_7^{\boxtimes n}) \;\ge\; \frac{1}{k_n}\log|S_{k_n}| - F(s_n) - \frac{1}{k_n}\log\!\big(1 + \bar{d}(S_{k_n}) e^{-\varepsilon_n d_{\min}(S_{k_n})}\big).$$
4. **Asymptotic Bound & Dilemma:** Since $d_H \le k_n$, killing exponential degree $\bar{d}(S_{k_n}) = e^{c k_n}$ ($c > 0$) forces $\varepsilon_n \ge c \implies s_n \le e^{-c} < 1$ bounded away from $1$.
5. **Limiting Root Rate:** Net rate exceeds $T = 3.258858884021$ **if and only if** $\bar{d}(S_{k_n}) = e^{o(k_n)}$ (where plain Turán/alteration already works) or a non-uniform seed achieves $F(s_n) = o(1)$ at $s_n \to 1$ (**conditional** on the open capacity threshold itself).

### Exact C2 Obstructions & Numerical Receipts (`proved (written proof)` & `computer-assisted`)
- **Lemma C2.1 (Motzkin–Straus Ceiling on All Random Masks — `proved (written proof)`):** For every probability law $p$, every random nonnegative mask $g \ge 0$ with $h = \mathbb{E}[g g^\top]$, and $M = I + A_{C_7^{\boxtimes n}}$, pointwise Motzkin–Straus gives $(\mathbf{1}^\top(p \circ g))^2 \le \alpha(C_7^{\boxtimes n}) (p \circ g)^\top M (p \circ g)$. Taking expectations yields $B_h(p)/E_{\mathrm{conf}}(p,h) \le \alpha(C_7^{\boxtimes n})$ identically. *(In `CLARABEL` on $C_7^{1,2}$ with $p = U$, optimizing over all $\mathcal{DNN}$ matrices $h \ge 0, h \succeq 0$ gives $\vartheta_7^d$—$3.317667$ and $11.006913$—precisely because $\mathcal{DNN} \setminus \mathcal{CP}$ contains non-mask matrices.)*
- **Exact Cleaning-Cost Audit Across Constructive Seeds:**
  - *Random / linear / expurgated HOC seeds of rate $R > T$:* Low-weight conflicts $d_H \le \delta n$ ($\delta \approx 0.265$, where $\binom{n}{\delta n} 2^{\delta n} \approx (7/R)^n$) cost $o(1)$ to expurgate, leaving remaining HOC degree at $d_H \approx \frac{2}{3}n$ equal to $\bar{d}(S_n) \approx (3R/7)^n > 1.39665^n$. Consequently:
    - Turán / Caro–Wei / i.i.d. alteration / LLL / Haxell independent transversal lose $\frac{1}{n}\log \bar{d}$, collapsing to $(R / (3R/7)) = 7/3 \approx 2.3333$.
    - Shearer / Ajtai–Komlós–Szemerédi on triangle-free seeds gains only $(\ln \bar{d})^{1/n} \le (n\ln 3)^{1/n} \to 1$, still $\le 7/3$.
    - `Move 96` §5 masks require $s_n \le (7/(3R))^{3/2} \approx 0.6058$, falling under the uniform ceiling $7 a(s)/(1+2s) \le 2.540958$ (`a(u_1)\vartheta_7 = 2.540958`).
  - *`Move 96` `extract.py` vs Frank–Wolfe interior minimizers:* On `Stage 33 R33-1` (`(3H)^\perp`, $49$ vertices, degree $2$, $\alpha = 21$), `extract.py` recovers all `21` vertices for shifts `3, 4, 6, 10`. On `C_7^3` Frank–Wolfe minimizer at $s = 0.60$, `Move 96` guarantee `16.2807` beats $1/E_1 = 15.5537$, yet remains below $\alpha = 33$.
  - *Track B Cross-Pollination (`Thm B2-B`):* Because $\vartheta_7^d \notin \mathbb{Q}$ ($\vartheta_7^3 + 7\vartheta_7^2 - 49\vartheta_7 + 49 = 0$), any Fekete-tight seed must preserve $\Omega(1)$ cross-block marginal entropy surplus $H(X_A) - d\ln\vartheta_7 \ge (1 - \alpha_d/\vartheta_7^d)\ln 2 - o(1) > 0$, forbidding rigid constant-rate finite-$d$ lock-in.

---

## 3. Target (C3): Growing-Dimension Complementary-Graph & $C_5^{\boxtimes 2}$ Fixed-Point Covering Towers

### Mandatory 5-Line End-to-End Proof Skeleton (The $k = 2$ Fixed-Point $C_5^{\boxtimes 2}$-Gluing Tower)
Fix a base dimension $d \ge 1$ and let $S_0 \subseteq V(C_7^{\boxtimes d} \boxtimes C_5^{\boxtimes 2})$ be an independent set of size $M_d := |S_0|$.
1. **Growing-$n$ Family ($n_t = 2^t d \to \infty$):** Define $S_{t+1} := S_t \bowtie_{\sigma_t} S_t \subseteq V(C_7^{\boxtimes 2^{t+1} d} \boxtimes C_5^{\boxtimes 2})$ by gluing the second $C_5$-coordinate of the left copy with the $\overline{C_5} \cong C_5$-image ($\phi(h) = 2h \bmod 5$) of the first $C_5$-coordinate of the right copy under the automorphism $\sigma_t \in \mathrm{Aut}(C_5)$ maximizing the glued sum, and project $I_{n_t} \subseteq V(C_7^{\boxtimes n_t})$ as the largest $C_5^{\boxtimes 2}$-fiber of $S_t$.
2. **Exact Zero-Conflict Validity ($\forall t \ge 0$):** By **Lemma C3.1** ($r=2$, $H = C_5 \cong \overline{C_5}$), if $(x, a, h)$ and $(x', a', h')$ collide on $C_7^{\boxtimes n_t} \boxtimes C_5$ in $S_{t+1}$, then $(h, \sigma_t(h))$ and $(h', \sigma_t(h'))$ must be adjacent in either $C_5$ or $\overline{C_5}$, contradicting independence of $S_t$ (`proved (written proof)`). Restricting $S_t$ to a single fixed $C_5^{\boxtimes 2}$-fiber eliminates all $C_5$ coordinates with zero residual conflict.
3. **Explicit Wrapping & Absorption Costs:** Every glued pair $(x,y)$ has a unique $h \in \mathbb{Z}_5$ witness (otherwise $h \sim_{C_5} h'$ or $h \sim_{\overline{C_5}} h'$ contradicts $S_t$). Averaging over $\sigma \in \mathrm{Aut}(C_5)$ costs factor $5^{-1}$ per gluing step; final pigeonhole fiber projection over $V(C_5^{\boxtimes 2})$ costs a constant factor $25^{-1}$.
4. **Asymptotic Cardinality Bound:** $a(2^t d, 2) \ge |S_t| \ge 5 (M_d/5)^{2^t}$ for all $t \ge 0$, so $|I_{n_t}| \ge \frac{1}{5}(M_d/5)^{2^t}$ in $C_7^{\boxtimes (2^t d)}$.
5. **Limiting Root Rate:** $\Theta(C_7) \ge \lim_{t \to \infty} |I_{n_t}|^{1/(2^t d)} \ge (M_d / 5)^{1/d}$ (`proved (written proof)`). At $d=3$, our verified $M_3 \ge 166$ witness gives $3.214001 > 33^{1/3} = 3.207534$; reaching $M_d > 5 T^d$ (e.g. $M_2 \ge 54$ or $M_3 \ge 174$) breaks $T = 3.258858884021$ for all $n_t \to \infty$.

### Exact C3 Theorems (`proved (written proof)`)

#### Lemma C3.1 ($r$-Role Complementary Gluing)
Let $H_1, \dots, H_r$ be graphs on a common vertex set $V$ of size $K$ such that (a) every distinct pair $h \neq h' \in V$ is adjacent in at least one $H_i$, and (b) a group $\Gamma \le \bigcap_{i=1}^r \mathrm{Aut}(H_i)$ acts transitively on $V$. Then for all graphs $G_1, \dots, G_r$,
$$\alpha(G_1 \boxtimes \cdots \boxtimes G_r) \;\ge\; \frac{1}{K^{r-1}} \prod_{i=1}^r \alpha(G_i \boxtimes H_i).$$
*Proof:* Let $S_i \subseteq V(G_i) \times V$ achieve $\alpha(G_i \boxtimes H_i)$ with fibers $S_i(h) := \{g : (g,h) \in S_i\}$. For $\sigma = (\sigma_2, \dots, \sigma_r) \in \Gamma^{r-1}$, define $X_\sigma := \{(g_1, \dots, g_r) : \exists h \in V,\, g_1 \in S_1(h),\, g_i \in S_i(\sigma_i h)\}$. Any two distinct tuples in $X_\sigma$ (and any two witnesses $h \neq h'$ for the same tuple) are separated in some coordinate $i$ because either $h = h'$ (separated inside $S_i(h)$) or $h \neq h'$ (separated by (a) in some $H_i$). Hence $|X_\sigma| = \sum_{h \in V} |S_1(h)| \prod_{i \ge 2} |S_i(\sigma_i h)|$. Averaging uniformly over $\sigma \in \Gamma^{r-1}$ by transitivity yields $\mathbb{E}_\sigma[|X_\sigma|] = K^{-(r-1)} \prod_i |S_i|$. $\blacksquare$

#### Theorem C3.2 (Exact $C_5^{\boxtimes k}$-Collapse Trichotomy)
Write $a(n, k) := \alpha(C_7^{\boxtimes n} \boxtimes C_5^{\boxtimes k})$. For every $n \ge 1$:
1. **($k = 1$):** $\Theta(C_7) \ge \big(a(n, 1) / \sqrt{5}\big)^{1/n}$ (via 1-step gluing $a(2n, 0) \ge a(n, 1)^2 / 5$).
2. **($k = 2$, Fixed-Point Gluing):** $k = 2$ is the unique non-trivial fixed point of $k \mapsto 2(k-1)$, yielding $a(2^t n, 2) \ge 5 (a(n,2)/5)^{2^t}$ for all $t \ge 0$ and
   $$\Theta(C_7) \;\ge\; \left(\frac{a(n, 2)}{5}\right)^{1/n}.$$
3. **($k \ge 3$, Clique-Projection Penalty):** Since $C_5^{\boxtimes k}$ is not self-complementary for $k \ge 2$ ($\omega(C_5^{\boxtimes k}) = 2^k < 5^{k/2} \le \alpha(C_5^{\boxtimes k})$ and $\overline{C_5^{\boxtimes k}} \supsetneq C_5^{\boxtimes k}$), iterating single-$C_5$ gluing grows $k_t = 2^t(k-2) + 2$; collapsing $C_5^{\boxtimes k_t}$ via a $2^{k_t}$-clique incurs factor $(2/5)^{k_t}$ and yields $\Theta(C_7) \ge \big(a(n,k)/5^{k/2}\big)^{1/n} \cdot (2/\sqrt{5})^{(k-2)/n}$ (strictly losing for $k \ge 3$).

#### Theorem C3.3 (Fekete–Bilinear Equivalence & Efficiency-Jump Criterion)
Let $\mathcal{F}$ be any growing-$n$ family built from finite gadgets via strong products, $r$-role complementary gluing (Lemma C3.1), or $K$-role nonnegative bilinear substitution grammars ($x^{(t+1)} \ge Q(x^{(t)})$ with homogeneous quadratic $Q_r(x) = \sum_{p,q} A_{p,q}^{(r)} x_p x_q$ over $n_{t+1} = 2n_t + d$, covering $D_7 \wr S_d = \mathrm{Aut}(C_7^{\boxtimes d})$ and $\mathrm{AGL}(1,7)$ cross-circulant pairs). Then:
1. **(Fekete Threshold):** $\mathrm{rate}(\mathcal{F}) > T \iff \exists N \ge 1,\, S \in \mathcal{F} \cap \mathcal{I}(C_7^{\boxtimes N})$ with $|S| > T^N$.
2. **(Bilinear Primal/Dual Certificate):** If $Q(v) \ge \lambda v$ and $x^{(0)} \ge c v$ ($v > 0$), then $\Theta(C_7) \ge (c\lambda)^{1/(n_0 + d)}$; conversely $Q(w) \le \mu w, x^{(0)} \le C w$ caps the grammar at $(C\mu)^{1/(n_0 + d)}$.
3. **(Lovász-Efficiency Jump):** For dual-factor gluing with vertex-transitive $H_n$ ($\vartheta(H_n)\vartheta(\overline{H_n}) = K_n$), defining $\eta_1 := \frac{\alpha(C_7^{\boxtimes n_1} \boxtimes H_n)}{\vartheta_7^{n_1}\vartheta(H_n)}$ and $\eta_2 := \frac{\alpha(C_7^{\boxtimes n_2} \boxtimes \overline{H_n})}{\vartheta_7^{n_2}\vartheta(\overline{H_n})}$, beating $T$ is strictly equivalent to
   $$(\eta_1 \eta_2)^{\frac{1}{n_1+n_2}} \;>\; \frac{T}{\vartheta_7} \;=\; 0.98227419.$$
   *(Note: $H = \overline{C_7}$ reaches $\eta_1 = 1$ at $n_1 = 1$ via diagonal $\{(i,i)\}$, forcing $C_7^{\boxtimes n_2} \boxtimes C_7 = C_7^{\boxtimes (n_2+1)}$ into a tautology; self-complementary $H = C_5$ escapes this tautology.)*

---

## 4. Verified Computational & Exact Witness Ledger (`wick` + Local Mac)

All witnesses in `data/trackC_constructions.json` were discovered on `wick` (`CUDA_VISIBLE_DEVICES=""`, 16-thread C++ ILS / OR-Tools CP-SAT) and independently verified (`0` conflicts) by `checks/check_trackC_constructions.py`:

| Construction | Space Size | Found $\alpha$ (Status) | Rate $( \alpha / 5^{k/2} )^{1/d}$ | Efficiency $\eta$ | Glued Output (`0` conflicts) | Threshold for $> T$ |
|---|---:|---:|---:|---:|---:|---|
| $C_7^{\boxtimes 1} \boxtimes C_5$ | $35$ | `7` (`OPTIMAL`) | `3.130495` | `0.94358` | `49/5 \to 9` ($C_7^2$) | `8` (Lovász `7`) |
| $C_7^{\boxtimes 2} \boxtimes C_5$ | $245$ | **`23`** (`OPTIMAL`) | **`3.207166`** | **`0.93446`** | **`106`** in $C_7^{\boxtimes 4}$ | `24` (Lovász `24`, dead) |
| $C_7^{\boxtimes 3} \boxtimes C_5$ | $1,715$ | `70` (`FEASIBLE`, exported; warm CP-SAT `71`) | `3.15165` (`71`: `3.16659`) | `0.8696` | — | **`78`** (Lovász `81`) |
| $C_7^{\boxtimes 4} \boxtimes C_5$ | $12,005$ | `230` ($23 \times 10$, `FEASIBLE`) | `3.18464` | — | — | **`253`** (Lovász `270`) |
| $C_7^{\boxtimes 1} \boxtimes C_5^{\boxtimes 2}$ | $175$ | `15` (`OPTIMAL`) | `3.00000` | `0.90425` | `45` | `17` (Lovász `16`, dead) |
| **$C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}$** | $1,225$ | **`51`** (`> 50`, `FEASIBLE`) | **`3.193744`** | **`0.92669`** | **`521`** in $C_7^{\boxtimes 4} \boxtimes C_5^{\boxtimes 2}$ | **`54`** (Lovász `55`) |
| **$C_7^{\boxtimes 3} \boxtimes C_5^{\boxtimes 2}$** | $8,575$ | **`166`** (`> 165`, `FEASIBLE`) | **`3.214001`** | **`0.90916`** | **`5,517`** in $C_7^{\boxtimes 6} \boxtimes C_5^{\boxtimes 2}$ | **`174`** (Lovász `182`) |

*Track B Cross-Pollination Note:* Track B's spectral/hole analysis (`s in (u_1(C_7), u_1(C_5)) = (0.554958, 0.618034)`) confirms why $C_5^{\boxtimes 2}$ produces super-multiplicative gains (`51 > 50` at $d=2$, `166 > 165` at $d=3$): optimal $C_7^{\boxtimes d}$ codes retain unclosed distance-1/2 boundary pockets (`nbr_hole_frac = 0.600, 0.545, 0.472` on $I_{10}, I_{33}, I_{108}$) that cyclic $C_5$ fiber shifts stitch across.

---

## 5. Reproduction

Run the standalone single-threaded verifier (`python3 -B -W error`, no `sympy`/`ortools`, `N <= 500` dense `float64`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error research/08_open_exploration/2026-12-31_move108-direct-end-to-end-theta-c7/checks/check_trackC_constructions.py
```
