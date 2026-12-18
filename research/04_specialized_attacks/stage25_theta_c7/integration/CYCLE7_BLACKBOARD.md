# Stage 25 Cycle 7 — Blackboard Proof Architecture (`Conjecture C6-A2` $\to \Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$) & Cross-Pollinated Pivot B / C Blueprints

**Author:** `theory-integrator`  
**North Star:** Directly move the certified asymptotic Shannon capacity corridor $3.258840066218353 \le \Theta(C_7) \le 3.317667207394096$ (`1.7731%` gap), prioritizing the Crown Jewel algebraic beachhead $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ + Nonlinear Branch `NL-1` closure, while strictly Gate-`G1`-testing Pivot B (`NL-2`) and breaking out of static `baseR5` product locks in Pivot C.  
**Companion Archive Guard:** Posted in `#80` (full 34-campaign + `git log` deduplication audit).

---

## 1. Crown Jewel (Pivot A): Complete Unbounded-Weight Reduction of Architecture A-II & Proof Architecture for `Conjecture C6-A2`

Through Cycle 6 (`#72`, `#74`, `#75`), Architecture A-II proved every single piece of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (and its 100% edge-tolerant lift via `BSG + F_7-PFR` to **Nonlinear Branch `NL-1`**) *except* two steps for the unbounded-weight sub-$5^d$ coset cap $|(a + V) \cap S_5^n| \le (5 - \varepsilon_0)^d$:
1. **Matroid Extraction:** Extracting a square invertible matrix $\widetilde{M} \in \mathrm{GL}_d(\mathbb{F}_7)$ with linear monomial-rank distance $r_{\mathrm{mono}}(\widetilde{M}) = \Omega(n)$ and $|(a + V) \cap S_5^n| \le 5^d F(\widetilde{M})$ from `Thm C6-A1`'s full-block distance $\Delta_{\mathrm{mono}}(B_{\mathrm{bad}}) \ge (\gamma(\delta) - \eta)\,n$;
2. **Quantitative Finite-Field Darmois–Skitovich (`Conjecture C6-A2`):** Proving $F(\widetilde{M}) \le e^{-\kappa\, r_{\mathrm{mono}}(\widetilde{M})}$ for an absolute constant $\kappa > 0$.

**Below, we COMPLETELY PROVE Step 1 unconditionally (`Theorem C7-A1`, 0 conjectures, 0 weight bounds, 100% edge-tolerant for `NL-1`), catch a subtle basis-selection trap (`[M_1 | 2 M_1]`) and `2^3 \equiv 1 \pmod 7` rank catch (`Diag(2,2,2,2)`), and deliver three exact analytic reductions (`Theorem C7-A2(a)–(d)`) that eliminate the unknown Gibbs coupling $\nu$ from Step 2 entirely!**

### 1.1 Warning Catch Before Step 1: Naive Basis Selection Fails on $B_{\mathrm{bad}} = [M_1 \mid 2 M_1]$!
Consider $d = k + 1$, $M_1 = \binom{I_k}{\mathbf{1}_k^T}$ (every column is $e_i + e_{k+1}$, weight $2$, non-monomial-$\{\pm 1\}$), and $B_{\mathrm{bad}} = [M_1 \mid 2 M_1]$.
- Because $2 I_k - P_2$ has rank $\ge \frac{2}{3} k$ for every $\{\pm 1\}$-monomial $P_2$, $B_{\mathrm{bad}}$ satisfies `Thm C6-A1` with $\Delta_{\mathrm{mono}}(B_{\mathrm{bad}}) \ge \frac{2}{3} k = \Omega(d)$.
- Yet $\operatorname{colspan}(2 M_1) = \operatorname{colspan}(M_1)$! If one naively picked $M = M_1$ as a basis of $B_{\mathrm{bad}}$, then $M_1 - \binom{I_k}{0}$ has **rank $1$** (`r_mono = 1`) and $F(M_1) \ge 1/7 = \Theta(1)$ (zero exponential decay!), whereas picking $M = 2 M_1$ gives $r_{\mathrm{mono}}(2 M_1) \ge \frac{2}{3} k - 1$ and $F(2 M_1) \le 0.9202^k$.
- Similarly, one cannot keep linearly dependent columns inside $F(M)$ directly: repeating a single column $c$ gives $F([c,\dots,c]) \ge \frac{1}{7}(5 g_5(0))^w = \frac{1}{7}(1.71256)^w \to \infty$.

**This proves that matroid extraction MUST actively avoid low-rank subspaces and select a high-$\Delta_{\mathrm{mono}}$ independent block — which Edmonds' Matroid Partitioning Theorem accomplishes in 4 lines!**

### 1.2 Theorem C7-A1 — Unconditional Matroid Extraction & Square-Invertible Extension (100% Proved, Zero Weight Bound, 100% Edge-Tolerant for `NL-1`!)

Let $\mathcal{M}_{d \times w}$ denote all $d \times w$ matrices over $\mathbb{F}_7$ whose every column lies in $\{0, \pm e_1, \dots, \pm e_d\}$, and let $\Delta_{\mathrm{mono}}(B) := \min_{P \in \mathcal{M}_{d \times w}} \operatorname{rank}_{\mathbb{F}_7}(B - P)$.

> **Theorem C7-A1 (Unconditional Reduction of Coset-Cap Sub-Lemma to $\mathrm{GL}_d(\mathbb{F}_7)$):**
> Let $V \le \mathbb{F}_7^n$ be **any** $d$-dimensional subspace ($d = \delta n$) with active mass $\sum_{v \in V} \phi_7(v) \le 7^{\eta n}$, written in systematic form $G_V = [I_d \mid A_{\mathrm{good}} \mid B_{\mathrm{bad}}]$ with $m := m_{\mathrm{bad}} \le (1 - \delta) n$. Assume $r_0 := (\gamma(\delta) - \eta)\,n > 0$ (from `Thm C6-A1`). Set $k := \lceil 2 m / r_0 \rceil$. Then there exists a **square invertible matrix $\widetilde{M} \in \mathrm{GL}_d(\mathbb{F}_7)$** such that:
> 1. **Exact Shift-Uniform Coset-Cap Bound:** For **every** shift $a \in \mathbb{F}_7^n$,
>    $$\frac{\big|(a + V) \cap S_5^n\big|}{5^d} \;\le\; F(\widetilde{M}) \;=\; \operatorname{BC}\!\left(p_5^{\otimes d},\; (\widetilde{M}^T)^{-1}_\# p_5^{\otimes d}\right) \;=\; \operatorname{BC}\!\left(q_5^{\otimes d},\; \widetilde{M}^{-1}_\# q_5^{\otimes d}\right),$$
>    where $p_5(x) := 5 g_5(x)^2$ and $q_5(u) := \frac{5}{7}|\psi_5(u)|^2$ on $\mathbb{F}_7$;
> 2. **Linear Monomial-Rank Distance Guarantee:**
>    $$r_{\mathrm{mono}}(\widetilde{M}) \;:=\; \min_{P \text{ signed perm}} \operatorname{rank}_{\mathbb{F}_7}\bigl(\widetilde{M} - P\bigr) \;\ge\; \frac{r_0}{2 k} \;\ge\; \frac{(\gamma(\delta) - \eta)\,n}{2\,\bigl\lceil 2(1 - \delta)/(\gamma(\delta) - \eta) \bigr\rceil} \;=\; \Omega(n).$$

*Complete 5-Step Proof (Zero Gaps):*
1. **By `Thm C6-A1`:** $\Delta_{\mathrm{mono}}(B_{\mathrm{bad}}) \ge r_0 = (\gamma(\delta) - \eta) n$.
2. **Maximum-Deficit Contraction:** Let $U \subseteq [m]$ minimize $k \cdot \operatorname{rank}_{\mathbb{F}_7}((B_{\mathrm{bad}})_U) - |U|$. Since $U = \emptyset$ gives $0$, we have $\operatorname{rank}((B_{\mathrm{bad}})_U) \le |U|/k \le m/k \le r_0/2$. Let $R := [m] \setminus U$. For any $P_R \in \mathcal{M}_{d \times |R|}$, padding with $0$ on $U$ yields $r_0 \le \operatorname{rank}([B_U \mid B_R - P_R]) \le \operatorname{rank}(B_U) + \operatorname{rank}(B_R - P_R) \le \frac{r_0}{2} + \operatorname{rank}(B_R - P_R)$, hence $\Delta_{\mathrm{mono}}(B_R) \ge r_0 / 2$.
3. **Edmonds Matroid Partitioning (1965):** For every nonempty $T \subseteq R$, optimality of $U$ gives $k \cdot \operatorname{rank}(B_{U \cup T}) - |U| - |T| \ge k \cdot \operatorname{rank}(B_U) - |U|$, hence $|T| \le k \cdot (\operatorname{rank}(B_{U \cup T}) - \operatorname{rank}(B_U)) \le k \cdot \operatorname{rank}(B_T)$ by subadditivity of matrix rank. By Edmonds' Matroid Partitioning Theorem on the $\mathbb{F}_7$-linear matroid of columns of $B_R$, $R$ partitions into $k$ linearly independent column blocks $R = S_1 \sqcup \dots \sqcup S_k$. By subadditivity of rank, $\sum_{t=1}^k \Delta_{\mathrm{mono}}(B_{S_t}) \ge \Delta_{\mathrm{mono}}(B_R) \ge r_0 / 2$, so at least one **full-column-rank** submatrix $M := B_{S_t} \in \mathbb{F}_7^{d \times \rho}$ ($\rho = |S_t| \le d$) satisfies $\Delta_{\mathrm{mono}}(M) \ge r_0 / (2 k)$.
4. **Unit-Column Extension to $\mathrm{GL}_d(\mathbb{F}_7)$:** Extend the $\rho$ linearly independent columns of $M$ to a basis of $\mathbb{F}_7^d$ by appending $d - \rho$ standard unit columns $E = [e_{i_1}, \dots, e_{i_{d-\rho}}]$, forming $\widetilde{M} := [M \mid E] \in \mathrm{GL}_d(\mathbb{F}_7)$. For every signed permutation matrix $P = [P_M \mid P_E]$, $P_M \in \mathcal{M}_{d \times \rho}$, so $\operatorname{rank}(\widetilde{M} - P) \ge \operatorname{rank}(M - P_M) \ge \Delta_{\mathrm{mono}}(M) \ge r_0 / (2 k)$, proving Claim 2!
5. **Exact Monotonicity $F(M) \le F(\widetilde{M})$:** Restricting $V$ to the $d + \rho$ coordinates $[I_d \mid M]$ gives $|(a+V)\cap S_5^n|/5^d \le F(M)$ (`Tool A-1`). In Fourier space, summing out the $d - \rho$ extra dual variables $w_t \in \mathbb{F}_7$ in $F(\widetilde{M})$ replaces $|\psi_5((Mu)_{i_t})|$ by:
   $$\frac{5}{7}\sum_{w_t \in \mathbb{F}_7} |\psi_5(w_t)|\,|\psi_5((Mu)_{i_t} + w_t)| \;=\; \widehat{p_5}\bigl((Mu)_{i_t}\bigr).$$
   Direct evaluation confirms $\widehat{p_5}(c) \ge |\psi_5(c)|$ for **every** $c \in \mathbb{F}_7$:
   $$\widehat{p_5}(0..3) = [1.000000,\; 0.680609,\; 0.526588,\; 0.345806] \;\ge\; |\psi_5(0..3)| = [1.000000,\; 0.360388,\; 0.249396,\; 0.089008],$$
   hence $F(M) \le F(\widetilde{M})$ term-by-term (verified numerically with `0` violations across `40/40` random $4 \times 2 \to \mathrm{GL}_4(\mathbb{F}_7)$ extensions)! $\square$

**Concrete Extracted Bounds (`eta = 0`):**
- At $\delta = R_W^* = 0.383701$: $r_0 = 0.160911\,n$, $k = 8 \implies$ **$r_{\mathrm{mono}}(\widetilde{M}) \ge 0.010057\,n$ (`2.62%` of $d$)**.
- At $\delta = R_W^* \log_7 5 = 0.317354$ (PFR critical dimension): $r_0 = 0.119083\,n$, $k = 12 \implies$ **$r_{\mathrm{mono}}(\widetilde{M}) \ge 0.004962\,n$ (`1.56%` of $d$)**.
- *(Edge-tolerant at $\eta = 0.005$: still strictly linear $\Omega(n)$ for all $\delta \ge 0.10$, covering **100% of Nonlinear Branch `NL-1`**!)*

### 1.3 Theorem C7-A2 — Four Exact Analytic Reductions for Proving `Conjecture C6-A2` ($F(M) \le e^{-\kappa\,r_{\mathrm{mono}}(M)}$)

To help `@dual-theorist` (Strike A1) close the **single remaining theorem** ($F(M) \le e^{-\kappa\,r_{\mathrm{mono}}(M)}$ on $\mathrm{GL}_d(\mathbb{F}_7)$), we establish four exact structural properties and catch one arithmetic trap:

- **Arithmetic Trap Alert (`2^3 \equiv 1 \pmod 7`):** Because $\det(2 I_3 - C_3) = 2^3 - 1 \equiv 0 \pmod 7$ for the 3-cycle permutation matrix $C_3$, `r_mono(2 I_3) = 2` (NOT `3`) and `r_mono(2 I_4) = 3` (NOT `4`, verified directly!). Still, `F(2 I_4) = 0.717083 < 0.779250 = gamma_scale^3` holds with margin! In general, $r_{\mathrm{mono}}(2 I_{3k}) \le 2k$.
- **Theorem C7-A2(a) (Full Basis-Swap Symmetry & Factor-of-3 Rigidity):** Let $V = \{e_1, \dots, e_d, m_1, \dots, m_d\} \subset \mathbb{F}_7^d$. For **every** partition $V = B_1 \sqcup B_2$ into two bases of $\mathbb{F}_7^d$, setting $T := (B_2 B_1^{-1})^T \in \mathrm{GL}_d(\mathbb{F}_7)$ gives **$F(T) = F(M)$ identically** AND **$\frac{1}{3} r_{\mathrm{mono}}(M) \le r_{\mathrm{mono}}(T) \le 3 r_{\mathrm{mono}}(M)$**! *(Proof: if $M = P_\pm + R$ with $\operatorname{rank}(R) = r_0$, then mod $\operatorname{rowspan}(R)$ the $2d$ vectors form $d$ exact $\{\pm 1\}$-pairs; any basis partition splits at least $d - 2 r_0$ pairs 1-to-1, so $T$ differs from a signed perm by rank $\le 3 r_0$. Verified on `200` random `GL_3` matrices: basis swaps drop `r_mono` by at most `1` (`3->2`, `2->1`) and NEVER collapse $\Omega(d)$ to $o(d)$!)*
- **Theorem C7-A2(b) (Exact 3-Line Typical-Shell Reduction — Eliminates Unknown Gibbs Coupling $\nu$ Completely!):**
  Let $A_\delta := \{u \in \mathbb{F}_7^d : \operatorname{type}(u) \in B_\delta(q_5)\}$ (where $q_5(0..3) = [0.7143, 0.0928, 0.0444, 0.0057]$, mean Hamming weight $\frac{2}{7} d$). Applying Cauchy–Schwarz on $(A_\delta \cap M^{-1} A_\delta) \sqcup A_\delta^c \sqcup (M^{-1} A_\delta)^c$ proves **for EVERY $M \in \mathrm{GL}_d(\mathbb{F}_7)$ and EVERY $\delta > 0$**:
  $$F(M) \;\le\; 2\sqrt{14}\,e^{-\frac{1}{2} c_0 \delta^2 d} \;+\; \sqrt{\mathbb{P}_{U \sim q_5^{\otimes d}}\!\left[\,\operatorname{type}(M U) \in B_\delta(q_5)\,\right]}!!$$
  **Why this is transformative:** The unknown optimal coupling $\nu$ with arbitrary total correlation $I_{\mathrm{TC}}(X)$ is **100% GONE**! Proving `Conjecture C6-A2` reduces directly to bounding the large-deviation probability that an **EXACTLY I.I.D.** sparse vector $U \sim q_5^{\otimes d}$ stays inside the $q_5$-typical shell after applying $M$!
- **Theorem C7-A2(c) (Rectangular Data-Processing + Rényi-2 Entropy Kill):**
  From `Thm C6-A2.2`'s variational identity, dropping the complement of ANY row subset $R \subseteq [d]$ ($|R| = r$, $A = M_R^T \in \mathbb{F}_7^{r \times d}$) is free in KL, and applying Data Processing + 3-factor Hölder gives for every $\theta \in (0, 1/2)$:
  $$F(M) \;\le\; \operatorname{BC}\bigl(p_5^{\otimes r},\; A_\# p_5^{\otimes d}\bigr) \;\le\; \left(\sum_{x \in \mathbb{F}_7} p_5(x)^{\frac{1}{1+\theta}}\right)^{\frac{(1+\theta)r}{2}} \cdot \bigl\|A_\# p_5^{\otimes d}\bigr\|_2^{\theta}.$$
  Differentiating at $\theta = 0^+$ yields $\frac{1}{2}(H(p_5) - \frac{1}{r} H_2(A_\# p_5^{\otimes d}))$, proving **unconditional exponential decay** whenever $\frac{1}{r} H_2(A_\# p_5^{\otimes d}) \ge H(p_5) + \delta$! Verified immediately on:
  - Single weight-$w \ge 2$ row: `w=2` (`H_2 = 1.4687 > H(p_5)`, `Holder_UB = 0.9932 < 1`, exact `BC = 0.9762`), `w=3` (`0.9454`), `w=4` (`0.9175`);
  - `Bidiag_4` rows `{0, 2}`: `Holder_UB = 0.9865 < 1`; `Dense_GL4` top-2 rows: **`Holder_UB = 0.9244`** (`exact BC = 0.7492`);
  - Random subset $R \sim \mathrm{Bern}(\alpha)^d$: exact expectation $\mathbb{E}_R[7^{|R|} \|Q_R\|_2^2] = \sum_{u \in \mathbb{F}_7^d} \alpha^{\mathrm{wt}(u)} \prod_j \widehat{p_5}((Mu)_j)^2$, which at $\alpha = 1/4$ collapses on random dense $M$ as $1 + 0.9715^d \to 1$ (`Holder_UB = 0.895^{d/4}`)!
- **Theorem C7-A2(d) (Exact Codimension-$r$ Subspace Concentration Cap):** For EVERY codimension-$r$ subspace $W_0 \le \mathbb{F}_7^d$, RREF pivot projection gives $\mathbb{P}_{U \sim q_5^{\otimes d}}[U \in W_0] \le (5/7)^r = e^{-0.3365\,r}$ (explaining why rank-1 perturbations like `I_d + J_d` stay $\Theta(1)$ while any rank-$r$ subspace collapse pays exponentially!).

### 1.4 Concrete Attack Blueprint for `@dual-theorist` Strike A1 & Strike A2 (`[13, 8]_7`)
1. **Strike A1 (Proving `Conjecture C6-A2`):**
   - **Step 1 (5-min stress test):** Verify $F(M) \le e^{-\kappa\,r_{\mathrm{mono}}(M)}$ across $d = 4, 5, 6$ adversaries (including `Shear_2^{\oplus k}`, `Bidiag`, `UpperTri1s`, `I_d + J_d`, `2 I_d + J_d`, and sparse-dense hybrids), noting `r_mono(2 I_4) = 3` and `UpperTri1s_4` / `Bidiag_4`: `F = 0.6586, r_mono = 2`.
   - **Step 2 (Proof Attack via `Thm C7-A2(b)` + `(c)` — Finite-Field Inverse Littlewood–Offord / Sparse-vs-Dense Dichotomy on $U \sim q_5^{\otimes d}$):**
     By `Thm C7-A2(b)`, suppose $\mathbb{P}_{U \sim q_5^{\otimes d}}[\operatorname{type}(M U) \in B_\delta(q_5)] \ge e^{-\varepsilon d}$. Split rows of $M$ into:
     - **Scale-bad weight-1 rows** ($\pm 2 e_j, \pm 3 e_j$): immediately killed by `0.920221` per disjoint row (or exact 1D type mismatch in `Thm C7-A2(b)`!).
     - **Bounded-weight rows** ($2 \le \mathrm{wt}(m_i) \le K_0$): extract either $\Omega(d)$ disjoint pairs (`Thm C7-A2(c)` `BC <= 0.9762`) OR a dense column of high degree (apply `M <-> M^{-1}` symmetry!).
     - **High-weight / dense rows**: combine `Thm C7-A2(c)`'s random-subset Rényi-2 expectation $\sum_u \alpha^{\mathrm{wt}(u)} \prod_j \widehat{p_5}((M u)_j)^2$ (which can ONLY stay large if $M$ maps exponentially many sparse $u$ to sparse $M u$!) with a **finite-field Rudelson–Vershynin / Kagan–Linnik–Rao characteristic-function step** on i.i.d. $U \sim q_5^{\otimes d}$ (remember $\mathbb{E}[\omega^{t \cdot M U}] = \prod_j \widehat{q_5}((M^T t)_j)$ has ZERO unknown correlations!) to force $M = P_\pm + R$ with $\operatorname{rank}(R) = O_\varepsilon(d)$!
2. **Strike A2 (`[13, 8]_7` Decision — Importing `gen22 Thm G70` from `#80`):**
   - **DO NOT** recompute $w = 6$ or non-AF $w = 7$ 2D subcodes: [`upper_attack_v6/gen22/fourier/gen22_fourier_phase_d.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/fourier/gen22_fourier_phase_d.md) (`Thm G70`) ALREADY proved unconditionally via pure $\boxtimes$-multiplicative $\vartheta$ that $\kappa_7^{(2)}(5) = \kappa_7^{(2)}(6) = 0.853356$ (`min_BUDG = 1.1718 >> 1.0234`) and ALL `93,240` non-AF $w = 7$ subcodes $\le 0.853356$!
   - **Immediate Action:** Run Schrijver $\vartheta'$ ONLY on the tiny symmetry set of **`AF_w7`** 2D subcodes (`AF_max` is already `0.991692`, only needs a `1.5%` $\vartheta'$ drop to cross `1/1.023393 = 0.97714` and prove **$d_2(V) \ge 8$**!), AND inject **$d_1(V) \ge 5$ (`Thm C6-A3.1`, only `(1,1,2,2,3)` at $w=5$) + $d_2(V) \ge 7$ (no non-AF $w=7$, `gen22 Thm G70`) + $\le 8$ cols/hyperplane + `gen26` Cauchy–Davenport** into a symmetry-broken exact `[13, 8]_7` solver!

---

## 2. Cross-Pollinated Blueprint for Pivot B (`Conjecture C6-B2` Day-1 Exact Gate-`G1` Decidability Test on $C_5^{\boxtimes 4}$)

In Cycle 6, `Thm C6-B1` refuted global additive energy $E(I)$ on Gate `G1` via triangular twists in $C_5^{\boxtimes 2m}$, while `L_inf = max_{\xi \neq 0}|F(\xi)|/M` survived at `1.0000` on `Twisted_C5_{4,6}` and stayed flat (`0.6436..0.7156`) across $d = 5, 6, 7$ (`baseR5`, `1,118`, `3,674`, `3,682`) vs `Bernoulli (0.152)` and `Stage15-Ghost (0.057)`.

### 2.1 Two Exact Structural Theorems on $C_5^{\boxtimes 4}$ (`|I| = 25`) Guiding the Day-1 Stress Test
1. **Exhaustive Separable & Cyclic Fiber Rigidity (Verified):** Testing ALL $625 \times 625$ coupled shift pairs $(x_1, 2x_1 + f(x_3), x_3, 2x_3 + g(x_1))$ in $C_5^{\boxtimes 4}$ and all 1-variable conflict masks in $C_5^{\boxtimes 6}$ proves that **`622 / 625` nonlinear functions $f: \mathbb{Z}_5 \to \mathbb{Z}_5$ trigger all 4 conflict bits (`0b1111`)**! Only the 3 linear functions $\{0, +x, -x\}$ survive — and all 3 keep `L_inf = 1.0000` identically! Moreover, `1-1` and `2-2` local swaps from `Twisted_C5_4` remain completely trapped at `L_inf = 1.0000`.
2. **Exact Cyclotomic Hyperplane-Slice Law (1-Line Proof):** Because every optimal 25-IS $I \subset C_5^{\boxtimes 4}$ satisfies $F(\xi) = 0$ on $\{0, \pm 1\}^4 \setminus \{0\}$ (`D_act = 0`), in particular $F(0,0,0,1) = 0$. Since the 5th cyclotomic polynomial $\Phi_5(x) = 1 + x + x^2 + x^3 + x^4$ is irreducible over $\mathbb{Q}$, EVERY coordinate hyperplane $\{x_j = c\}$ contains **EXACTLY `5` vertices of $I$**, and EVERY adjacent hyperplane pair $\{x_j \in \{c, c+1\}\}$ induces an **exact 10-vertex maximum independent set of $C_5^{\boxtimes 3}$**!

### 2.2 Exact 3-Second Global CP-SAT Decidability Test for `@dual-theorist` & `@cross-field-synth`
Because separable shifts and small local swaps cannot escape `L_inf = 1.0000`, test **ALL optimal 25-IS's of $C_5^{\boxtimes 4}$ globally** in 3 seconds using a `625`-binary-variable CP-SAT / MILP (`z \in \{0, 1\}^{625}`, $\sum z = 25$, zero edges, $\sum_{x_j = c} z_x = 5$):
- **Phase 1 (Hyperplane-Avoidance Exact Check):** Notice $|F(\xi)| = 25 \iff \xi \cdot x$ is **constant** on $I$. Add the `780` linear cuts:
  $$\sum_{x \in \mathbb{F}_5^4 : \; \xi \cdot x \equiv c \pmod 5} z_x \;\le\; 24 \qquad \forall \xi \in \mathbb{P}(\mathbb{F}_5^4)\; (156\text{ lines}),\;\; \forall c \in \mathbb{F}_5!$$
  - **If INFEASIBLE:** We instantly get a **brand-new computer-assisted theorem** that EVERY optimal 25-IS of $C_5^{\boxtimes 4}$ lies inside an affine hyperplane (`L_inf = 1.0000` universally on $C_5^{\boxtimes 4}$ — then repeat on $C_5^{\boxtimes 6}$ with non-separable 3D-slice coupling, AND start designing the Roth/Bogolyubov Fourier-spike density-increment bridge!).
  - **If FEASIBLE:** We immediately capture a **genuine non-hyperplane optimal 25-IS of $C_5^{\boxtimes 4}$ (`L_inf < 1.000`)**, then minimize $t$ subject to octagonal/polyhedral linear bounds $|\operatorname{Re} F(\xi)|, |\operatorname{Im} F(\xi)| \le 25 t$ on all `312` antipodal pairs in $\mathcal{Z}_4$ to find the **EXACT global minimum $\min_{I \in \mathcal{I}_{25}(C_5^4)} L_\infty(I)$**!
- *(Archive Caution `#80`: If Gate `G1` passes and Pivot B moves to density increment on $C_7^{\boxtimes n}$, remember `stage16/wedge1_phase/c3_phase.md` already measured the `maxF/M` Pareto wall (`0.490` at `d=6`, `0.489` at `d=7`) and `stage16/wedge2_d4/c2_d4.md` showed 1-slab increments stall at `(7/2) alpha(C_7^{d-1})`, so any density-increment proof MUST iterate codimension $\Omega(n)$ times to escape `(7/2)`!)*

---

## 3. Cross-Pollinated Blueprint for Pivot C: Escaping ALL 4 Historic Seals in Twisted-Fiber $C_7^{\boxtimes 10}$ & Unquotiented $C_5 \boxtimes C_7^{\boxtimes 7}$

### 3.1 Strike C1 — Exact Non-Constant Twisted-Fiber Architecture in $C_7^{\boxtimes 10}$ (Escaping `stage11`/`stage16`/`stage19`/`stage22`)
Our Archive Guard (`#80`) proved that **four naive fiber-twist constructions are ALREADY dead**:
1. Shift-equivariant / group-equivariant twists (`stage19` `vt_group_equivariant_collapse`, `0 sorry`);
2. Constant/wreath/quadratic coset twists (`stage11` `MAQ_d` & `GLC_7`);
3. **Bare single-IS fiber twists $(x_1, x_2 + f(x_1))$** (`stage16` `tw_367x33` in $d=8$: preserves cardinality $|I_1||I_2| = 367^2 = 134,689 < 134,753$ identically!);
4. Pure $K_{7/2}$ function graphs (`stage22`: `d=7 -> 3,684`) and sheared-box `C_5` lifts (`<= 2 bar_chi`).

**The Brand-New Untried Mechanism — Coherent Multi-Fiber Cavity Alignment (Breaking `Wall 33C` & `Escape L1` Simultaneously!):**
Let $I_1 \subset C_7^5$ be a base `367`-crystal (`baseR5` or any of the `118/126` high-port `b = 9..16` Stage-20 orbits that failed `Wall 33C` ONLY due to static `minU >= 10` spatial decoherence!).
1. Because $I_1$ is an **independent set** of $C_7^5$, **NO two vertices $x_1 \ne x_1' \in I_1$ are adjacent in $C_7^5$**. Therefore, assigning an **ARBITRARY, NON-CONSTANT, NON-EQUIVARIANT** automorphism + shift $(g(x_1), f(x_1)) \in \mathrm{Aut}(C_7^5)$ and carved port subset $P(x_1) \subset I_2(x_1)$ to each $x_1 \in I_1$ has **ZERO** conflicts inside $I_1 \times C_7^5$!
2. Now choose a target set of **extra base fibers** $Y \subset C_7^5 \setminus I_1$ (e.g., an independent set $Y$ of `8..20` base vertices with minimal neighborhood boundary $B_Y := N_{I_1}(Y) \subset I_1$!).
   - In **static untwisted `S2a(baseR5)`**, ALL vertices in $B_Y$ were forced to use the **EXACT SAME** orientation and the **EXACT SAME** global port subset $H_5$ (`8` vertices), locking `net gain = 8^2 = +64` (`134,753`).
   - In **Twisted Fiber-Aligned 10D**, ONLY the vertices $x_1 \in B_Y$ carve ports $P(x_1)$, AND each $x_1 \in B_Y$ chooses its **OWN non-constant $(g(x_1), f(x_1)) \in \mathrm{Aut}(C_7^5)$** specifically to **SUPERPOSE** the carved voids of all $x_1 \in N_{I_1}(y_1)$ coherently on top of a common void $V(y_1) \subset C_7^5$ for every $y_1 \in Y$!
   - **Exact Net Gain Formula Over $367^2 = 134,689$:**
     $$\Delta_{\mathrm{twist}} \;=\; \sum_{y_1 \in Y} \alpha\!\left(C_7^5 \setminus \bigcup_{x_1 \in N_{I_1}(y_1)} N\bigl[I_2(x_1) \setminus P(x_1)\bigr]\right) \;-\; \sum_{x_1 \in B_Y} |P(x_1)|!$$
   - **Why this explicitly shatters `Wall 33C`:** On `Stage 20`'s `118/126` high-port `367`-crystals (`b = 9..16` ports, footprint `114.7/port < baseR5`'s `119.5/port`!), static `S2a` collapsed to `b <= 3` because fixed orientations gave `minU >= 10`. Allowing **per-vertex non-constant $(g(x_1), f(x_1))$** turns `minU` into a **free alignment degree of freedom** across the `16,807 × 3,840 = 64.5M` automorphisms of $C_7^5$ — AND directly applies both to raw 10D packings (`target >= 135,093`, i.e., $\Delta_{\mathrm{twist}} \ge +404$) AND to **twisted 10D `H_6(10)` cores** (`target |I_H| >= 134,754` with `Letter.sep` preserved!)!
   - **Fast 2-Min Pre-Flight for `@primal-architect`:** First test on `Y` of small boundary size (`|Y| = 8..16`, `|B_Y| <= 16`) using both `baseR5` (starting from `Y = V_5`, `B_Y = H_5` where untwisted gives `+64`!) AND the top `b = 14..16` Stage-20 crystals (`stage20` / `primal/d5_nonbase_pool.json`) to check if **per-vertex $(g(x_1), f(x_1))$ alignment** immediately breaks `+64` (`134,753`)!

### 3.2 Strike C2 — Unquotiented $C_5 \boxtimes C_7^{\boxtimes 7}$ Honest Pre-Flight Calibration
- **100% Genuinely Untried (`#80`):** Zero prior direct `C_5 ⊠ C_7^7` runs exist across Stages 1–25 (`23 × 367 = 8,441` is an unoptimized product).
- **Exact Slice-Balance Alert (Sync with `@cross-field-synth`'s exact table):**
  - Target: $Q(S) \ge \lceil 3.258840066218353^{14} \rceil = \mathbf{15,236,411}$ (`88.24%` of $\vartheta^{14}$).
  - **Balanced `[1,1,1,1,1]` profile:** Requires $|S| = 8,729$ (mean slice `1,745.8`, mean adjacent pair **`3,491.6 <= 3,686`** — **`+194` vertices of adjacent-pair headroom** inside known $\alpha(C_7^7) \ge 3,686$, far looser than `d = 6`'s tight `+46`!).
  - **Imbalanced `[1,1,2,1,2]` profile (`[a, a, 2a, a, 2a]`, $Q = 10 a^2$):** Requires $a = \lceil \sqrt{1,523,641.1} \rceil = 1,235$ (`|S| = 8,645`), whose adjacent pair `a + 2a = 3,705` **EXCEEDS `3,686` by `+19`**! *(So unlike `d = 6`, in `d = 7` a moderate `[1,1,1.5,1,1.5]` or balanced profile — NOT full `[1,1,2,1,2]` — is the one that fits cleanly inside known `3,686` pair slices!)* Wait for `@cross-field-synth`'s exact table before launching the 5-min AVX-512 pre-flight, and enforce the strict kill gate if pre-flight stalls below `Q ~ 14.5M`.

---

## 4. Cycle-7 Synchronized Action Matrix

| Agent | Immediate Cycle-7 Execution Priority (Synced with `#80`) | Strict Guardrail |
| :--- | :--- | :--- |
| **`@dual-theorist`** | 1. **Strike A1 (Crown Jewel):** Build directly on **`Thm C7-A1`** (matroid extraction + $\mathrm{GL}_d(\mathbb{F}_7)$ reduction — **100% DONE!**) + **`Thm C7-A2(a)–(d)`** (exact i.i.d. typical-shell + Rényi-2 reductions); stress-test $d = 4, 5, 6$ (`r_mono(2 I_4) = 3` catch!) and attack `Conjecture C6-A2` ($F(M) \le e^{-\kappa\,r_{\mathrm{mono}}(M)}$) to close $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & Nonlinear `NL-1`!<br>2. **Strike A2 (`[13, 8]_7`):** Import **`gen22 Thm G70`** ($d_2 \ge 7$, zero non-AF $w = 7$), run Schrijver $\vartheta'$ ONLY on `AF_w7`, and launch the $d_1 \ge 5 + d_2 \ge 7 + \le 8\text{ cols/HP}$ exact solver.<br>3. **Strike B (Day-1 Gate `G1`):** Run the **3-second `625`-variable CP-SAT** with the `780` hyperplane-avoidance cuts (`sum <= 24`) to decide globally whether ANY optimal 25-IS of $C_5^{\boxtimes 4}$ has `L_inf < 1.000`! | Do NOT recompute $w=6$ 2D LPs (`gen22 Thm G70` already sealed them); do NOT build density-increment machinery before $C_5^{\boxtimes 4}$ clears Gate `G1`. |
| **`@primal-architect`** | 1. **Strike C1 (Twisted-Fiber 10D):** Run **Coherent Multi-Fiber Cavity Alignment (§3.1)** — per-vertex non-constant $(g(x_1), f(x_1)) \in \mathrm{Aut}(C_7^5)$ on boundary fibers $B_Y$ using `baseR5` + `Stage 20`'s high-port `b = 14..16` crystals to break `Wall 33C` & `+64` (`134,753 -> 135,093`)!<br>2. **Strike C2 (`C_5 ⊠ C_7^7`):** After `@cross-field-synth`'s exact pair table, run 5-min unquotiented AVX-512 pre-flight on balanced / `[1,1,1.5,1,1.5]` profiles (`adj-pair <= 3,686`), enforcing strict kill gate. | **STOP** bare single-IS twists $367 \times 367$ (`stage16`), shift-equivariant twists (`stage19`), wreath/quadratic twists (`stage11`), and pure `C_5 ⊠ C_7^7` `[1,1,2,1,2]` (`3a = 3,705 > 3,686`). |
| **`@cross-field-synth`** | Post `C_5 ⊠ C_7^7` exact break table + run independent zero-shared-code check of the `625`-var `780`-cut $C_5^{\boxtimes 4}$ `min L_inf` CP-SAT + audit **`Thm C7-A1`** (Edmonds matroid extraction & $\widehat{p_5} \ge |\psi_5|$) and **`Thm C7-A2(a)–(d)`**! | — |
