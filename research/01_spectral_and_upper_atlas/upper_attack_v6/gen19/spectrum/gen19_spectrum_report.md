# Generation 19 Phase A — Track Spectrum Proposal & Verified Theorems

**Standalone Verification Script:** [`verify_gen19_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/spectrum/verify_gen19_spectrum.py) (**`2.34s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/redteam imports).  
**Zero Duplication:** Respects all sealed barriers in `PRIOR_BARRIERS_INDEX.md` §§1–23 (`B1–B15`, `S37–S56`, `W20–W26`, `G35–G57`).

---

## 1. Theorem S57 (`Weapon B` Breakthrough — Optimal $S_4$-Symmetric 1D PSD Dominators $D_1^{(5)}, D_1^{(7)} \ge |T_a|$, First Strictly Nonnegative Zero-Clipping `Las_2^+` High-Weight Closure on $C_7^{\boxtimes n}$, & New Analytic $C_5^{\boxtimes n}$ Record)

### 1.1 Motivation: Absolute Value Outside vs. Inside the Vertex Sum
In Gen 18 (`Thm S53(b)'`, `Thm S55`), replacing $T_a(S) = \sum_x \prod_{i=0}^3 a_n(x - v_i)$ by $T_a + T_{|a|}$ (with $T_{|a|} = \sum_x \prod_{i=0}^3 |a_n(x - v_i)|$) achieved zero-clipping `Las_2^+` high-weight closure on $C_5^{\boxtimes n}$ (`worst_gm = 0.98550 < 1`) but **failed on $C_7^{\boxtimes n}$** (`worst_gm = 1.75831 > 1`) because moving $|\cdot|$ *inside* the sum throws away massive sign cancellations in $T_{a_7}(S)$.

Instead, observe that for **any** 1D $S_4$- and $D_p$-invariant tensor $D_1 : \mathbb{Z}_p^4 \to \mathbb{R}_{\ge 0}$ satisfying:
1. **Pointwise 1D dominance:** $D_1(S_1) \ge |T_{a_p}(S_1)|$ for every 1D 4-tuple $S_1 \in \mathbb{Z}_p^4$, and
2. **1D Fourier PSD:** $\widehat{D_1}(c) \succeq 0$ for every frequency $c \in \{0, \dots, (p-1)/2\}$,

the $n$-fold Kronecker product $D_1^{\otimes n}$ automatically satisfies:
- $\bigl|T_a(S)\bigr| = \prod_{k=1}^n |T_{a_p}(S_k)| \le \prod_{k=1}^n D_1(S_k) = D_1^{\otimes n}(S)$ for every $S \in \mathbb{Z}_p^{4n}$ and every $n \ge 1$,
- $D_1^{\otimes n}$ is 100% $S_4$-symmetric, and
- its unmasked Fourier block $\widehat{D_1^{\otimes n}}(\chi) = \bigotimes_{k=1}^n \widehat{D_1}(\chi_k) \succeq 0$ is **strictly PSD** in every block $\chi \in \mathbb{Z}_p^n$.

Because $S_4 \times D_p$ acts on $\mathbb{Z}_p^4$ with only **`10` orbits** on $C_5$ and **`20` orbits** on $C_7$, minimizing the 15-mask contraction rate over the entire cone $\{D_1 \ge |T_{a_p}|,\; \widehat{D_1}(c) \succeq 0\}$ is an **exact small convex SDP**.

### 1.2 Theorem S57(a)–(c) (Verified in `verify_gen19_spectrum.py` Part 1)
- **(a) First 100% Strictly Nonnegative Zero-Clipping `Las_2^+` High-Weight Closure on $C_7^{\boxtimes n}$:**
  Solving the 20-orbit convex SDP on $C_7$ yields an explicit $S_4$-symmetric PSD dominator $D_1^{(7)} \ge |T_{a_7}|$ (`min_psd >= -1.23e-16`, `min(D - |T_a|) >= 0`; shifting by $+10^{-6}$ makes both strictly positive with identical 5-digit rate) whose 15 `E`-masks **shatter Gen 18's `T_{|a|}` barrier (`1.75831 > 1`) by `2.04x`**:
  $$\max_{s \in \{1,\dots,15\}} \mathrm{gm}_s(q_{\mathrm{unif}};\, \mathbf{1}_{\mathcal{I}_4} D_1^{(7)}) \;=\; \mathbf{0.86103 \;<\; 1} \qquad (\text{worst svs } [1.2078, 1.0062, 0.7942, 0.6745],\; \text{Chernoff } 0.93393^n).$$
  Since every non-edge $e$ of $C_7^{\boxtimes n}$ obeys $a_n(e) \ge a_7(2) = -0.69202147$, the outer-matched factor obeys the exact **$n$-independent** bound $0 < \prod_{e \in K_4}(1 - a_n(e)) \le (1 - a_7(2))^6 =: C_{\mathrm{dom}} = \mathbf{23.46582}$ on $\mathcal{I}_4(C_7^{\boxtimes n})$. Defining
  $$y_4^{\mathrm{NN}, 7}(S) \;:=\; P_{\mathrm{clean}}(a) \;+\; \frac{c}{1-\beta}\Bigl(T_a(S)\prod_{e \in K_4}(1 - a_n(e)) \;+\; C_{\mathrm{dom}}\,\mathbf{1}_{\mathcal{I}_4}(S)\,D_1^{(7)\otimes n}(S)\Bigr),$$
  we obtain:
  1. $y_4^{\mathrm{NN}, 7}(S) \ge P_{\mathrm{clean}}(a) \ge +0.001301 > 0$ **for ALL $S \in \mathcal{I}_4(C_7^{\boxtimes n})$ and ALL $n \ge 1$ (`ZERO` clipping!)**,
  2. For every $\delta > \delta_{\mathrm{crit}}(C_7) = 0.026246$ (`97.375%` of $\vartheta(C_7)$, $\beta_n = (1-\delta)^n$), all `210 + 15 = 225` 1D-Kronecker error terms decay exponentially on $q_{\mathrm{unif}}$, closing **`1 - e^{-\Omega(n)}` of ALL $7^n$ blocks for true nonnegative `Las_2^+`** (and at $\delta = 0, \beta_n = 1/n$ on the positive-measure interior polytope $\mathcal{R}_7^{(0)}$).
  3. **Direct FULL $C_7^{\boxtimes 3}$ verification (`beta = 0.20`):** `min_y4/(P_un c^3) = +0.021074 > +0.001301` (`0` clipped valid 4-tuples!), and high-weight blocks `(2,3,3) = +2.0023e-4 > 0`, `(3,3,3) = +1.9810e-4 > 0`.

- **(b) `1.52x` Acceleration on $C_5^{\boxtimes n}$ & New Zero-Clipping Analytic All-$n$ `Las_2^+(C_5^{\boxtimes n})` Record (`2.114048`):**
  1. On $C_5^{\boxtimes n}$, the 10-orbit SDP dominator $D_1^{(5)} \ge |T_{a_5}|$ slashes `1_{I_4}*T_{|a|}` from `0.98550` down to **`0.64928 < 1`** (`svs = [1.0483, 0.7468, 0.4443]`, Chernoff `0.66816^n`).
  2. Optimizing $D_1^{(5)}$ over ALL `60` `(outer, inner)` `a`-mask terms across ALL $c \in \{0, 1, 2\}$ yields global maximum singular value **`1.148609`** (vs `T_a * prod_6(1-a)` max `1.0768`). Using the zero-clipping moment $y_4(S) := y_4^{\mathrm{prod}}(S) + \frac{c}{1-\beta}(T_a(S) + D_1^{(5)\otimes n}(S))\prod_{e \in K_4}(1 - a_n(e)) \ge y_4^{\mathrm{prod}}(S) > 0$ (no `P_clean`, no `E`-masking!), Stage-1 scales as $(1-\delta)^3 \cdot 1.148609$ (requiring $1 - \delta \le 0.954866$) while Stage-2 (all 10 degree-4,5,6 monomials of $y_4^{\mathrm{prod}}$, max $\Lambda_2(C_5) = 1.118769$) scales as $(1-\delta)^2 \cdot 1.118769$ (requiring $1 - \delta \le 0.945431$). Thus Stage-2 strictly dominates, lifting our analytic all-$n$ `Las_2^+(C_5^{\boxtimes n})` lower bound from `2.017900` (`Thm S52(b)`) to:
     $$\liminf_{n \to \infty} \mathrm{Las}_2^+\bigl(C_5^{\boxtimes n}\bigr)^{1/n} \;\ge\; \Lambda_2(C_5)^{-1/2}\,\sqrt{5} \;=\; \mathbf{2.114048} \qquad (\mathbf{94.54\%}\text{ of }\sqrt{5},\; +4.76\%\text{ over Thm S52(b)}!).$$

- **(c) Honest `Q_C4` Negative Check:** Testing the zero-`E`-masking polynomial $Q_{C_4}(a) = \prod_6(1-a)(1 - C_4(a))$ on $C_7^{\boxtimes n}$ confirms 64-corner positivity (`+0.016865 > 0`), but its $a_7(e)^2$ terms destroy oscillating-sign cancellation (`worst_gm = 1.253352 > 1`), confirming that `P_clean(a)` remains optimal among degree-4 annihilation polynomials.

---

## 2. Theorem S58 — Exact 5-Line Principal-Submatrix Supermultiplicativity of `Las_2^+` Under $\boxtimes$

**Theorem S58(a) (Supermultiplicativity).** For **any** two finite graphs $G, H$,
$$\mathrm{Las}_2^+(G \boxtimes H) \;\ge\; \mathrm{Las}_2^+(G)\,\mathrm{Las}_2^+(H).$$
*Proof (5 lines).* Let $y_G, y_H \ge 0$ be optimal `Las_2^+` moment vectors on $G, H$ with PSD moment matrices $M_2(y_G), M_2(y_H) \succeq 0$. For every independent set $S \subseteq V(G \boxtimes H)$ with $|S| \le 4$, let $\pi_G(S) \subseteq V(G)$ and $\pi_H(S) \subseteq V(H)$ denote its coordinate projections, and define $y_{G \boxtimes H}(S) := y_G(\pi_G(S))\,y_H(\pi_H(S)) \ge 0$ (taking $0$ if $\pi_G(S) \notin \mathcal{I}(G)$ or $\pi_H(S) \notin \mathcal{I}(H)$). Because every set $S$ with $\pi_G(S) \in \mathcal{I}(G)$ and $\pi_H(S) \in \mathcal{I}(H)$ is independent in $G \boxtimes H$ (including pairs $\{(u,v_1),(u,v_2)\}$ with $v_1 \not\sim_H v_2$, which project to $\{u\} \times \{v_1,v_2\}$), the map $I \mapsto (\pi_G(I), \pi_H(I))$ embeds the row indices of $M_2(y_{G \boxtimes H})$ (where $\pi_G(I) \in \mathcal{I}_{\le 2}(G)$ and $\pi_H(I) \in \mathcal{I}_{\le 2}(H)$) as an exact **principal submatrix** of $M_2(y_G) \otimes M_2(y_H) \succeq 0$ (with zero rows/cols on all remaining indices). Hence $M_2(y_{G \boxtimes H}) \succeq 0$, $y_{G \boxtimes H}(\emptyset) = 1$, and $\sum_{(u,v)} y_{G \boxtimes H}(\{(u,v)\}) = \mathrm{Las}_2^+(G)\,\mathrm{Las}_2^+(H)$. $\square$

**Theorem S58(b) (Verified Lift & Immediate Unconditional All-$n$ Floors).**
- Explicitly verified on the full $226 \times 226$ moment matrix of $C_5 \boxtimes C_5$ (`min_eig = -1.763e-7`, `min_entry = 0.0`, `obj = 4.000001 == 2^2`).
- Combining `Thm S58(a)` with exact `Las_2^+(C_7^{\boxtimes 2}) = 10.00871277` (`Thm S54(c)`) and exact `Las_2^+(C_5^{\boxtimes 3}) = 10.43280162` (`G18-S2(2)`) immediately certifies the **unconditional all-$n$ asymptotic lower bounds**:
  $$\lim_{n \to \infty} \mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} \;\ge\; 10.00871277^{1/2} \;=\; \mathbf{3.16365497} \;\;(\mathbf{95.36\%}\text{ of }\vartheta(C_7)),$$
  $$\lim_{n \to \infty} \mathrm{Las}_2^+(C_5^{\boxtimes n})^{1/n} \;\ge\; 10.43280162^{1/3} \;=\; \mathbf{2.18507819} \;\;(\mathbf{97.72\%}\text{ of }\sqrt{5}).$$

---

## 3. Theorem S59 (`Weapon A` + `Weapon B` Structural Classification — Trace Conservation, Linear-Cutoff $y_2$ Ceiling, & Exponential Convergence of $\mathcal{M}_{\mathcal{I}_4}^{(n)} \to I$)

1. **(a) Universal Trace-Conservation Obstruction Against ALL Fixed-Block Product Cumulants $K_b^{\otimes (n/b)}$:**
   For **any** fixed block size $b \ge 1$ and **any** (signed or nonnegative, $S_4$-symmetric or not) 4-point cumulant $K_b$ supported on $\mathcal{I}_4(C_p^{\boxtimes b})$, because $(0, r_i, 0, r_i) \notin \mathcal{I}_4(C_p^{\boxtimes b})$ and the diagonal half-angle phase is $1$,
   $$\frac{1}{p^b} \sum_{\chi \in \mathbb{Z}_p^b} \widehat{K_b}(\chi)_{i,i} \;=\; K_b(0, r_i, 0, r_i) \;=\; 0 \quad \implies \quad \sum_{\chi \in \mathbb{Z}_p^b} \mathrm{Tr}\bigl(\widehat{K_b}(\chi)\bigr) \;\equiv\; 0.$$
   (Directly verified on random $K_2 > 0$ on $\mathcal{I}_4(C_5^{\boxtimes 2})$: $\sum_\chi \mathrm{Tr} = -4.97\times 10^{-14}$, $\min_\chi \mathrm{Tr} = -36.594 < 0$.) Consequently, any $K_b$ with $\lambda_{\max}(\widehat{K_b}(0)) = \lambda_0 > 1$ necessarily has some $\chi^* \neq 0$ with $\lambda_{\min}(\widehat{K_b}(\chi^*)) = -\eta < 0$, causing mixed blocks $\chi = (0^{m-1}, \chi^*)$ of $K_b^{\otimes m}$ to diverge negatively as $-\eta \lambda_0^{m-1} \to -\infty$. *(Similarly, direct optimization of 1D two-regime kernels on $C_5$ saturates at `1.01516` (`m1`) / `1.08983` ($S_4$-sym), never crossing `< 1`.)* Therefore, any $\delta = 0$ fixed-$y_2$ low-weight rescue **must** be a globally coupled non-product cumulant localized to $\Omega_{\mathrm{low}}$.

2. **(b) Exact Linear-Cutoff $y_2$-Damping Ceiling (`Weapon B` Diagnosis):**
   In `M_deg4(E)(0)`, the top eigenvector $u_+(0)$ places `96.20%` of its squared mass on edges $\{0, \pm 1\}$ (`u_0^2 = [0.5933, 0.1844, 0.0190, ...]`), and on $C_7$ satisfies **$u_+(0)[\pm 3] \equiv 0$ identically** — so forbidding $k_3(r) = 0$ on $C_7^{\boxtimes n}$ annihilates $M_{\mathrm{deg4}}(E)$ **identically to zero** on every block! However, exact $B_d$-invariant Schrijver $\vartheta^+$ LPs prove that hard-zeroing $y_2$ on any linear non-edge band drops $\vartheta^+$ exponentially:
   - Forbidding $k_3(r) = 0$ on $C_7^{\boxtimes d}$ ($d = 1..5$): $\vartheta^+(G_d)^{1/d} \equiv \vartheta(C_7^c) = \mathbf{2.109916}$ (exact!).
   - Forbidding $k_2(r) < m$ on $C_5^{\boxtimes d}$ ($d = 2..6$): $\vartheta^+(G_d) \equiv (\sqrt{5})^{d - m + 1}$ (exact clique drop $\vartheta^{-\tau}$ for $m = \tau d$!).
   Thus `G18-S2(2)`'s `6.8x` `[0,0,2]` $y_2$-suppression on $C_5^{\boxtimes 3}$ is a finite-$d$ $I_{10}$-shadow, and any all-$n$ $y_2$-deformation must be soft/non-hard-zeroing.

3. **(c) Exponential Convergence of the Exact Gauge-Invariant Rank-1 $\mathbf{1}_{\mathcal{I}_4}$-Masking Operator $\mathcal{M}_{\mathcal{I}_4}^{(n)} \to I_{p^n}$ (`Weapon A` Breakthrough!):**
   Working in the canonical odd-$p$ half-angle gauge $\mathrm{inv}_2 = (p+1)/2$, let $K_s \in \mathbb{R}^{p \times p}$ ($s \in \{1,\dots,15\}$) be the 1D rank-1 projection matrix $K_s[c', c] := \langle u_+(c'),\, B_s(k^{v,c})\, u_+(c')\rangle$ on $\mathrm{span}\{\mathbf{u}_+(\chi)\mathbf{u}_+(\chi)^\top\}$. Then for **every** $s \in \{1, \dots, 15\}$:
   - $K_s$ is **exact real symmetric** (`sym_err <= 1.1e-16`), and
   - **strictly contractive in operator norm:**
     $$\max_{s \in \{1,\dots,15\}} \|K_s\|_{\mathrm{op}} \;=\; \begin{cases} \mathbf{0.982311 \;<\; 1} & (C_5), \\ \mathbf{0.982168 \;<\; 1} & (C_7), \end{cases} \qquad \max_{s \in \{1,\dots,15\}} \frac{(K_s \boldsymbol{\lambda}_+)_0}{\lambda_+(0)} \;=\; \begin{cases} \mathbf{0.97349 \;<\; 1} & (C_5), \\ \mathbf{0.97359 \;<\; 1} & (C_7). \end{cases}$$
   Consequently, the exact $n$-dimensional masking operator $\mathcal{M}_{\mathcal{I}_4}^{(n)} = I_{p^n} + \sum_{s=1}^{15}(-1)^{|s|} K_s^{\otimes n}$ satisfies
   $$\bigl\|\mathcal{M}_{\mathcal{I}_4}^{(n)} - I_{p^n}\bigr\|_{\mathrm{op}} \;\le\; 15 \cdot (0.982311)^n \;\xrightarrow{n \to \infty}\; 0,$$
   guaranteeing **exact Neumann invertibility** $\bigl(\mathcal{M}_{\mathcal{I}_4}^{(n)}\bigr)^{-1}$ for ALL $n \ge 152$ ($C_5$) / $n \ge 151$ ($C_7$), and explaining why small-$n$ experiments ($n \le 6$, where $4 \cdot 0.9735^5 = 3.50 > 1$) exhibit apparent negative 1-step gain while large-$n$ asymptotics converge to $1 - e^{-\Omega(n)}$!

---

## 4. Concrete Computational Specs for `@oracle-coder` (Gen 19 Phase B)

### Spec `G19-S1` — Exact `Aut(C_7^{\boxtimes 3})`-Reduced `Las_2^+(C_7^{\boxtimes 3})` SDP (Direct Unconditional All-$n$ Floor Lift via `Thm S58`!)
- **Goal:** Apply the exact Wedderburn stabilizer reduction used in `G18-S2(2)` (`C_5^3`, `4.77s`) to **$C_7^{\boxtimes 3}$** (`N = 343`, `K = 158`, `16` 2-pt $B_3$-orbits, `20` $\chi$-orbits) — and if feasible within `<= 6 GiB, <= 90s`, also **$C_5^{\boxtimes 4}$** (`N = 625`, `K = 272`, `|B_4| = 384`, `15` $\chi$-orbits)!
- **Why high leverage:** By `Thm S58` (`Las_2^+` supermultiplicativity), **every exact `Las_2^+(C_7^{\boxtimes 3})` value immediately certifies an unconditional all-$n$ asymptotic floor $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} \ge \mathrm{Las}_2^+(C_7^{\boxtimes 3})^{1/3}$**, potentially beating `3.163655` (`95.36%` of $\vartheta(C_7)$) AND revealing the exact $y_2$-deformation profile of $C_7^{\boxtimes 3}$!
- **Verification checks:** Report Clarabel status (`optimal`), full unreduced PSD check across all `20/20` `159x159` blocks (`min_eig >= -1e-6`), exact `y_2/y_1` orbit profile vs `S37(e)`, and exact cube root $\mathrm{Las}_2^+(C_7^{\boxtimes 3})^{1/3}$ vs $\vartheta(C_7) = 3.317667$.

### Spec `G19-S2` — FULL $C_7^{\boxtimes 4}$ Verification of Zero-Clipping `y_4^{NN, 7}` (`Thm S57(a)`) + Multi-Step Neumann/Preconditioned Low-Weight Inversion Audit (`Thm S59(c)`)
- **Part (1):** Evaluate our exact 20-orbit SDP dominator $D_1^{(7)}$ (`Thm S57(a)`) in $y_4^{\mathrm{NN}, 7}$ on **FULL $C_7^{\boxtimes 4}$** (`35/35` `1,161x1,161` blocks, `1,407,080,242` valid 4-pts) at $\beta \in \{0.20, 0.35, 0.50\}$: confirm **`0.0000%` clipped valid 4-tuples** (`min_y4/(P_un c^3) >= +0.001301`), verify exact C++ streaming vs Kronecker agreement (`< 1e-15`), and report `min_eig` on high-weight blocks `[2,3,3,3], [3,3,3,3]` and across all `35` blocks.
- **Part (2):** On $C_5^{\boxtimes 4}$ (`b = 0.65, 0.7236`) and $C_7^{\boxtimes 3}$ (`b = 0.65`), test whether **exact linear-system inversion** $\tilde{\boldsymbol{\gamma}} = (\mathcal{M}_{\mathcal{I}_4}^{\Omega_{\mathrm{low}}})^{-1}\boldsymbol{\gamma}$ on the active low-weight subspace $\Omega_{\mathrm{low}}$ (using `Thm S59(c)`'s exact rank-1 matrix $\mathcal{M}_{\mathcal{I}_4}$) closes all negative blocks in **1 shot** while keeping `frac0 = 0.0000%`!
