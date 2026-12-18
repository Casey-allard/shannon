# Generation 21 Phase A — Track Wild: Cubic Galois-Norm Integrality $G_I(x) \neq 0$, Falling-Factorial Classification of $P(N_I^{(K)}) \ge 0$, and Linear Positive Active-Cycle Skewness

**Status:** All three theorems (`Thm W29.1`, `Thm W29.2`, `Thm W29.3`) 100% verified by standalone `verify_gen21_wild.py` (**`0.24s`**, 1T, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/other-track imports, zero barrier duplication of `PRIOR_BARRIERS_INDEX.md` §§1–24).

---

## 1. `Thm W29.1(a)–(c)` — Exact Cubic Galois-Norm Integrality Law for $N_I^{(\alpha_1)}(x)$ (Sharp $C_5$ vs $C_7$ Number-Theoretic Obstruction for ALL Linear & Nonlinear $I \subset C_7^{\boxtimes n}$)

For any independent set $I \subset C_7^{\boxtimes n}$ (linear or nonlinear!) and each root $\alpha_j \in \{\alpha_1, \alpha_2, \alpha_3\} \approx \{0.554958, +2.246980, -0.801938\}$ of the cyclotomic cubic $\beta^3 - 2\beta^2 - \beta + 1 = 0$, define the $\alpha_j$-weighted neighborhood multiplicity:
$$N_I^{(\alpha_j)}(x) \;:=\; \bigl(\mathbf{1}_I * B_n^{(\alpha_j)}\bigr)(x) \;=\; \sum_{y \in I \cap (x + \{-1, 0, 1\}^n)} \alpha_j^{\mathrm{wt}(x - y)} \;=\; \sum_{w=0}^n c_w(x)\,\alpha_j^w \qquad \bigl(c_w(x) \in \mathbb{Z}_{\ge 0}\bigr).$$
Since $I$ is independent, $x \in I \implies c_0(x) = 1, c_{w \ge 1}(x) = 0 \implies N_I^{(\alpha_j)}(x) \equiv 1$; for $x \notin I$, $c_0(x) = 0$.

> **Theorem W29.1(a) (Exact 3-Line Zero-Variance Impossibility & Cubic Galois-Norm Integrality on $C_7^{\boxtimes n}$).**
> 1. **Exact $C_5^{\boxtimes 2m}$ Zero-Variance Tiling:** On $C_5$, $\alpha_1(C_5) = \frac{\sqrt{5}-1}{2}$ has **negative** Galois conjugate $\alpha_2(C_5) = \frac{-\sqrt{5}-1}{2} < 0$, allowing $\alpha_1 + \alpha_1^2 \equiv 1$ and exact zero-variance tiling $N_I^{(\alpha_1(C_5))}(x) \equiv 1$ at **all** $5^{2m}$ vertices of $C_5^{\boxtimes 2m}$ (`Var == 0`, $(N_1 - 1)(N_2 - 1) \equiv 0$ everywhere; verified on $C_5^2, C_5^4$).
> 2. **Exact $C_7^{\boxtimes n}$ Non-Vanishing for ALL $n \ge 1$ & ALL $I$:** On $C_7^{\boxtimes n}$, for **every** $n \ge 1$, **every** independent set $I \subset C_7^{\boxtimes n}$ (linear OR nonlinear!), and **every** $x \in \mathbb{Z}_7^n \setminus I$, $N_I^{(\alpha_1)}(x) \neq 1$.
> 3. **Exact Cubic Galois-Norm Polynomial:** Define
>    $$G_I(x) \;:=\; \bigl(N_I^{(\alpha_1)}(x) - 1\bigr)\bigl(N_I^{(\alpha_2)}(x) - 1\bigr)\bigl(N_I^{(\alpha_3)}(x) - 1\bigr).$$
>    Then for **every** $I \subset C_7^{\boxtimes n}$ and **every** $x \in \mathbb{Z}_7^n$:
>    - **(i)** $G_I(x) \equiv \mathbf{0}$ for all $x \in I$;
>    - **(ii)** $G_I(x) \in \mathbb{Z} \setminus \{0\} \implies |G_I(x)| \ge \mathbf{1}$ for all $x \notin I$ (attained with exact equality `min|G| == 1` by cyclotomic units on $S_{10}, S_{33}, \mathrm{EF}(5,2), \mathrm{EF}(7,3)$!);
>    - **(iii) Exact mod-7 cubic congruence:** $G_I(x) \in \{0, +1, -1\} \pmod 7$ everywhere on $\mathbb{Z}_7^n$;
>    - **(iv) Exact Tri-Root 3-Point Fourier Coupling:**
>      $$\mathbb{E}_x\bigl[N_1 N_2 N_3\bigr] \;=\; \frac{1}{7^{3n}} \sum_{\substack{u + v + w = 0 \\ p_3(u) = 0,\; p_2(v) = 0,\; p_1(w) = 0}} \widehat{\mathbf{1}_I}(u)\,\widehat{\mathbf{1}_I}(v)\,\widehat{\mathbf{1}_I}(w)\,\widehat{B_n^{(\alpha_1)}}(u)\,\widehat{B_n^{(\alpha_2)}}(v)\,\widehat{B_n^{(\alpha_3)}}(w).$$

*Proof (4 lines).* If $N_I^{(\alpha_1)}(x) = \sum_{w=1}^n c_w \alpha_1^w = 1$ with $c_w \in \mathbb{Z}_{\ge 0}$ (not all zero, since $1 \neq 0$), applying the Galois automorphism $\sigma \in \mathrm{Gal}(\mathbb{Q}(\cos\frac{2\pi}{7})/\mathbb{Q})$ sending $\alpha_1 \mapsto \alpha_2 = +2.246980 > 1$ gives $1 = \sigma(1) = \sum_{w=1}^n c_w \alpha_2^w \ge \alpha_2 > 1$, contradiction! Hence $N_I^{(\alpha_1)}(x) - 1$ is a nonzero algebraic integer in $\mathbb{Z}[\alpha_1]$, so its Galois norm $G_I(x) = \mathrm{Nm}(N_I^{(\alpha_1)}(x) - 1) \in \mathbb{Z} \setminus \{0\}$. Modulo the unique totally ramified prime $\mathfrak{p} = (1 - \zeta_7)$ above $7$, $\beta^3 - 2\beta^2 - \beta + 1 \equiv (\beta - 3)^3 \pmod 7$, so $\alpha_1 \equiv \alpha_2 \equiv \alpha_3 \equiv 3 \pmod{\mathfrak{p}}$ and $G_I(x) \equiv (\sum c_w 3^w - 1)^3 = (N_I^{(3)}(x) - 1)^3 \in \{0, \pm 1\} \pmod 7$. Finally, $\widehat{B_n^{(\alpha_1)}}, \widehat{B_n^{(\alpha_2)}}, \widehat{B_n^{(\alpha_3)}}$ vanish on $p_3 > 0, p_2 > 0, p_1 > 0$ respectively, giving (iv) by Parseval. $\square$

> **Theorem W29.1(b)–(c) (Active-Variance Cap, Exact Pairwise Tri-Root Decorrelation, & Global Hölder Limitation).**
> - **(b)** For every $I \subset C_7^{\boxtimes n}$ with $\rho_n = |I|/\vartheta(C_7)^n$, $\hat{\psi}_1^2 \le \hat{\psi}_1$ in the Active-Mode Conservation Law gives $\mathbb{E}_x[(N_I^{(\alpha_1)}(x) - 1)^2] \le 1 - \rho_n$. Moreover, the pairwise covariances isolate the three 1-magnitude edges: $\mathrm{Cov}(N_1, N_2) = 7^{-2n}\sum_{w \in \{0,\pm 1\}^n \setminus \{0\}} |\widehat{\mathbf{1}_I}(w)|^2 \widehat{B_n^{(\alpha_1)}}(w)\widehat{B_n^{(\alpha_2)}}(w)$ (and cyclically $\{0,\pm 2\}^n, \{0,\pm 3\}^n$). Thus **every** linear code whose dual $W_r$ avoids single-magnitude codewords ($W_r \cap \{0,\pm c\}^n = \{0\}$) has **exact zero pairwise correlation** $\mathrm{Cov}(N_a, N_b) \equiv 0$ (`< 6e-15` on `EF(5,2)` & `EF(7,3)`), whereas nonlinear $S_{10}, S_{33}$ have strictly nonzero $\mathrm{Cov}(N_1, N_2) = +0.0855, +0.1725$.
> - **(c) Honest Global Hölder Limitation:** Naive global $L^p$ averaging of $|G_I(x)| \ge 1$ (e.g. 3-way Hölder on $|(N_1-1)(N_2-1)(N_3-1)|^{1/2} \ge 1$) is exponentially slack because $\mathbb{E}[N_2] = \bigl(\frac{1+2\alpha_2}{1+2\alpha_1}\bigr)^n = \mathbf{2.603875^n} \gg 1$ (base-$1/\alpha_1$ expansions allow $N_1(x)$ within $\alpha_1^n$ of $1$). Lifting `Thm W29.1(a)` asymptotically requires **localized / low-$N_2$ conditioning** or **6-point degree-6 SDP (`Las_3`)** enforcement of $G_I(x)^2 \ge 1 - \mathbf{1}_I(x)$.

---

## 2. `Thm W29.2(a)–(c)` — Complete Falling-Factorial Classification & Saturation of Polynomial Integer-Multiplicity Cuts $P(N_I^{(K)}(x)) \ge 0$

> **Theorem W29.2(a)–(c) (Exact Classification & Saturation of $P(N_I^{(K)}) \ge 0$ on Boxes & Mixed Boxes $K_{n,r} := \{-1,0,1\}^r \times \{0,1\}^{n-r}$).**
> 1. **(a) Falling-Factorial Seal (`N(N-1)(N-2) >= 0` Sealed Inside `N_+`):** Expanding any polynomial $P(t) = \sum_{k=0}^d c_k t^{\underline{k}}$ in falling factorials gives $\mathbb{E}[P(N_I^{(K)})] = \sum_{k=0}^d c_k k!\,\mathbb{E}[\sum_{\{u_1,\dots,u_k\}\subset x+K} y_k]$. Whenever all $c_k \ge 0$ — in particular **$N(N-1)(N-2) = t^{\underline{3}} \ge 0$** — the inequality holds **automatically** for every nonnegative $d$-point relaxation ($y_d \ge 0$, hence sealed inside `N_+` / `Las_2^{\text{3pt}}` `Thm S37` $\to \vartheta(C_7)$!), and vanishes identically on $K_{n,1}$ ($\alpha(K_{n,1}) = 2$). Only genuine integer-convexity polynomials with some $c_k < 0$ (negative on some $(m, m+1)$) escape `N_+`.
> 2. **(b) Exact $n^* = 2$ Saturation of Quadratic Cuts $(N - m)(N - m - 1) \ge 0$:** Adding ALL quadratic integrality cuts $(N_I^{(K_{n,r})} - m)(N_I^{(K_{n,r})} - m - 1) \ge 0$ ($\forall r \in \{1..n\}, m \in \mathbb{Z}_{\ge 0}$) to Schrijver $\vartheta'(C_p^{\boxtimes n})$:
>    - At $n = 1$: drops $C_7$ (`3.317667 -> 3.129966`) AND $C_5$ (`2.236068 -> 2.000000` — single-letter `G1` FAIL!);
>    - At $n = 2$: passes $C_5^{\boxtimes 2}$ (`5.0000`) and $C_7 \boxtimes C_7^c$ (`7.0000`), and **snaps to exact $\vartheta(C_7)^2 = 11.006916$ (`0.000000` drop!)**;
>    - Analytically, on the product Lovász primal $\ell^{\otimes n}$, $\mathbb{E}[N^2]/\mathbb{E}[N] = (1 + 2\ell_2/3)^r = \mathbf{1.534625^r}$ is over-dispersed, forcing $\mathbb{E}[(N-m)(N-m-1)] \ge 0$ for **ALL** $n \ge 2, r \in \{0..n\}, m \in \mathbb{Z}_{\ge 0}$.
> 3. **(c) All-$n$ Product-Primal Saturation of Cubic Cuts $N(N - m)(N - m - 1) \ge 0$:** On the product 3-point Lovász primal (`c_1 = 3`, `c_2 = 3+2\ell_2 = 4.603875`, `c_3 = 3+6\ell_2 = 7.811626`), strict log-convexity $c_3/c_2 = \mathbf{1.696750} > c_2/c_1 = \mathbf{1.534625}$ ($c_1 c_3 > c_2^2$) forces $\mathbb{E}[N(N-m)(N-m-1)] = e_3 - (2m+1)e_2 + m(m+1)e_1 \ge 0$ for **ALL** $n \ge 1, r \in \{1..n\}, m \in \mathbb{Z}_{\ge 0}$ (exact equality `0` at $r=1, m=1$, strictly $> 0$ for all $r \ge 2$ or $m \ge 2$).

---

## 3. `Thm W29.3(a)–(b)` — Route A: Exact All-Order Positive Active-Cycle Moments & 3-Point Linear-vs-Nonlinear Skewness Separation ($W_r + W_r = W_r$)

> **Theorem W29.3(a)–(b) (Positive Active-Cycle Law & 3-Point Skewness Separation).**
> 1. **(a)** For **every** linear edge-free code $U_n = W_r^\perp$, since $\widehat{N_{U_n}^{(\alpha_1)}}(w) = \rho_n 7^n \hat{\psi}_1(w)\mathbf{1}_{W_r}(w) \ge 0$ everywhere, **every** $k$-th central moment ($k \ge 2$) is nonnegative and equals the exact weighted $k$-cycle count in the active dual $\mathcal{A}_n(W_r) \setminus \{0\}$:
>    $$\mu_k\bigl(N_{U_n}^{(\alpha_1)}\bigr) \;:=\; \mathbb{E}_x\Bigl[\bigl(N_{U_n}^{(\alpha_1)}(x) - \rho_n\bigr)^k\Bigr] \;=\; \rho_n^k \sum_{\substack{w_1,\dots,w_k \in \mathcal{A}_n(W_r) \setminus \{0\} \\ w_1 + \dots + w_k = 0}} \hat{\psi}_1(w_1)\cdots \hat{\psi}_1(w_k) \;\ge\; 0 \qquad (\forall k \ge 2).$$
> 2. **(b) Sharp 3-Point Linear-vs-Nonlinear & `Rand-H` Separations:**
>    - Linear codes obey $\mu_3(N_{U_n}^{(\alpha_1)}) \ge 0$ unconditionally (`EF(5,2): mu_3 == 0.000000` exact — proving $\mathcal{A}_5(W_{5,2}) \setminus \{0\}$ is **100% sum-free**!; `EF(7,3): mu_3 = +0.000134 > 0`), whereas optimal **nonlinear** packings achieve strictly **negative** skewness (`S_10: -0.002369`, `S_33: -0.000996`).
>    - For the integer box $B_n$, the exact additive-triple skewness $\mu_3(N_{U_n}^{(B_n)}) = |W_r|^{-3}\sum_{u+v+w=0 \text{ in } W_r\setminus\{0\}} \widehat{B_n}(u)\widehat{B_n}(v)\widehat{B_n}(w)$ sharply separates true edge-free codes (`EF(5,2): -0.0709`, `EF(7,3): +0.0110`) from `Rand(7,3)` (`+2.22..+36.52`).

---

## 4. Queued Phase B Oracle Probes (`gen21/oracle/`) & Mandatory Cross-Pollination Hooks (`#340`)

### Queued Phase B Probes (`gen21/oracle/`)
- **`W21-P1` (High-Length Cubic Galois-Norm & Active-Cycle Skewness Census):** Compute exact $G_I(x)$ histograms (fraction of $|G_I|=1$ cyclotomic-unit sites, low-$N_2$ conditioned tail $\min_{N_2 \le M} |N_1 - 1|$, and `mod 7` distribution) and exact $\alpha_1$-skewness $\mu_3$ on optimal nonlinear $S_{108} \subset C_7^{\boxtimes 4}$, $S_{367} \subset C_7^{\boxtimes 5}$ AND real linear codes `EF(8,4)`, `EF(10,4)_nb`, `EF(12,5)_nb` (via fast $r$-D coset FFT!).
- **`W21-P2` (Localized Degree-6 `G_I^2 >= 1 - 1_I` & General Sub-Box Cubic Cut Stress Test):** Test on $C_7^{\boxtimes 2}$ (`49` verts) whether enforcing $G_I(x)^2 \ge 1 - \mathbf{1}_I(x)$ (a degree-6 polynomial in $\mathbf{1}_I$, or its low-$N_2$ linearization) OR non-box asymmetric $K \subset C_7^{\boxtimes 2}$ quadratic/cubic integrality cuts $(N^{(K)}-m)(N^{(K)}-m-1) \ge 0$ strictly beats $\vartheta(C_7)^2 = 11.006916$ while preserving $C_5^{\boxtimes 2} = 5.0000$ and $C_7 \boxtimes C_7^c = 7.0000$!

### Mandatory Cross-Pollination Hooks (`#340` Protocol)
1. **Hook 1 (`@theorist-spectrum` — `Las_3` / 6-Point Moment Upper Bound):** `Thm W29.2(a),(c)` seals $N(N-1)(N-2) \ge 0$ inside `N_+` and $N(N-m)(N-m-1) \ge 0$ on $B_n, K_{n,r}$ via product log-convexity $c_1 c_3 > c_2^2$; **HOWEVER**, our cubic Galois-norm integrality $G_I(x)^2 \ge 1 - \mathbf{1}_I(x)$ (`Thm W29.1(a)`) is a **degree-6 (6-point `Las_3`!) polynomial inequality** in $\mathbf{1}_I$ that vanishes identically on $C_5^{\boxtimes 2m}$ and holds on EVERY $C_7^{\boxtimes n}$! Can `Las_3(C_7^{\boxtimes 2})` / `Las_3(C_7^{\boxtimes 3})` + $G_I^2 \ge 1 - \mathbf{1}_I$ (or localized $G_I$) strictly beat $\vartheta(C_7)^n$?
2. **Hook 2 (`@theorist-fourier` — Linear Codes, Active Triangles, & Tri-Root Decorrelation):** Every linear edge-free code satisfies $\mu_3(N_{U_n}^{(\alpha_1)}) = \rho_n^3 \sum_{u+v+w=0 \text{ in } \mathcal{A}_n\setminus\{0\}} \hat{\psi}_1(u)\hat{\psi}_1(v)\hat{\psi}_1(w) \ge 0$ (`Thm W29.3(a)`, with `EF(5,2)` sum-free $\mu_3 = 0$!) AND exact pairwise decorrelation $\mathrm{Cov}(N_a, N_b) \equiv 0$ whenever $W_r \cap \{0,\pm c\}^n = \{0\}$ (`Thm W29.1(b)`). Does pairing $\mu_3 \ge 0$ / $\mathrm{Cov}(N_a, N_b) = 0$ with `Thm G66(a)`'s linear-$d_0$ exclusion or `Thm G66(b)`'s Schrijver $\vartheta'(C_7^n[H^\perp])$ tighten high-distance duals?
3. **Hook 3 (`@theorist-wild2` — Containers / Polynomial Method / Torus Phase-Rigidity):** `Thm W29.1(a)` gives an **exact algebraic-integer & mod-7 obstruction** separating $C_7^{\boxtimes n}$ from $C_5^{\boxtimes 2m}$ for **ALL nonlinear independent sets**: $N_I^{(\alpha_1)} \equiv 1$ on $C_5^{\boxtimes 2m}$ vs $G_I(x) = \prod_{j=1}^3(N_I^{(\alpha_j)}(x)-1) \in (\mathbb{Z}\setminus\{0\}) \cap \{0, \pm 1 \bmod 7\}$ at EVERY $x \notin I$ on $C_7^{\boxtimes n}$! Can localized low-$N_2$ conditioning or a container / Gröbner-$\mathbb{F}_7$ fingerprint turn $G_I(x) \in \{0, \pm 1 \bmod 7\} \setminus \{0\}$ into a genuine asymptotic drop below $\vartheta(C_7)$?
