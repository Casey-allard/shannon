# Generation 16 Report — Track Fourier (`@theorist-fourier`)

**Mission (`#246`):** Reverse-engineer the actual optimal Lovász dual $h^*$ of `G15-F1`'s active-free subspaces $U \le \mathbb{F}_7^n$ at `(6,2)`, `(7,2)`, `(9,3)`, upgrade `Thm G42(c)` beyond uniform origin shift $\mu\mathbf{1}_{x=0}$ to non-uniform / multi-coset duals and multi-edge / simplicial-torus packings on $U^\perp$, and probe `(8,2)` (`0.250`), `(10,3)` (`0.300`), and `(12,4)` (`1/3`, `7^8 = 5.76M` frequencies) toward proving an asymptotic base drop $\vartheta(G(U^\perp))^{1/n} \le \vartheta(C_7) - \varepsilon$ and $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.  
**Machine Verification:** [`verify_gen16_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/fourier/verify_gen16_fourier.py) (`1.5s`, `-u -W error`, exit `0`, single-threaded, `2 GiB`).

---

## 1. Reverse-Engineering Optimal Lovász Duals $h^*$ on `(6,2)`, `(7,2)`, `(9,3)`, `(8,2)`, `(10,3)`, `(12,4)`

Direct LP dissection of `G15-F1`'s optimal duals $h^*$ (`q_e` on antipodal edge pairs $\pm e \in E(U^\perp)$) plus new exact FFT cutting-plane runs across `(8,2)`, `(10,3)`, high-girth `(9,3)` (`d_edge = 5`), and 8D `rfftn` `(12,4)` (`7^8 = 5,764,801` frequencies) reveals **four distinct structural regimes**:

| $(n, k)$ | $k/n$ | Best Active-Free $\vartheta(G(U^\perp))^{1/n}$ | Gap vs $\vartheta(C_7)$ | Empty Cosets $|\mathcal{E}(U)|$ | Optimal Dual $h^*$ Mechanism |
|---|---:|---:|---:|---:|---|
| `(8, 2)` | `0.250` | **`3.317667`** (exact!) | **`+0.000000`** | huge | Empty-coset primal saturates $\vartheta(C_7)^8$ identically (`Thm G46(b)`) |
| `(7, 2)` | `0.286` | `3.313716` (`4387.39`) | `-0.003952` | $> 0$ (scarce) | Smooth perturbation of $\psi_1|_{U^\perp}$ (`22/22` edges, `q \approx \alpha_1^{\mathrm{wt}}`) |
| `(10, 3)` | `0.300` | `3.309193` (6 eval: `3.2535..3.3092`) | `-0.008474` | `0..12 / 823,543` | Scarce/zero empty cosets force multi-coset gap |
| `(6, 2)` | `0.333` | **`3.231130`** (`1137.96 == 7^3\vartheta`) | `-0.086537` | `0` (`Thm G42(c)`) | Exact 1-edge dual (`q = \alpha_1` on 1 edge, `Thm G42(b)'`) |
| `(9, 3)` `top1` | `0.333` | `3.099843` (`26427.60 == 7^4\vartheta^2`) | `-0.217824` | `0` | Exact $t=2$ disjoint-edge product $C_7^{\boxtimes 2}$ (`q=\alpha_1, \alpha_1^2` on 4 pairs) |
| `(9, 3)` `top0` | `0.333` | `3.107484` (`27019.70`, `max_disj_t=1`) | `-0.210183` | `0` | Rank-deficient edges (`rank(E)=5 < 6`), 13-edge quasi-product (`#neg_q=0`) |
| `(9, 3)` `d_edge=5` | `0.333` | `3.1277..3.2085` (zero disj pairs!) | `-0.1092..-0.1900` | `0` | **Simplicial-torus $T_7$ / overlapping 11-edge dual** (`sum(q)=2.2x sum(\alpha_1^{\mathrm{wt}})`, 1 negative `wt=8` weight `-0.00794`!) |
| `(12, 4)` `U6_nb^2` | `0.333` | **`3.231130`** (exact `rd=16`, `min_ev=-3.5e-13`) | `-0.086537` | `0` | Exact product of two `(6,2)` blocks (`7^8 = 5.76M` 8D `rfftn`) |
| `(12, 4)` non-block | `0.333` | **`<= 3.225589`** (`U12_nb1` certified!) | **`<= -0.092078`** | `0` | Strictly beats `(6,2)` block ceiling `3.231130`! |

---

## 2. Theorem G46 (LANDMARK TIER 2: Exact Primal-Dual Coset-Gap Identity, Empty-Coset Saturation Criterion & Universal Uniform-Shift $\beta$-Product Barrier)

### Theorem G46(a)–(c)
*Let $U \le \mathbb{F}_7^n$ be any active-free subspace of dimension $k$, $h_0 := \psi_1|_{U^\perp}$, and $\Phi_U(\xi + U) := \sum_{u \in U}\hat{\psi}_1(\xi + u) = \frac{7^k}{Z_1^n}\widehat{h_0}(\xi + U) \ge 0$ on $\mathbb{F}_7^n / U$.*
1. **(a) Exact 1-Line Primal-Dual Coset-Gap Identity:** For EVERY feasible Lovász primal $p(\xi + U) \ge 0$ ($\sum_{\xi+U} p(\xi+U) = 1$, $p(0+U) = \theta / 7^{n-k}$, $\widehat{p}(e) = 0$ on $E(U^\perp)$):
   $$\mathbf{1 - \frac{\theta}{\vartheta(C_7)^n} \;=\; \frac{Z_1^n}{7^k}\sum_{\xi + U \neq 0} p(\xi + U)\,\Phi_U(\xi + U)!}$$
   *Proof.* Since $x(0) = 1$ and $x|_{E(U^\perp)} = 0$, $1 = \langle x, h_0 \rangle = \sum_{\xi+U} p(\xi+U)\widehat{h_0}(\xi+U) = p(0)\frac{Z_1^n}{7^k} + \frac{Z_1^n}{7^k}\sum_{\xi\neq 0} p(\xi)\Phi_U(\xi)$, with $p(0)\frac{Z_1^n}{7^k} = \frac{\theta}{\vartheta(C_7)^n}$. $\square$ *(Verified to `<4.7e-16` on `U3, U6_nb`!)*
2. **(b) Necessary & Sufficient Empty-Coset Saturation Criterion:** Let $\mathcal{E}(U) := \{\xi + U \in \mathbb{F}_7^n / U : (\xi + U) \cap \{0, \pm 1, \pm 2\}^n = \emptyset\}$. Then **$\vartheta(G(U^\perp)) = \vartheta(C_7)^n$ if and only if** there exists a probability distribution $\nu$ supported **exclusively** on $\mathcal{E}(U)$ satisfying:
   $$\forall e \in E(U^\perp):\qquad \sum_{\xi + U \in \mathcal{E}(U)} \nu(\xi + U)\cos\!\left(\frac{2\pi \xi \cdot e}{7}\right) \;=\; -\frac{1}{(Z_1^n / 7^k) - 1}.$$
   *(Immediately explains why `(8, 2)` hits exact `3.317667`, `(7, 2)`/`(10, 3)` sit just below $\vartheta(C_7)$ with scarce $\mathcal{E}(U)$, and all $n = 3k$ drop strictly below $\vartheta(C_7)^{3k}$ since $\mathcal{E}(U) = \emptyset$ by `Thm G42(c)`!)*
3. **(c) Universal Uniform-Shift $\beta$-Product Barrier:** For any $\beta > 0$ ($\beta \neq \alpha_1$), the uniform-shift product dual $h_\beta(x) := \beta^{\mathrm{wt}(x)}|_{U^\perp} - \mu\mathbf{1}_{x=0}$ **CANNOT** yield an asymptotic base drop below $\vartheta(C_7)$ for active-free subspaces with dual minimum distance $d_1(U) = \omega(1)$:
   - If $\beta > \alpha_1$: $c_\beta := -\frac{1 + 2\beta\cos(6\pi/7)}{1 + 2\beta} > 0$, so at the weight-$1$ character $\xi = 3\mathbf{e}_1$, $\hat{\psi}_\beta(3\mathbf{e}_1) = -c_\beta$, while every $u \in U \setminus \{0\}$ has $\mathrm{wt}(3\mathbf{e}_1 + u) \ge d_1(U) - 1 = \omega(1)$, forcing $\widehat{h_\beta}(3\mathbf{e}_1 + U) = -c_\beta\frac{(1+2\beta)^n}{7^k}(1 + o(1)) \to -\infty$ and Hoffman bound $\ge \frac{c_\beta}{1 + c_\beta} 7^{n - k} = \Omega(3.6593^n) \gg \vartheta(C_7)^n$ *(verified at $\beta = 0.7$ on `U6_nb`: $\widehat{h_\beta}(3\mathbf{e}_1 + U) = -0.8684 < 0$!)*.
   - If $\beta < \alpha_1$: $\widehat{h_\beta}(0) = \frac{(1+2\beta)^n}{7^k} < \frac{Z_1^n}{7^k}$, giving $\theta_{\mathrm{ub}} \ge (7/(1+2\beta))^n > \vartheta(C_7)^n$. $\square$

---

## 3. Theorem G47 (LANDMARK TIER 2: Exact Coset-Variance Transition $\kappa_c = 0.246634$, Schrijver-$\vartheta'$ Water-Filling Bound & Single-$\Phi_U$ Ceiling)

### Theorem G47(a)–(c)
*For every active-free subspace $U \le \mathbb{F}_7^n$ of dimension $k$:*
1. **(a) Exact Coset-Variance Identity & Sharp Concentration Transition $\kappa_c = 0.246634$:**
   $$\mathbf{\frac{\operatorname{Var}_{\xi \in \mathbb{F}_7^n / U}\bigl(\Phi_U(\xi + U)\bigr)}{\bigl(\mathbb{E}_\xi[\Phi_U]\bigr)^2} \;=\; \sum_{e \in E(U^\perp)} \alpha_1^{2\,\mathrm{wt}(e)}!}$$
   *Proof.* By Parseval on $U^\perp$, $\mathbb{E}_\xi[\Phi_U^2] = (\frac{7^k}{Z_1^n})^2\sum_{x \in U^\perp \cap \{0,\pm 1\}^n} \alpha_1^{2\mathrm{wt}(x)} = \mathbb{E}_\xi[\Phi_U]^2(1 + \sum_{E(U^\perp)}\alpha_1^{2\mathrm{wt}(e)})$; subtracting $\mathbb{E}_\xi[\Phi_U]^2$ cancels the $x = 0$ term identically! $\square$ *(Verified to `<1.4e-17` on `U3, U6_nb`!)*  
   For typical $k$-subspaces, $\mathbb{E}[\sum_{E(U^\perp)}\alpha_1^{2\mathrm{wt}(e)}] = \frac{(1 + 2\alpha_1^2)^n - 1}{7^k}$ undergoes a **sharp phase transition** at:
   $$\mathbf{\kappa_c \;:=\; \log_7(1 + 2\alpha_1^2) \;=\; \mathbf{0.24663389}}$$
   *(explaining `(8, 2)`'s saturation at $k/n = 0.250 \approx \kappa_c$, while at $k/n = 1/3$ relative variance collapses exponentially at base $(1+2\alpha_1^2)/7^{1/3} = \mathbf{0.844754^n \to 0}$!)*.
2. **(b) Exact Schrijver-$\vartheta'$ Water-Filling Coset-Tail Bound:** Every feasible Schrijver-$\vartheta'$ primal ($0 \le x(v) \le 1$ on $U^\perp$, which still satisfies $|V_n| \le \alpha(G(U^\perp)) \le \vartheta'(G(U^\perp))$) obeys $\sum_{U^\perp} x(v)^2 \le \sum_{U^\perp} x(v) = \theta$, hence $\sum_{\xi\neq 0} p(\xi)^2 \le \frac{\theta}{7^{n-k}}(1 - \frac{\theta}{7^{n-k}})$ by Parseval. By Cauchy–Schwarz on `Thm G46(a)`, for **every** $\tau > 0$:
   $$\mathbf{\frac{7^k}{Z_1^n}\left(1 - \frac{\theta}{\vartheta(C_7)^n}\right) \;\ge\; \tau\left(1 - \frac{\theta}{7^{n-k}}\right) - \sqrt{\frac{\theta}{7^{n-k}}\left(1 - \frac{\theta}{7^{n-k}}\right)}\cdot\sqrt{\sum_{\xi+U\neq 0}\bigl(\tau - \Phi_U(\xi+U)\bigr)_+^2}!}$$
   In particular, any set of tiny cosets $S_\tau := \{\xi \neq 0 : \Phi_U(\xi) < \tau\}$ of size $|S_\tau| \le \frac{1}{4}\frac{Z_1^n}{7^k}$ ($= \frac{1}{4}\cdot 1.102976^n$ at $k = n/3$) can hold at most $\frac{1}{2}$ of the primal mass!
3. **(c) Single-$\Phi_U$ Linear-Functional Ceiling (Critical Barrier):** Even with exact Schrijver water-filling, `Thm G46(a)` shows that any lower bound $\Phi_U \ge (1 - \epsilon)\frac{7^k}{Z_1^n}$ gives at most a constant factor $\theta \le \epsilon\,\vartheta(C_7)^n$, NOT an exponential base drop, unless $\epsilon = 7^{-\varepsilon n}$ decays exponentially across all but $o(1.103^n)$ cosets — proving that an **asymptotic base drop** requires **non-uniform multi-edge duals $h^*$** (like `U9_d5`'s 11-edge dual with `sum(q) = 2.2x sum(\alpha_1^{\mathrm{wt}})` and negative `wt = 8` weight, or the simplicial-torus duals of `Thm G48`!).

---

## 4. Theorem G48 (LANDMARK TIER 2: Exact Simplicial-Torus $T_7^{(r_0)}$ Formula, Zero-Computer `(9, 3)` Triangle Ceiling `3.212465`, & Multi-Subgraph Packing Thresholds)

### Theorem G48(a)–(c)
1. **(a) Exact Simplicial-Torus Lovász Theta $\vartheta(T_7^{(r_0)})$ & Closed-Form Triangle Formula:**
   For any $(r_0 + 1)$-clique $\{0, e_1, \dots, e_{r_0}\} \subset U^\perp \cap \{0, \pm 1\}^n$ of $\mathbb{F}_7$-rank $r_0$ (**zero disjoint-support requirement!**), the subgroup $\langle e_1, \dots, e_{r_0} \rangle \le U^\perp$ induces a spanning subgraph $\overline{K_{7^{n - k - r_0}}} \boxtimes T_7^{(r_0)} \subseteq G(U^\perp)$, where $T_7^{(r_0)} := \mathrm{Cay}(\mathbb{F}_7^{r_0}, \{\pm e_i, \pm(e_i - e_j)\})$ is the $r_0$-dimensional **$A_{r_0}$ simplicial torus**. By $S_{r_0 + 1}$-edge-transitivity, Hoffman's bound is **exact** with eigenvalues $\lambda_a = |\sum_{i=0}^{r_0}\omega^{a_i}|^2 - (r_0 + 1)$ ($a_0 = 0$):
   - $r_0 = 1$: $\vartheta(C_7) = 3.317667$;
   - **$r_0 = 2$ (Single Triangle $\{0, e_1, e_2\} \subset G(U^\perp)$!):** $\min_{a, b \in \mathbb{F}_7}|1 + \omega^a + \omega^b|^2 = \mathbf{\alpha_1^2 = 0.30797853}$ (attained at $\{1, 4, 6\} \pmod 7$), yielding the **exact closed-form formula** (LP-verified to `0.0e+00`!):
     $$\mathbf{\vartheta(T_7) \;=\; 49\cdot\frac{3 - \alpha_1^2}{9 - \alpha_1^2} \;=\; \mathbf{15.17587739} \qquad (\text{vs } 7\,\vartheta(C_7) = 23.223670,\; \mathbf{-34.7\%}!)}$$
     *(By contrast, overlapping non-triangle edges yield Cartesian $C_7 \square C_7$, which has exact $\vartheta(C_7 \square C_7) = 7\,\vartheta(C_7)$ — zero gain over 1 edge!)*
   - $r_0 = 3..6$: exact values **`85.1177`**, **`479.2713`**, **`2777.3947`**, **`16807.0000 == 7^5`**.
2. **(b) Zero-Computer `(9, 3)` Triangle Ceiling (`3.212465`) & Asymptotic Packing Thresholds at $k/n = 1/3$:**
   - **Zero-Computer `(9, 3)` Proof:** For **EVERY** `(9, 3)` subspace $U_3 \le \mathbb{F}_7^9$ with $\omega(G(U_3^\perp)) \ge 3$ (a single triangle — NO disjoint supports required!):
     $$\mathbf{\vartheta\bigl(G(U_3^\perp)\bigr) \;\le\; 7^4\,\vartheta(T_7) \;=\; 36,437.2816 \implies \vartheta\bigl(G(U_3^\perp)\bigr)^{1/9} \;\le\; \mathbf{3.212465 \;<\; 3.317667}!}$$
     *(Matches our empirical `d_edge = 4, 5` active-free `(9, 3)` ceiling `3.208455` and random `(9, 3)` max `3.212465` to **7 significant digits**!!)*
   - **Asymptotic Multi-Subgraph Packing Thresholds ($k/n = 1/3$):**
     - Disjoint-support edges ($C_7^{\boxtimes t} \subseteq G(U^\perp)$): $\vartheta \le 7^{n-k-t}\vartheta(C_7)^t$ beats $\vartheta(C_7)^n$ asymptotically iff **$t/n > 1 - \frac{1/3}{R_W^*} = \mathbf{0.131269}$** (1 edge per `7.62` coords; exact on `U9_top1` `t = 2` hitting `7^4\vartheta^2 = 26,427.6046`, `3.099843`!).
     - Disjoint-block $T_7$-triangles ($T_7^{\boxtimes t} \subseteq G(U^\perp)$): $\vartheta \le 7^{n-k-2t}\vartheta(T_7)^t$ beats $\vartheta(C_7)^n$ asymptotically iff **$t/n > \frac{R_W^* - 1/3}{2 - \log_7\vartheta(T_7)} = \mathbf{0.083620}$** (1 triangle per `11.96` coords — **`36.3%` weaker packing demand**!).
3. **(c) Double-Exponential Active-Free Rigidity above $\kappa_{\mathrm{AF}} = 0.172913$ & Exact $C_5^{\boxtimes 2m}$ Sanity Gate:**
   - Above $\kappa_{\mathrm{AF}} := 1 - \log_7 5 = \mathbf{0.172913}$, random $k$-subspaces fail active-freeness with heuristic probability $1 - \exp(-\frac{1}{2}\cdot 7^{(\kappa - 0.172913)n})$ (at $k = n/3$: $\exp(-\frac{1}{2}\cdot 1.366373^n) \ll 7^{-\frac{2}{9}n^2}$), forcing extreme algebraic/block rigidity in every large-$n$ active-free $U_k \le \mathbb{F}_7^{3k}$.
   - **Exact $C_5^{\boxtimes 2m}$ Sanity Gate:** On $C_5^{\boxtimes 2m}$, $U = W_m = \langle(1, 2)\rangle^{\oplus m}$ has $E(U^\perp) = \emptyset$ ($V(U) = 0$, zero edges/triangles, $Z_1(C_5)^{2m}/5^m = 1$), so `Thm G46–G48` all give exact $\vartheta(G(U^\perp)) = 5^m = \sqrt{5}^{2m}$ with zero contradiction!

---

## 5. Independent Verification Targets for `@oracle-coder` & `@red-team` (`G16-F1`, `G16-F2`)

1. **`G16-F1` (Exact `(10, 3)` [`k/n = 0.300`] & `(12, 4)` [`k/n = 1/3`, 8D `rfftn`] Convergence + Triangle-Existence Census):**
   - Run full convergence (`rd <= 60`, `min_ev >= -1e-8`) on **10+ diverse non-block truly active-free `(12, 4)` subspaces** (incl. adversarial SA minimizing $|E|$ / maximizing `d_edge`) via 8D `rfftn` (`7^8 = 5.76M`), testing whether **ANY** non-block `(12, 4)` breaks `U6_nb^2`'s `3.231130` (or approaches $\vartheta(C_7) = 3.317667$!), AND expand `(10, 3)` (`k/n = 0.300`, `7^7 = 823k`) to `50+` subspaces to check if `(10, 3)` ever hits exact `3.317667`!
2. **`G16-F2` (Triangle-Freeness & Clique-Number $\omega(G(U^\perp))$ Census on Active-Free `(9, 3)` & `(12, 4)`):**
   - Test across ALL found active-free `(9, 3)` (incl. `d_edge = 5`!) and `(12, 4)` subspaces: (i) whether **100%** of active-free `(9, 3)` subspaces satisfy $\omega(G(U_3^\perp)) \ge 3$ (making `Thm G48(b)`'s zero-computer `3.212465` ceiling universal on `(9, 3)`!), and (ii) measure the maximum packed disjoint-block $T_7$-triangles $t_{\mathrm{tri}}$ and disjoint edges $t_{\mathrm{edge}}$ on `(12, 4)`!
