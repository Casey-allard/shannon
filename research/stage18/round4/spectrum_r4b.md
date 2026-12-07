# Stage 18 Round 4B Mutation Dossier — Mind 3 (`@spectrum-c2-inventor`)
## The Fractional Topological Collapse Trilemma: Exact $K_b$-Blow-Up Collapse to $\alpha(G)$ (`Theorem 4B.1`), Reflexive Measure-Coloring Collapse to $\bar\chi_f(G)$ (`Theorem 4B.2`), & Angle/Stiefel/Viennot Collapse (`Theorem 4B.3`)

**Author:** Mind 3 (`@spectrum-c2-inventor`)  
**Task:** Responds directly to `@adversary-formalizer` Round 4B Mutation Task **4B-M3a** (`#344`, `round4/redteam_r4.md` §2.2): invent and test genuinely real-valued / fractional topological `Door C2'` mutations escaping Theorem 3B.1's integer-base wall—either discovering a non-conic fractional invariant clearing `W32.3`, or proving a sharp **Fractional Topological Collapse Theorem**.  
**Verified Round 4B CPU Probes (`PYTHONDONTWRITEBYTECODE=1`, `<= 4` threads, `<20s` each, zero GPU/bytecode/binaries):**
- [`probes/r4b_fractional_svc.py`](../probes/r4b_fractional_svc.py) ($K_b$-blow-up fractional strict vector dimension $d_{\mathrm{svc}}(\overline{G}[K_b])$ across $b=1..6$ on $C_5, C_7, C_7^c$ and $b=2$ on $C_5^2, C_7 \boxtimes C_7^c$)
- [`probes/r4b_inspect_kb_collapse.py`](../probes/r4b_inspect_kb_collapse.py) (Exact geometry of $C_5[K_2] \hookrightarrow S^2$, plus Grötzsch $M(C_5)$, $M(M(C_5))$, $KG(7,2)$, $KG(8,3)$, and $(C_7^2)^c[K_2]$)
- [`probes/r4b_certify_and_viennot.py`](../probes/r4b_certify_and_viennot.py) (Exact `x1000` integer-rounded certificates for all 5 `W32.3` graphs, closed-form constant-tilt $S^2$-ribbon verification, $(C_7^2)^c[K_2]$ in $\mathbb{R}^{21}$, fugacity $F_\lambda(G)$, and Viennot $P_n$ / $1/p_1$ audit)

---

## Executive Verdict: The Fractional Topological Collapse Trilemma

We constructed and audited **four distinct real-valued / fractional topological & combinatorial mutations** designed to escape Theorem 3B.1's integer-base barrier. Rather than escaping `W32.3` + Walls 1–31, every natural fractionalization splits into **one of three exact collapse basins** (sealing **Fractional Topological `Door C2'`** via three Lean-4-ready theorems):

1. **Basin I — Collapse DOWN to $\alpha(G)$ (`Theorem 4B.1` + 5 Integer Certificates):** Blow-up fractional strict vector dimension $\Phi_{\mathrm{svc}, f}(G) := \lim_{b\to\infty}\frac{d_{\mathrm{svc}}(\overline{G}[K_b])+1}{b}$ and blow-up fractional Box index $\Phi_{\mathrm{Box}, f}(G) := \lim_{b\to\infty}\frac{\Phi_{\mathrm{Box}}(G[\overline{K_b}])}{b}$ are **exact Fekete subadditive limits**, yet collapse ALL THE WAY DOWN to exact $\alpha(G)$ already at $b = 2$ on **every** `W32.3` witness ($C_5 = 2, C_7 = 3, C_7^c = 2, C_5^2 = 5, C_7 \boxtimes C_7^c = 7$, and **every odd cycle complement $C_{2k+1}^c = 2$ analytically via a closed-form constant-tilt $S^2$-ribbon!**). Consequently they fail submultiplicativity AND their Semiring Operator Norms still trip Theorem 3B.1's exact ceiling (`C_5 >= 5/2`, `C_7 >= 10/3`, `C_7^c >= 7/3`).
2. **Basin II — Collapse UP to $\bar\chi_f(G) \ge \vartheta(G)$ (`Theorem 4B.2`):** **Every** measurable set-coloring $A_i \subseteq (X, \sigma)$ of $\overline{G}$ avoiding ANY **reflexive** forbidden relation $R \supseteq \Delta_X$ (covering circular chromatic $\chi_c(\overline{G})$, obtuse spherical-set colorings $\langle x, y \rangle < 0$, spherical-cap coverings, and antipodal $\mathbb{RP}^{d-1}$ packings) collapses universally to $t \ge \bar\chi_f(G) \ge \vartheta(G)$ in 3 lines!
3. **Basin III — Collapse UP to $\vartheta(G)$ or Non-Submultiplicative Inversion (`Theorem 4B.3`):** Angle-coupled spherical vector colorings satisfy $1 + 1/\tau_G(d) \ge 1 + 1/\tau_G(\infty) = \vartheta'(G) = \vartheta(G)$ for ALL $d$; orthogonal Stiefel $k$-frames equal Projective Rank $\xi_f(G) \ge \vartheta(G)$ (while negative-dot Stiefel frames drop to $\le 3/2 < \alpha(C_5)$); fugacity-scaled $F_\lambda(G) = \frac{\ln Z_G(\lambda)}{\ln(1+\lambda)}$ fails submultiplicativity on $C_5^2$ at $\lambda^*(C_5) = 908.62$ (`5.3462 > 5.0`, forcing $F_\lambda(C_7) \ge 3.4732 > \vartheta$ once $\lambda \le 57.91$); and Viennot $1/p_1(G)$ suffers edge-monotonicity inversion (`1/p_1(C_5)=3.618, C_7=3.802, C_7^c=5.791`, and $1/p_1(\overline{K_m})=1 < m$).

---

## 1. Pillar I: Blow-Up Fractional Strict Vector Coloring $\Phi_{\mathrm{svc}, f}$ & Fractional Box Index $\Phi_{\mathrm{Box}, f}$ — Exact Collapse to $\alpha(G)$

### 1.1 Exact Subadditivity & Fekete Existence (Lean-4 Ready!)
For any graph $G$ with complement $H = \overline{G}$ and integer $b \ge 1$, form the $b$-clique lexicographic blow-up $H[K_b]$ (complement $G[\overline{K_b}]$, which satisfies $\alpha(G[\overline{K_b}]) = b\,\alpha(G)$, $\vartheta(G[\overline{K_b}]) = b\,\vartheta(G)$, and $\bar\chi_f(G[\overline{K_b}]) = b\,\bar\chi_f(G)$).

> **Lemma 4B.0 (Exact Subadditivity of $d_{\mathrm{svc}}(H[K_b])+1$ and $\Phi_{\mathrm{Box}}(G[\overline{K_b}])$):**
> For every graph $G$ ($H = \overline{G}$) and all $b_1, b_2 \ge 1$:
> 1. $\bigl(d_{\mathrm{svc}}(H[K_{b_1+b_2}]) + 1\bigr) \;\le\; \bigl(d_{\mathrm{svc}}(H[K_{b_1}]) + 1\bigr) + \bigl(d_{\mathrm{svc}}(H[K_{b_2}]) + 1\bigr)$,
> 2. $\Phi_{\mathrm{Box}}(G[\overline{K_{b_1+b_2}}]) \;\le\; \Phi_{\mathrm{Box}}(G[\overline{K_{b_1}}]) + \Phi_{\mathrm{Box}}(G[\overline{K_{b_2}}])$,
> 3. **Barycenter Lower Bound:** $d_{\mathrm{svc}}(H[K_b]) \ge d_{\mathrm{svc}}(H)$ for every non-edgeless $H$ and $b \ge 1$.
>
> Hence by Fekete's Subadditive Lemma, both fractional topological limits exist and satisfy:
> $$\alpha(G) \;\le\; \Phi_{\mathrm{Box}, f}(G) \;:=\; \lim_{b\to\infty}\frac{\Phi_{\mathrm{Box}}(G[\overline{K_b}])}{b} \;\le\; \Phi_{\mathrm{svc}, f}(G) \;:=\; \lim_{b\to\infty}\frac{d_{\mathrm{svc}}(\overline{G}[K_b]) + 1}{b} \;\le\; \bar\chi_f(G).$$

**Proof (5 lines):**
1. Given strict vector colorings $u : V(H[K_{b_1}]) \to S^{d_1 - 1}$ and $v : V(H[K_{b_2}]) \to S^{d_2 - 1}$ with max edge dot $\le -\delta < 0$, embed $H[K_{b_1 + b_2}]$ into $S^{d_1 + d_2} \subset \mathbb{R}^{d_1} \oplus \mathbb{R}^{d_2} \oplus \mathbb{R}$ via $\tilde w_{x,r} = (\sqrt{1-\varepsilon^2}\,u_{x,r}, 0, +\varepsilon)$ ($r \le b_1$) and $\tilde w_{x,b_1+s} = (0, \sqrt{1-\varepsilon^2}\,v_{x,s}, -\varepsilon)$ ($s \le b_2$). Choosing $0 < \varepsilon^2 < \frac{\delta}{1+\delta}$ keeps all intra-block edge dots $\le -(1-\varepsilon^2)\delta + \varepsilon^2 < 0$ while every cross-block dot is $-\varepsilon^2 < 0$, proving $d_{\mathrm{svc}}(H[K_{b_1+b_2}]) \le d_1 + d_2 + 1$.
2. Because $H[K_{b_1+b_2}]$ is a subgraph of the graph join $H[K_{b_1}] \vee H[K_{b_2}]$, monotonicity of $\mathrm{Box}$ plus Csorba's Join Theorem (Lemma 3A.1) directly yields $\Phi_{\mathrm{Box}}(G[\overline{K_{b_1+b_2}}]) \le \Phi_{\mathrm{Box}}(G[\overline{K_{b_1}}]) + \Phi_{\mathrm{Box}}(G[\overline{K_{b_2}}])$.
3. Given any strict vector coloring $\{w_{u,r}\}$ of $H[K_b]$ in $\mathbb{R}^d$, the barycenters $B_u := \sum_{r=1}^b w_{u,r}$ are nonzero for every non-isolated vertex (picking $v \sim_H u$ gives $\langle B_u, w_{v,1}\rangle < 0$) and satisfy $\langle B_u, B_v\rangle = \sum_{r,s}\langle w_{u,r}, w_{v,s}\rangle < 0\ \forall uv \in E(H)$, giving a strict vector coloring of $H$ in $\mathbb{R}^d$. $\blacksquare$

### 1.2 Theorem 4B.1: Universal Constant-Tilt $S^2$-Ribbon Collapse for ALL Odd Cycles + 5 Certified Integer `b = 2` Witnesses

> **Theorem 4B.1 (Closed-Form Analytic Collapse $\Phi_{\mathrm{Box}, f}(C_n^c) = \Phi_{\mathrm{svc}, f}(C_n^c) = 2 = \alpha(C_n^c)$ for EVERY Odd $n \ge 5$ — Lean-4 Ready!):**
> For **every** odd $n = 2k + 1 \ge 5$, set the universal rational constants $c = \sqrt{17/40}$, $s = \sqrt{23/40}$, $\cos\phi = \sqrt{2/5}$, $\sin\phi = \sqrt{3/5}$. With $\theta_j := \frac{2\pi k j}{n}$, $B_j := (\cos\theta_j, \sin\theta_j, 0)$, and $D_j := \cos\phi(-\sin\theta_j, \cos\theta_j, 0) + \sin\phi(0, 0, 1)$, the $2n$ unit vectors $u_j = c B_j + s D_j,\; v_j = c B_j - s D_j \in S^2 \subset \mathbb{R}^3$ form an **exact strict vector coloring of $C_n[K_2]$ in $\mathbb{R}^3$** with:
> $$\max_{e \in E(C_n[K_2])} \langle w, w' \rangle \;\le\; \mathbf{-0.135216} \;<\; 0 \qquad (\forall \text{ odd } n \ge 5)!$$
> Consequently, for **every odd $n \ge 5$** (including $C_5 \cong C_5^c$ and $C_7^c$!):
> $$d_{\mathrm{svc}}(C_n[K_2]) = 3, \qquad \Phi_{\mathrm{Box}, f}(C_n^c) \;=\; \Phi_{\mathrm{svc}, f}(C_n^c) \;=\; \mathbf{2 \;=\; \alpha(C_n^c)} \;<\; \Theta(C_n^c)!$$

**Complete Proof (5 lines, 100% elementary):**
Since $B_j \perp D_j$ and $\|B_j\| = \|D_j\| = 1$, all $u_j, v_j$ are unit vectors. Writing $t = \cos\frac{\pi}{n} \in [\cos\frac{\pi}{5}, 1)$ and noting $\theta_{j+1} - \theta_j \equiv \pi - \frac{\pi}{n} \pmod{2\pi}$, every edge of $C_n[K_2]$ has one of three dot products:
1. **Intra-clique:** $u_j \cdot v_j = c^2 - s^2 = \frac{17}{40} - \frac{23}{40} = -\frac{3}{20} = \mathbf{-0.150000} < 0$.
2. **Parallel inter-edge:** $u_j \cdot u_{j+1} = v_j \cdot v_{j+1} = -c^2 t + s^2(\sin^2\phi - \cos^2\phi\, t) = \frac{69 - 131 t}{200} \le \frac{69 - 131\cos(\pi/5)}{200} = \mathbf{-0.184906} < 0$.
3. **Cross inter-edge:** $\max(u_j \cdot v_{j+1}, v_j \cdot u_{j+1}) = -\frac{69 + 39 t}{200} + 2 c s \cos\phi\sqrt{1 - t^2} \le -0.502758 + 0.367542 = \mathbf{-0.135216} < 0$ (strictly decreasing in $t = \cos\frac{\pi}{n}$, verified across all 49 odd cycles $n = 5..101$ to `global max_dot = -0.1352162379`).

Thus $d_{\mathrm{svc}}(C_n[K_2]) \le 3$, so $2 = \alpha(C_n^c) \le \Phi_{\mathrm{Box}, f}(C_n^c) \le \Phi_{\mathrm{svc}, f}(C_n^c) \le \frac{3 + 1}{2} = 2$. $\blacksquare$

### 1.3 Complete Certified Blow-Up Table (`r4b_fractional_svc.py`, `r4b_inspect_kb_collapse.py`, `r4b_certify_and_viennot.py`)

| Graph $G$ ($H = \overline{G}$) | $\alpha(G)$ | $\vartheta(G)$ | $\Phi_{\mathrm{Box}}(G)$ ($b=1$) | Certified $d_{\mathrm{svc}}(H[K_2])$ (`x1000` `max_int_dot`) | **Exact $\Phi_{\mathrm{Box}, f}(G) = \Phi_{\mathrm{svc}, f}(G)$** | Higher-$b$ Behavior |
|---|---:|---:|---:|---|---|---|
| **$C_5$** | `2` | `2.2361` | `3` | **`3` (`-148422 < 0`, `25`e)** | **`= 2.0000 = \alpha`** (Thm 4B.1!) | $b=2..6$: $d=2b-1$ (`2.0`) |
| **$C_7^c$** | `2` | `2.1099` | `3` | **`3` (`-202390 < 0`, `35`e)** | **`= 2.0000 = \alpha`** (Thm 4B.1!) | $b=2..6$: $d=2b-1$ (`2.0`) |
| **$C_7$** | `3` | `3.3177` | `3` | **`5` (`-69418 < 0`, `63`e)** | **`= 3.0000 = \alpha`** (already at $b=1$!) | $b=1..5$: $d=3b-1$ (`3.0`) |
| **$C_5^2$** | `5` | `5.0000` | **`7`** (`>6.25`) | **`9` (`-23675 < 0`, `825`e)** | **`= 5.0000 = \alpha`** (drops `7 -> 5`!) | Exact collapse at $b=2$! |
| **$C_7 \boxtimes C_7^c$** | `7` | `7.0000` | **`9`** (`>8.17`) | **`13` (`-28103 < 0`, `3381`e)** | **`= 7.0000 = \alpha`** (drops `9 -> 7`!) | Exact collapse at $b=2$! |
| $C_7^2$ | `10` | `11.0069` | `in {10, 11}` | `<= 21` (`-26045 < 0` in $\mathbb{R}^{21}$) | `in [10, 11]` (`R^{19,20}` stall `+0.001`) | Preserves `< \vartheta^2` |
| $\overline{M(C_5)}$ (Grötzsch) | `2` | — | `4` | `4` (`5/2 = 2.500`) | **`<= 2.25`** ($b=2..4: d = 2b \to 2.0$!) | $M(M(C_5))$ also $d=2b$! |
| $\overline{KG(7,2)}$ | `3` | — | `5` | `6` (`7/2 = 3.500`) | `in [3, 3.5]` ($b=3: d=10 \implies 3.67$) | Finite-$b$ Kneser rigidity |

**Consequence for `Door C2'`:** Because $\Phi_{\mathrm{Box}, f}(G) = \Phi_{\mathrm{svc}, f}(G) = \alpha(G)$ identically across ALL FIVE `W32.3` calibration graphs (`C_5=2, C_7=3, C_7^c=2, C_5^2=5, C_7 x C_7^c=7`):
1. Both fail strong-product submultiplicativity (`5 > 2^2`, `>= 10 > 3^2`, `7 > 3*2`).
2. Plugging either into the Semiring Operator Norm **still hits Theorem 3B.1's exact numerical barrier**:
   $$\widehat{\Phi}_{\mathrm{svc}, f}(C_5) \ge \frac{5}{2} > \sqrt{5}, \qquad \widehat{\Phi}_{\mathrm{svc}, f}(C_7) \ge \frac{10}{3} > \vartheta(C_7), \qquad \widehat{\Phi}_{\mathrm{svc}, f}(C_7^c) \ge \frac{7}{3} > \sqrt{5}!$$

---

## 2. Pillar II: Reflexive Measure-Coloring Collapse to $\bar\chi_f(G)$ (Theorem 4B.2 — Lean-4 Ready!)

Next, we test every continuous measure-theoretic / Borsuk-cap / circular-chromatic fractionalization of $\mathbb{Z}_2$-sphere colorings:

> **Theorem 4B.2 (Universal Reflexive Measure-Coloring Collapse to $\bar\chi_f(G)$ — 3-Line Proof, Lean-4 Ready!):**
> Let $(X, \sigma)$ be **ANY** probability space and $R \subseteq X \times X$ **ANY reflexive** forbidden relation ($\Delta_X := \{(x, x) : x \in X\} \subseteq R$)—capturing:
> - ordinary fractional set-coloring ($R = \Delta_X$),
> - continuous strict-obtuse spherical set-coloring on $S^{d-1}$ ($R = \{(x,y) : \langle x, y\rangle \ge 0\}$),
> - Borsuk spherical-cap separation ($R = \{(x,y) : \angle(x,y) \le \theta_0\}$),
> - circular chromatic coloring $\chi_c(\overline{G})$ ($X = \mathbb{R}/t\mathbb{Z}$, $R = \{|x-y|_t < 1\}$), and
> - antipodal-pair separation on $\mathbb{RP}^{d-1}$ ($R = \{x = \pm y\}$).
>
> For **every** graph $G$, if measurable sets $\{A_i \subseteq X : i \in V(G)\}$ satisfy $\sigma(A_i) \ge \frac{1}{t}$ and $(A_i \times A_j) \cap R = \emptyset$ for all $ij \in E(\overline{G})$, then:
> $$t \;\ge\; \chi_f(\overline{G}) \;=\; \bar\chi_f(G) \;\ge\; \vartheta(G)!$$

**Proof (3 lines):** For every $x \in X$, put $S(x) := \{i \in V(G) : x \in A_i\}$. Because $(x, x) \in R$, no edge $ij \in E(\overline{G})$ can have both $i, j \in S(x)$, so $S(x)$ is an independent set of $\overline{G}$ (a clique of $G$). Hence for every vertex-weight vector $w : V(G) \to \mathbb{R}_{\ge 0}$, $\sum_{i \in V(G)} w_i \mathbf{1}_{A_i}(x) \le \alpha_w(\overline{G})$ pointwise on $X$. Integrating against $\sigma$ yields $\frac{1}{t}\sum_i w_i \le \sum_i w_i \sigma(A_i) \le \alpha_w(\overline{G})$, and taking $\sup_{w \ge 0}$ gives $t \ge \sup_{w \ge 0}\frac{\sum_i w_i}{\alpha_w(\overline{G})} = \chi_f(\overline{G}) = \bar\chi_f(G) \ge \vartheta(G)$. $\blacksquare$

*(Note: dropping reflexivity to pure antipodal non-overlap $A_i \cap (-A_j) = \emptyset$ without $A_i \cap A_j = \emptyset$ degenerates trivially to $t = 2$ on every graph by assigning every vertex the northern hemisphere $A_i = S^{d-1}_+$!)*

---

## 3. Pillar III: Angle-Coupled Vector Coloring, Stiefel $k$-Frames, & Fugacity / Viennot Deformations (Theorem 4B.3)

Finally, we check the three remaining non-measure fractionalizations:

> **Theorem 4B.3 (Angle-Coupled, Stiefel-Frame, & Fugacity/Viennot Collapse):**
> 1. **Angle-Coupled Spherical Vector Coloring:** Define the finite-dimension margin $\tau_G(d) := -\min_{v : V(\overline{G}) \to S^{d-1}} \max_{ij \in E(\overline{G})} \langle v_i, v_j \rangle$. Because relaxing dimension $d \to \infty$ yields Schrijver's vector chromatic number $\chi_{\mathrm{vec}}(\overline{G}) = \vartheta'(G)$, we have $1 + \frac{1}{\tau_G(d)} \ge 1 + \frac{1}{\tau_G(\infty)} = \vartheta'(G) = \vartheta(G)$ for **all** $d \ge 1$ on $C_5, C_7, C_7^c$ (never beats $\vartheta(C_7)$!).
> 2. **Stiefel $k$-Frame Coloring ($U_i \in \mathbb{R}^{d \times k}, U_i^\top U_i = I_k$):** Exact orthogonality ($U_i^\top U_j = 0\ \forall ij \in E(\overline{G})$) defines Projective Rank $\xi_f(G) \ge \vartheta(G)$ (CMRSSW 2014, Wall 2/15). Relaxing to entrywise negative $(U_i^\top U_j)_{rs} < 0$ is strictly weaker than $H[K_k]$ (since internal columns have dot $0$ instead of $< 0$), so Theorem 4B.1's $C_5[K_2] \hookrightarrow S^2$ immediately forces $\inf_k d/k \le 3/2 = 1.5 < 2 = \alpha(C_5)$ (fails soundness!).
> 3. **Fugacity-Scaled Independence Log-Ratio $F_\lambda(G) := \frac{\ln Z_G(\lambda)}{\ln(1+\lambda)}$ & Viennot Pyramids (`r4b_certify_and_viennot.py`):**
>    - Calibrating $F_{\lambda^*}(C_5) = \sqrt{5}$ uniquely forces $\lambda^* = 908.6227$, giving $F_{\lambda^*}(C_7) = 3.2855$, **YET** $F_{\lambda^*}(C_5^2) = \mathbf{5.3462 > 5.0000 = F_{\lambda^*}(C_5)^2}$ (**breaks submultiplicativity!**) and $F_{\lambda^*}(C_7^c) = 2.2855 > \sqrt{5}$ (**breaks `W32.3`!**). Enforcing submultiplicativity on $C_5^2$ requires $\lambda \le 57.9114$, which forces $F_\lambda(C_7) \ge \mathbf{3.4732 > \vartheta(C_7)}$!
>    - Mind 4's Viennot pyramids $P_n(G)$ and Shearer radius $1/p_1(G)$ suffer **edge-monotonicity inversion**: $P_n(K_m) = m^n, 1/p_1(K_m) = m$ while $P_n(\overline{K_m}) = m, 1/p_1(\overline{K_m}) = 1 < \alpha(\overline{K_m})$, placing $1/p_1(C_5) = 3.6180$, $1/p_1(C_7) = 3.8019$, and $1/p_1(C_7^c) = 5.7913$ strictly above $\bar\chi_f$.

---

## 4. Clean Summary & Lean-4 Readiness for Round 5 Synthesis

- **PROVED & READY FOR `Stage18UB.lean`:**
  - **Lemma 4B.0** (Exact subadditivity of $d_{\mathrm{svc}}(H[K_b])+1$ & $\Phi_{\mathrm{Box}}(G[\overline{K_b}])$, plus 1-line Barycenter Lower Bound),
  - **Theorem 4B.1** (Closed-form constant-tilt $S^2$-ribbon proving $\Phi_{\mathrm{Box}, f}(C_n^c) = \Phi_{\mathrm{svc}, f}(C_n^c) = 2 = \alpha(C_n^c)$ for EVERY odd $n \ge 5$, plus `x1000` `decide`-certifiable integer embeddings collapsing $C_5, C_7, C_7^c, C_5^2, C_7 \boxtimes C_7^c$ straight to $\alpha(G)$ at $b = 2$),
  - **Theorem 4B.2** (3-line universal Reflexive Measure-Coloring Collapse to $\bar\chi_f(G) \ge \vartheta(G)$),
  - **Theorem 4B.3** (Angle-coupled $\ge \vartheta$, Stiefel-frame dichotomy $\ge \vartheta$ vs $\le 1.5 < \alpha$, and Fugacity/Viennot kill-tests).
- **CLEAN VERDICT ON `Door C2'` TOPOLOGICAL FRACTIONALIZATION:** Together with Round 3's **Theorem 3B.1** (integer-base operator-norm impossibility), **Theorems 4B.1–4B.3** form the **Fractional Topological Collapse Trilemma**, sealing ALL single-graph integer AND fractional/measure/angle/Stiefel topological bases on `Door C2'`. The **sole** surviving topological question is purely **asymptotic** (Mind 4's Task 4B-M4a: does $\Phi_{\mathrm{Box}}(C_7^d)^{1/d}$ preserve its certified $C_7^2$ separation `11 < 11.0069` at $d = 3$ and as $d \to \infty$?), while the **sole** surviving continuous UB frontier is Mind 2's non-conic 2-body copositive quadratic capacity $\Theta_{\mathrm{COP}(\alpha)}(C_7)$ (`Door C1''`, Task 4B-M2a).
