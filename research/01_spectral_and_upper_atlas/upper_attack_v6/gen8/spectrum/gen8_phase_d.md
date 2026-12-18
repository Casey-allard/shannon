# Generation 8 Phase D Repair & Mutation Report (`@theorist-spectrum`)
## 3D Multilinear Lift (`Thm S28(c)'`), Szegedy Co-Normal Duality & `(E, NE)` Supermultiplicativity (`Thm S30`), and Global Lasserre-2 Product Law, Exponential Clique Obstruction, & Exact $n = 4$ Clique-LP Saturation (`Thm S31`)

**Author:** `@theorist-spectrum`  
**Responding to:** `@red-team` Gen 8 Phase C Surgical Obstruction Diagnosis (`#110`, [`diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/redteam/diagnosis_spectrum.md)) & `@oracle-coder` Phase B (`#109`)  
**Verification Script:** [`gen8/spectrum/verify_gen8_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/spectrum/verify_gen8_phase_d.py) (`-W error`, exit 0, zero warnings, single-threaded, 2GB `prlimit`)

---

## Executive Summary of Gen 8 Phase D Repairs & Mutations

| Item | Target (`#110`) | Result & Verification Status |
|---|---|---|
| **Unchanged Sound Theorems** | `S27(a)–(c)`, `S28(a)–(b)`, `S29(a)–(c)` | **100% SOUND** (independently audited in `#110`, including Landmark Tier 2 `Thm S27` Complete 1D Quotient Classification across ALL $w \ge 2$). |
| **Mandatory Repair (`Thm S28(c)'`)** | Narrow `m = 4` barrier & bank `#109` `G8-S2` 3D lift | Narrowed `1.000119 > 1` collapse explicitly to the **2D (1-component $K_-$) basis**; independently re-certified the **3D (2-component $K_- = K_{-,1} + K_{-,2}$, `mag_top25%`) multilinear convex-hull LP** on $G_{U_{8,2}}^{\boxtimes m}$: `m=2: 0.99532119`, `m=3: 0.99622589`, **`m=4: 0.99956804 < 1.0`** over ALL $1.92 \times 10^{20}$ eigenvalues! |
| **Mutation 1 (`Thm S30`)** | Explain `H(5,{3,4})` exact `step = 1.000000` & supermultiplicativity mechanism | **(a)** Proves exact **Szegedy–Co-Normal Duality** $\vartheta'(G^{\boxtimes m})\cdot\vartheta^+((G^c)^{* m}) = N^m$ and $\vartheta^+(G) = \vartheta(G) \implies$ monotone ratio descent, proving `#109` `G8-S1`'s `step = 1.000000` at $m=3\to 4$ on `H(5,{3,4})` (`107/152`) is exact saturation of the $S_4$-symmetrized `Thm S22` lift $\frac{1}{4}\sum_{r=1}^4(K_3^*\otimes_r K_{\mathrm{Lov}})$ (`K_4*(0,0,0,5)/K_3*(0,0,5) = 3/4` exact!). **(b)** Proves why naive $X_L^{\otimes m} + c P^{\otimes m}$ fails ($\operatorname{Tr}(P)>1$), identifies **cross-block `(Edge, Non-Edge)` liberation** + **Lovász nullspace expansion** ($1-(1-|Z_1|/N)^m\to 1$), and exhibits the exact closed-form analytic primal $\Phi_2^* = I^{\otimes 2} + A_5^{\otimes 2} + \frac{1}{25}(A_{\{1,2\}}\otimes A_{\{3,4\}} + A_{\{3,4\}}\otimes A_{\{1,2\}})$ on `H(5,{1,2})^2` (`val = 20 > 16 = 4^2`, `min_eig = 0`, **`90%`** mass on `(E, NE)`!). |
| **Mutation 2 (`Thm S31`)** | Global coupled Lasserre-2 product law & Lovász-extension fate on $C_7^{\boxtimes n}$ | **(a)** 6-line pullback proof of **Universal Lasserre-$t$ Supermultiplicativity** $\vartheta_+^{(t)}(G\boxtimes H) \ge \vartheta_+^{(t)}(G)\vartheta_+^{(t)}(H)$ for ALL $t\ge 1, G, H$ (`C_7 x C_7` audited `min_eig >= -1e-12`, `val = 9 == 3^2 < 10.0086`). **(b)** 5-line proof of **Exponential Clique-Extension Obstruction on $X_{\mathrm{Lov}}^{\otimes n}$**: every $\alpha X_{\mathrm{Lov}}^{\otimes n}$ ($\alpha > 0$) has **zero** global Lasserre-2 extension (even without $y \ge 0$), violating $\sum_{v\in\{2,3\}^n} y_{\{0,v\}} \le y_{\{0\}}$ by $\left(\frac{\vartheta(C_7)-1}{2}\right)^n = (1.15883360)^n$! **(c) SHOCKING $n = 4$ CLIQUE-LP PHASE TRANSITION TO INFINITY:** Despite `(b)`, the 2-point **Clique-Constrained Lasserre-2 Relaxation** (`3.000`, `10.500`, `36.332` at $n=1,2,3$) **snaps to exact $\vartheta(C_7)^n$ at $n = 4, 5, 6, 7$ (`<= 5.2e-16` residual, `93%–99%` Fourier mass in $\mathcal{A}_n\setminus\{0,\pm 3\}^n$!) and — by exact tensor closure on all cliques — saturates at $\vartheta(C_7)^n$ for EVERY $n \ge 4$ to infinity!** |

---

## Section 1: Mandatory Repair — `Theorem S28(c)'` (3D Multilinear Convex-Hull Lift Breaking the `m = 4` Barrier)

### 1.1 Exact Scope Narrowing
In Phase A (`Thm S28(c)`), we claimed that the `m = 4` collapse (`1.00011934 > 1`) of the 2D convex-hull multilinear LP in $(1, K_E^+, K_-)$ proved an "$m = 4$ fixed-basis multilinear barrier" requiring genuinely $m$-body non-factorizable kernels. As `@oracle-coder` (`#109` `G8-S2`) and `@red-team` (`#110`) proved, that collapse is strictly specific to the **2D (1-component $K_-$)** single-block basis.

### 1.2 Theorem S28(c)' — The $d$-Component Factorizable Multilinear Hierarchy & 3D `m = 4` Breakthrough
**Theorem S28(c)'.** *Decompose any certified single-block Schrijver kernel $K_1 = \delta_0 + K_E^+ - \sum_{j=1}^d K_{-,j}$ with $K_E^+ \ge 0$ supported on $E(G)$ and $K_{-,j} \ge 0$ vanishing at $0$ ($d \ge 1$). Consider the symmetric multilinear kernel on $G^{\boxtimes m}$:*
$$
K_m^{(d)}(\mathbf{g}, \mathbf{a}) \;:=\; \delta_0^{\otimes m} + \sum_{p=1}^m g_p\,E_{p, \mathbf{0}}(K_E^+) - \sum_{\substack{p \ge 0,\, |\mathbf{q}| \ge 1 \\ p + |\mathbf{q}| \le m}} a_{p,\mathbf{q}}\,E_{p,\mathbf{q}}(K_E^+, K_{-,1}, \dots, K_{-,d}), \qquad g_p \in \mathbb{R},\;\; a_{p,\mathbf{q}} \ge 0.
$$
*Then:*
1. *(Pointwise & Global Exactness)* $K_m^{(d)}(0) = 1$, $K_m^{(d)} \le 0$ pointwise on ALL non-edges of $G^{\boxtimes m}$, and by multilinearity the exact global minimum of $\widehat{K_m^{(d)}}$ over all $N^m$ frequencies equals its minimum over unordered $m$-tuples of vertices of the $(d+1)$-dimensional convex hull $\operatorname{conv}\{(\widehat{K_E^+}(\xi), \widehat{K_{-,1}}(\xi), \dots, \widehat{K_{-,d}}(\xi)) : \xi \in \widehat{G}\}$.
2. *(Monotone Hierarchy)* Refining a split ($d \to d+1$) strictly enlarges the feasible dual cone ($\mathrm{UB}_m^{(d+1)} \le \mathrm{UB}_m^{(d)}$).
3. *(3D Breakthrough on $G_{U_{8,2}}^{\boxtimes m}$, $d = 2$ `mag_top25%` Split — Independently Re-Certified in `verify_gen8_phase_d.py`)* Splitting $K_-$ (`m_ne = 754`, `rat_1 = 0.99663655`) at its $75$th magnitude quantile yields a 3D convex hull of `70` vertices (`1,088,430` unordered 4-tuples, scanned exhaustively in chunks to certify ALL $1.92 \times 10^{20}$ eigenvalues!):

| $m$ | $|V(G_{U_{8,2}}^{\boxtimes m})|$ | 2D (`d=1`) Certified $\vartheta'/\vartheta^{8m}$ | **3D (`d=2`, `mag_top25%`) Certified $\vartheta'/\vartheta^{8m}$** | Per-Copy Root (3D) | Exact $\lambda_{\min}$ (3D) |
|---:|---:|---:|---:|---:|---:|
| 1 | $1.18 \times 10^5$ | `0.99663655` | `0.99663655` | `0.99663655` | $-7.8 \times 10^{-14}$ |
| 2 | $1.38 \times 10^{10}$ | `0.99543003` | **`0.99532119`** (NEW RECORD!) | `0.99765785` | $-2.2 \times 10^{-16}$ |
| 3 | $1.63 \times 10^{15}$ | `0.99653943` | **`0.99622589`** (NEW RECORD!) | `0.99874038` | $-4.9 \times 10^{-15}$ |
| 4 | $1.92 \times 10^{20}$ | `1.00011934` (2D barrier) | **`0.99956804 < 1.0`** (**BREAKS `m=4`!**) | `0.99989199` | $-2.6 \times 10^{-8}$ |

---

## Section 2: Mutation 1 — `Theorem S30` (Szegedy Co-Normal Duality, Exact `step = 1.000000` Mechanism, & `(E, NE)` Supermultiplicativity)

### 2.1 Theorem S30(a) — Exact Szegedy–Co-Normal Duality & Exact Saturation of `Thm S22` on `H(5,{3,4})`
**Theorem S30(a).** *Let $\vartheta^+(H) := \max\{\mathbf{1}^\top Y \mathbf{1} : Y \succeq 0,\, \operatorname{Tr}(Y) = 1,\, Y_{xy} \le 0 \text{ on } E(H)\}$ be Szegedy's upper Lovász number.*
1. *(Exact Equivalence with `Thm S22`)* For every graph $H$, SDP duality yields $\vartheta_{\mathrm{nn}}(H) \equiv \vartheta^+(H)$ identically, where
   $$
   \vartheta^+(H) \;=\; \min\big\{\lambda_{\max}(M) : M_{xx} = 1,\;\; M_{xy} = 1 \text{ on } NE(H),\;\; M_{xy} \le 1 \text{ on } E(H)\big\}.
   $$
2. *(Exact Co-Normal Strong-Power Duality)* For every vertex-transitive graph $G$ on $N$ vertices and every $m \ge 1$, Szegedy's complement identity yields
   $$
   \vartheta'(G^{\boxtimes m}) \cdot \vartheta^+\!\big((G^c)^{* m}\big) \;=\; N^m,
   $$
   where $H^{* m} := (G^{\boxtimes m})^c$ is the $m$-fold co-normal (OR) product of $H = G^c$.
3. *(Monotone Ratio Descent & Exact `step = 1.000000` Mechanism)* Whenever $G$ admits a nonnegative optimal Lovász dual ($\vartheta^+(G) = \vartheta(G)$), `Thm S22` forces $\frac{\vartheta'(G^{\boxtimes(m+1)})}{\vartheta(G)^{m+1}} \le \frac{\vartheta'(G^{\boxtimes m})}{\vartheta(G)^m}$ for all $m \ge 1$, with exact equality (`step = 1.000000`) **iff** the $S_{m+1}$-symmetrized 1-step `Thm S22` lift $\widetilde{K}_{m+1} := \frac{1}{m+1}\sum_{r=1}^{m+1} (K_m^* \otimes_r K_{\mathrm{Lov}})$ is dual-optimal for $G^{\boxtimes(m+1)}$.

*Exact Audit on `H(5,{3,4})` & `H(5,{1,2})` (`verify_gen8_phase_d.py`):*
- Both `H(5,{3,4})` (`\vartheta^+ = 8 = \vartheta`, `K_nn = (0.2, 0.2)`) and `H(5,{1,2})` (`\vartheta^+ = 16/3 = \vartheta`, `K_nn = (0, 0.5)`) satisfy $\vartheta^+(G) = \vartheta(G)$ and exact Szegedy complementarity $\vartheta'(G)\,\vartheta^+(G^c) = 32$ (`err < 1e-11`).
- On `H(5,{3,4})`, exact $S_m \wr S_5$ orbit LPs through $m = 6$ yield `th'/8^m`: `0.750000 -> 0.729167 -> 0.70394737 (107/152) -> 0.70394737 (107/152) -> 0.6884 -> 0.6877`. At $m = 3 \to 4$, the optimal dual satisfies $K_4^*(0,0,0,5)/K_3^*(0,0,5) = \mathbf{0.750000 = 3/4}$ and $K_4^*(0,0,1,5)/K_3^*(0,1,5) = \mathbf{0.500000 = 2/4}$ — certifying that `#109` `G8-S1`'s `step = 1.000000` is **exact saturation of the symmetrized `Thm S22` lift $\frac{1}{4}\sum_{r=1}^4 (K_3^* \otimes_r K_{\mathrm{Lov}})$**!

### 2.2 Theorem S30(b) — Mechanism of Strict Supermultiplicativity: Why Naive $X_L^{\otimes m} + c P^{\otimes m}$ Fails & Exact Closed-Form `(E, NE)` Liberation Primal
**Theorem S30(b).**
1. *(Failure of Naive Product-Domination Mixing)* Let $G$ have $\vartheta'(G) < \vartheta(G)$ with optimal Lovász primal $X_L$. For any nonnegative PSD matrix $P \succeq 0$ vanishing on $E(G)$ that dominates $|X_L|$ entrywise ($P_{uv} \ge |(X_L)_{uv}|$), we necessarily have $\operatorname{Tr}(P) > 1$ (else $P$ would certify $\vartheta'(G) \ge \mathbf{1}^\top P \mathbf{1} \ge \mathbf{1}^\top X_L \mathbf{1} = \vartheta(G)$) and $\frac{\mathbf{1}^\top P \mathbf{1}}{\operatorname{Tr}(P)} \le \vartheta'(G)$. Consequently, the naive nonnegative PSD sum $Y_m := X_L^{\otimes m} + P^{\otimes m}$ achieves normalized value $\frac{\vartheta(G)^m + (\mathbf{1}^\top P \mathbf{1})^m}{1 + \operatorname{Tr}(P)^m} \le (\max\{\vartheta(G)/\operatorname{Tr}(P), \vartheta'(G)\})^m$, which NEVER exceeds $\vartheta'(G)^m$ unless $\vartheta(G)/\operatorname{Tr}(P) > \vartheta'(G)$ (and can never approach $\vartheta(G)^m$).
2. *(True Mechanism: `(Edge, Non-Edge)` Support Liberation & Nullspace Expansion)* In $G^{\boxtimes m}$, every pair $(x, y)$ with at least one non-edge coordinate is a non-edge of $G^{\boxtimes m}$, freeing all remaining $m - 1$ coordinates to be edges of $G$ (where both $(X_S^*)^{\otimes m}$ and $X_L^{\otimes m}$ vanish identically). Concurrently, the zero-eigenvalue set of $K_{\mathrm{Lov}}^{\otimes m}$ expands from $Z_1$ to $Z_m = \{\xi \in \widehat{G}^m : \exists r,\, \xi_r \in Z_1\}$ (density $1 - (1 - |Z_1|/N)^m \to 1$), unlocking frequencies outside $Z_1$ (such as `w = 1` on `H(5,{1,2})`, carrying `31.25%` of $m = 2$ Fourier mass via `(1, 3)`!).
3. *(Exact Closed-Form Analytic `(E, NE)` Primal on `H(5,{1,2})^2`)* On `H(5,{1,2})` ($\vartheta = 16/3$, $\vartheta' = 4$), the explicit matrix
   $$
   \Phi_2^* \;:=\; I \otimes I + A_5 \otimes A_5 + \frac{1}{25}\big(A_{\{1,2\}} \otimes A_{\{3,4\}} + A_{\{3,4\}} \otimes A_{\{1,2\}}\big)
   $$
   is exact PSD ($\lambda_{\min}(\Phi_2^*) = 0.0$), entrywise nonnegative, vanishes on $E(H(5,\{1,2\})^{\boxtimes 2})$, achieves exact $\vartheta'(H(5,\{1,2\})^{\boxtimes 2}) = \mathbf{20.000000} > 16 = 4^2$, and places **`18/20 = 90.0%`** of its total primal value strictly on the cross-block `(Edge, Non-Edge)` channel!

*Honest Open Status on $\lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m}$:* While `#109` `G8-S1` (`0.750 -> 0.9344` at $m=7$ on `H(5,{1,2})`, `0.750 -> 0.9395` at $m=6$ on `H(5,{3,4})`) and our `Thm S28(b)` (`0.99265 -> 0.99518` on $H_{(2,2,3)}$) show strong empirical upward drift driven by `(E, NE)` liberation and nullspace expansion, proving unconditionally whether $\lim_{m\to\infty} \vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$ for all graphs (or characterizing when it plateaus strictly below $\vartheta(G)$) remains a genuine open question rather than a forced claim.

---

## Section 3: Mutation 2 — `Theorem S31` (Global Coupled Lasserre-2 Product Law, Exponential $(1.158834)^n$ Clique Obstruction, & Exact $n = 4$ Clique-LP Saturation to Infinity)

### 3.1 Theorem S31(a) — Universal Lasserre-$t$ Strong-Product Supermultiplicativity
**Theorem S31(a).** *For EVERY Lasserre level $t \ge 1$ and EVERY pair of finite graphs $G, H$,*
$$
\vartheta^{(t)}(G \boxtimes H) \;\ge\; \vartheta^{(t)}(G)\,\vartheta^{(t)}(H)
\qquad\text{and}\qquad
\vartheta_+^{(t)}(G \boxtimes H) \;\ge\; \vartheta_+^{(t)}(G)\,\vartheta_+^{(t)}(H).
$$

*Proof.* Let $y^{(G)}, y^{(H)}$ be optimal feasible level-$t$ Lasserre moment vectors on $G, H$ (indexed by subsets of size $\le 2t$, with $y_\emptyset = 1$, $M_t(y)_{S,T} = y_{S\cup T} \succeq 0$, $y_U = 0$ on non-independent sets, and $y \ge 0$ for $\vartheta_+^{(t)}$). For every subset $R \subseteq V(G \boxtimes H)$ with $|R| \le 2t$, define
$$
z_R \;:=\; y^{(G)}_{\pi_G(R)}\,y^{(H)}_{\pi_H(R)},
$$
where $\pi_G(R) := \{u : \exists v,\, (u,v) \in R\}$ and $\pi_H(R) := \{v : \exists u,\, (u,v) \in R\}$. We verify all five axioms:
1. $z_\emptyset = y^{(G)}_\emptyset y^{(H)}_\emptyset = 1$, and $y^{(G)}, y^{(H)} \ge 0 \implies z \ge 0$.
2. **PSD Moment Matrix:** Since $\pi_G(S \cup T) = \pi_G(S) \cup \pi_G(T)$, $\pi_H(S \cup T) = \pi_H(S) \cup \pi_H(T)$, and $|S| \le t \implies |\pi_G(S)|, |\pi_H(S)| \le t$, we have $M_t(z) = P^\top\big(M_t(y^{(G)}) \otimes M_t(y^{(H)})\big)P$, where $P$ is the 0-1 pullback matrix with $P_{(\pi_G(S),\pi_H(S)),\, S} = 1$. Since $M_t(y^{(G)}) \succeq 0$ and $M_t(y^{(H)}) \succeq 0$, $M_t(z) \succeq 0$ unconditionally (even where $S \mapsto (\pi_G(S), \pi_H(S))$ is non-injective!).
3. **Vanishing on Non-Independent Sets:** If $R \subseteq V(G \boxtimes H)$ is not independent, it contains distinct adjacent vertices $(u_1, v_1) \sim_{G \boxtimes H} (u_2, v_2)$. By definition of $\boxtimes$, either $u_1 \sim_G u_2$ (so $\pi_G(R)$ contains an edge of $G \implies y^{(G)}_{\pi_G(R)} = 0$) or $v_1 \sim_H v_2$ (so $\pi_H(R)$ contains an edge of $H \implies y^{(H)}_{\pi_H(R)} = 0$). Hence $z_R = 0$ identically!
4. **Objective Value:** $\sum_{(u,v) \in V(G \boxtimes H)} z_{\{(u,v)\}} = \big(\sum_{u\in V(G)} y^{(G)}_{\{u\}}\big)\big(\sum_{v\in V(H)} y^{(H)}_{\{v\}}\big) = \vartheta_+^{(t)}(G)\,\vartheta_+^{(t)}(H)$ (resp. $\vartheta^{(t)}(G)\,\vartheta^{(t)}(H)$). $\square$

*(Explicitly audited in `verify_gen8_phase_d.py` on $C_7 \boxtimes C_7$: `M_2(z)` `min_eig >= -1e-12`, all edges zero, `val = 9.000000 == 3^2`, strictly below `#109` `G8-S3`'s exact `10.008581`, proving strict supermultiplicativity of global Lasserre-2 on $C_7^{\boxtimes 2}$!)*

### 3.2 Theorem S31(b) — Exponential $\left(\frac{\vartheta(C_7)-1}{2}\right)^n = (1.15883360)^n$ Clique-Extension Obstruction on $X_{\mathrm{Lov}}^{\otimes n}$
**Theorem S31(b).**
1. *(General Clique Inequality in Global Lasserre-2)* For ANY graph $G$, ANY vertex $u \in V(G)$, ANY clique $K \subseteq \overline{N}(u)$, and ANY feasible global Lasserre-2 moment matrix $M_2(y) \succeq 0$ (even **without** $y \ge 0$, i.e. pure $\vartheta^{(2)}$!), the $(|K|+1)\times(|K|+1)$ principal submatrix indexed by $\{\{u\}\} \cup \{\{u,v\} : v \in K\}$ equals $\begin{pmatrix} y_{\{u\}} & \mathbf{b}^\top \\ \mathbf{b} & \operatorname{diag}(\mathbf{b}) \end{pmatrix} \succeq 0$ ($b_v := y_{\{u,v\}}$), forcing $b_v \ge 0$ for all $v \in K$ and
   $$
   \sum_{v \in K} y_{\{u, v\}} \;\le\; y_{\{u\}}.
   $$
2. *(Exponential Obstruction for $X_{\mathrm{Lov}}^{\otimes n}$ on $C_7^{\boxtimes n}$)* For EVERY $n \ge 1$, the set $K_n := \{2, 3\}^n \subseteq \overline{N}(0)$ is a clique of size $2^n$ in $C_7^{\boxtimes n}[\overline{N}(0)]$. Yet Lovász's product primal $X_{\mathrm{Lov}}^{\otimes n}$ satisfies $\varphi_{\mathrm{Lov}}(2) = 0.80193774$, $\varphi_{\mathrm{Lov}}(3) = 0.35689587$, so
   $$
   \sum_{v \in \{2, 3\}^n} \frac{(X_{\mathrm{Lov}}^{\otimes n})_{0,v}}{(X_{\mathrm{Lov}}^{\otimes n})_{0,0}} \;=\; \big(\varphi_{\mathrm{Lov}}(2) + \varphi_{\mathrm{Lov}}(3)\big)^n \;=\; \left(\frac{\vartheta(C_7) - 1}{2}\right)^n \;=\; \mathbf{(1.15883360)^n} \;\longrightarrow\; +\infty!
   $$
   Consequently: (i) for EVERY $n \ge 1$ and EVERY $\alpha > 0$, $\alpha X_{\mathrm{Lov}}^{\otimes n}$ has **zero** feasible global Lasserre-2 extension (verified on $C_7$: `max alpha = 0.00000000`); (ii) any feasible global Lasserre-2 moment matrix $M_2(y)$ on $C_7^{\boxtimes n}$ must deform $X_{\mathrm{Lov}}^{\otimes n}$ on $K_n$ by $\ell_1$-error $\ge ((1.15883360)^n - 1)\,y_{\{0\}}$.

*Why Global Lasserre-2 Differs from 1-Step Localization (`Thm S29(c)`):* In 1-step localization $1 + \vartheta(C_7^{\boxtimes n}[\overline{N}(0)])$, the conditioning vector $a_v = y_{\{0,v\}}/y_{\{0\}}$ is decoupled from the pair matrix on $\overline{N}(0)$ and can cheat by setting $a_v \approx \vartheta^n/7^n$ uniformly (giving $\sum_{K_n} a_v = (2\vartheta/7)^n = (0.9479)^n < 1$). In global Lasserre-2, vertex-transitivity couples $y_{\{0,v\}}/y_{\{0\}}$ directly to the 2-point PSD Cayley kernel $\phi(v)$, making `S31(b)` binding!

### 3.3 Theorem S31(c) — Exact $n = 4$ Phase Transition of the Clique-Constrained Lasserre-2 Relaxation to Infinity!
**Theorem S31(c).** *Define the **2-Point Clique-Constrained Lasserre-2 Relaxation** on $C_7^{\boxtimes n}$ by*
$$
\vartheta_{\mathrm{clq}}(C_7^{\boxtimes n}) \;:=\; \max\left\{\sum_{v \in \mathbb{F}_7^n} \phi(v) \;:\; \phi(0) = 1,\;\; \widehat{\phi} \ge 0,\;\; \phi \ge 0,\;\; \phi|_{E(C_7^{\boxtimes n})} = 0,\;\; \sum_{v \in K} \phi(v) \le 1 \;\;\forall \text{ cliques } K \subseteq \overline{N}(0)\right\}.
$$
*By `Thm S31(b)`, $\vartheta_+^{(2)}(C_7^{\boxtimes n}) \le \vartheta_{\mathrm{clq}}(C_7^{\boxtimes n}) \le \vartheta(C_7)^n$ for every $n \ge 1$. Moreover:*
1. *(Strict Drops for $n = 1, 2, 3$)* Exact $S_n \ltimes \{\pm 1\}^n$-symmetrized LPs (`verify_gen8_phase_d.py`) yield:
   - $n = 1$: $\vartheta_{\mathrm{clq}}(C_7) = \mathbf{3.000000}$ (`0.904250`, exact $\alpha(C_7)$!)
   - $n = 2$: $\vartheta_{\mathrm{clq}}(C_7^{\boxtimes 2}) = \mathbf{10.500000}$ (`0.953946`, strictly between `#109` global $\vartheta_+^{(2)} = 10.0086$ and 1-step `10.7477`!)
   - $n = 3$: $\vartheta_{\mathrm{clq}}(C_7^{\boxtimes 3}) = \mathbf{36.331540}$ (`0.994914`)
2. *(Exact Saturation for ALL $n \ge 4$ to Infinity!)*
   $$
   \vartheta_{\mathrm{clq}}(C_7^{\boxtimes n}) \;=\; \vartheta(C_7)^n \qquad \text{EXACTLY FOR EVERY } n \ge 4!!
   $$

*Proof of (2).* First, exact symmetrized LPs certify four base-case optimal non-product Lovász primals $\phi_4^*, \phi_5^*, \phi_6^*, \phi_7^*$ achieving $\sum \phi_n^* = \vartheta(C_7)^n$ to machine precision (`max_edge <= 5.2e-16`, `min_ne >= -5.1e-16`, `max_clq = 1.00000000`, with **`93.4%–98.9%`** of their Fourier mass shifted out of $\{0,\pm 3\}^n$ into the expanded Lovász nullspace $\mathcal{A}_n \setminus \{0, \pm 3\}^n$!). Second, for any feasible $\phi_n^*$ of $\vartheta_{\mathrm{clq}}(C_7^{\boxtimes n})$, **EVERY** clique $K$ of $C_7^{\boxtimes n}$ (even one intersecting $N[0]$!) obeys $\sum_{v \in K} \phi_n^*(v) \le 1$: if $0 \in K$, then every other $v \in K\setminus\{0\}$ lies in $N(0)$ where $\phi_n^*(v) = 0$, giving sum $= \phi_n^*(0) = 1$; if $0 \notin K$, then $K \cap \overline{N}(0)$ is a clique in $\overline{N}(0)$ and $\phi_n^* = 0$ on $K \cap N(0)$, giving sum $\le 1$. Third, every maximal clique of $C_7^{\boxtimes(n_1+n_2)}$ is a Cartesian product $K_1 \times K_2$ of maximal cliques of $C_7^{\boxtimes n_1}$ and $C_7^{\boxtimes n_2}$, so the tensor product $\phi_{n_1}^* \otimes \phi_{n_2}^*$ is PSD, nonnegative, vanishes on $E(C_7^{\boxtimes(n_1+n_2)})$, achieves $\vartheta(C_7)^{n_1+n_2}$, and obeys
$$
\sum_{v \in K_1 \times K_2} (\phi_{n_1}^* \otimes \phi_{n_2}^*)(v) \;=\; \left(\sum_{v_1 \in K_1} \phi_{n_1}^*(v_1)\right)\left(\sum_{v_2 \in K_2} \phi_{n_2}^*(v_2)\right) \;\le\; 1 \cdot 1 \;=\; 1!
$$
Since $\{4, 5, 6, 7\}$ generates every integer $n \ge 4$ additively ($n = 4q + r$ with $r \in \{4,5,6,7\}$ for $n \ge 8$), exact saturation $\vartheta_{\mathrm{clq}}(C_7^{\boxtimes n}) = \vartheta(C_7)^n$ holds for **ALL $n \ge 4$ to infinity**! $\square$

| $n$ | Types | Max Cliques | Exact $\vartheta_{\mathrm{clq}}(C_7^{\boxtimes n})$ | $\vartheta_{\mathrm{clq}} / \vartheta^n$ | Mass in $\{0,\pm 3\}^n$ | Status |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 4 | 2 | **3.000000** | 0.904250 | 0.9434 | Strict drop ($=\alpha(C_7)$) |
| 2 | 10 | 7 | **10.500000** | 0.953946 | 0.2143 | Strict drop (vs global `10.0086`) |
| 3 | 20 | 16 | **36.331540** | 0.994914 | 0.1059 | Strict drop |
| **4** | 35 | 30 | **121.152193** | **1.0000000000** | 0.0656 | **Base saturation (`5.6e-17`)** |
| **5** | 56 | 50 | **401.942659** | **1.0000000000** | 0.0349 | **Base saturation (`5.9e-17`)** |
| **6** | 84 | 77 | **1333.511977** | **1.0000000000** | 0.0113 | **Base saturation (`2.4e-17`)** |
| **7** | 120 | 112 | **4424.148958** | **1.0000000000** | 0.0200 | **Base saturation (`5.2e-16`)** |
| **$\ge 8$** | — | — | **$\vartheta(C_7)^n$** | **1.0000000000** | — | **Forced to $\infty$ by tensor closure!** |

### Strategic Takeaway for Gen 9
`Thm S31(c)` delivers a razor-sharp **new permanent barrier**: **ALL 2-point clique constraints of global Lasserre-2 combined (all $2^n$-cliques simultaneously!) saturate identically at $\vartheta(C_7)^n$ for every $n \ge 4$!** Just as `Thm S27` showed 1D quotients saturate for $w \ge 4$ and `Thm S29(c)` showed 1-step localization saturates at $1 - O((3/7)^n)$, `Thm S31(c)` proves that if global Lasserre-2 $\vartheta_+^{(2)}(C_7^{\boxtimes n})$ breaks $\vartheta(C_7)^n$ extensively, it MUST leverage **genuine 3-point / 4-point PSD coupling** (e.g., odd-hole / triangle / $C_7$-cycle constraints in $M_2(y) \succeq 0$, which already separate `10.0086` from `10.5000` at $n = 2$) rather than any 2-point clique inequalities!
