# Cycle 25 Target A (`@inventor-algebra`): Weak-Clique 3-Tensor Obstructions, CLP/Tao $\mathbb{F}_7^n$ Degree Barriers, and Exact $(1-\zeta_7)$-adic Fourier / Ax–Katz Structure

**Companion script:** [verify_cycle25_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/verify_cycle25_algebra.py)  
**Verified output JSON:** [cycle25_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra_results.json)  
**Plan:** [CYCLE25_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/CYCLE25_PLAN.md)  
**Archive & Prior Barriers:** [PRIOR_WORK_ARCHIVE_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md), [PRIOR_BARRIERS_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md)  
**Cross-checked Probe 1:** [probe_quantum_indep_and_weak_tensors_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/coder/probe_quantum_indep_and_weak_tensors_results.json)

---

## Executive Summary & Mandate Compliance (Option 1)

Cycle 25 Target A resolves the two algebraic/combinatorial fronts (`M25-A1` and `M25-A2`) designed to avoid redundant lower-bound bumping and isolate strictly Option-1-relevant mechanisms for proving $\Theta(C_7) \le \sqrt{7+2\sqrt{7}} \approx 3.3176672074$ or breaking below `3.317667`:

1. **`M25-A1` (`Thm A25.1` — Weak-Clique Non-Product 3-Tensors & CLP/Tao $\mathbb{F}_7^n$ Slice Rank):**
   - **G3 failure & exact field-independent threshold:** The weak-clique fitting class $\mathcal{T}_{\mathrm{weak}}(G)$ fails strong-product closure (`G3`) via the explicit $3$-point witness `{(0,0), (2,1), (1,3)}` in $C_5 \boxtimes C_7$ (`product_val = 1.0`). Extending [PRIOR_BARRIERS_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md) (`Thm 12` and `Thm W26.3(c)`), **`Thm A25.1a`** gives a 5-line proof that $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(C_5) = 3$ over **every** field $\mathbb{F}$ (closing finite fields, $\mathbb{R}$, and $\mathbb{C}$ simultaneously).
   - **Bounded vs. unbounded warning:** Over $\mathbb{R}$, unbounded L-BFGS-B recovers fake slice-rank-2 approximations on $C_5$ (`err = 7e-08`, `max_abs_param = 4455.65`) via $1/\epsilon^K$ border-rank blowup, whereas bounded-parameter screens (`|x| <= 6`) fail at `(1,1,0)` on $C_5$ (`0.027228`), `(1,1,1)` on $C_7$ (`0.534079`), `(3,3,2)` on $C_5^{\boxtimes 2}$ (`3.1338845142`), `(4,4,3)` on $C_7^{\boxtimes 2}$ (`36.4378018514`), and `(3,2,2)` on `Haemers27` (`12.9718282364`, where explicit mod-2 Haemers matrix gives $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}_2}(\mathrm{Haemers27}) \le 7$).
   - **CLP/Tao $\mathbb{F}_7^n$ degree obstruction (`Thm A25.1b`):** Applying Alon–Füredi (1993) to $g(x^{(1)}) := P(x^{(1)}, 0, \dots, 0)$ vanishing on $\{0,2,3,4,5\}^n \setminus \{0\}$ with $g(0) \neq 0$ forces $\deg(P) \ge 4n$ for every $k \ge 2$ and $n \ge 1$. Even at `k = 3` (`4.800575 > 3.317667`) and `k = 4` (`3.965093 > 3.317667`), the Alon–Füredi floor already exceeds `3.317667`; exact $n=1$ LP/rank minimization yields `D_min(1, 3) = 6` (`nnz_monos = 33`) and `D_min(1, 4) = 8` (`nnz_monos = 136`), both giving asymptotic Tao slice-rank rate `6.156206`, and at `n = 2, k = 3` exact linear solves prove `D <= 7` is infeasible (`D_6` rank `925 > 924`, `D_7` rank `1167`, hence `D_min(2, 3) >= 8`).
2. **`M25-A2` (`Thm A25.2` — $(1-\zeta_7)$-adic Fourier Valuation & $\mathbb{F}_7[x_1,\dots,x_n]$ Ax–Katz Dichotomy):**
   - In $\mathbb{Z}[\zeta_7]$ with prime ideal $\mathfrak{p} = (1-\zeta_7)$, **`Thm A25.2`** proves $\widehat{\mathbf{1}_I}(\xi) \equiv |I| \pmod{\mathfrak{p}}$ for every character $\xi \in \mathbb{F}_7^n$ (extending `Thm S16.3`, `Thm G13 / Cor G13b`, and `Thm S42`), so $7 \nmid |I|$ forces $\nu_{\mathfrak{p}}(\widehat{\mathbf{1}_I}(\xi)) = 0$ identically (`C7_p4_best108`: `val_hist = {"0": 2400}`) while shift-invariant `C7_p4_shift105` ($105 = 7 \times 15$) jumps to uniform valuation $6 = \nu_{\mathfrak{p}}(7)$ on all `342` non-vanishing characters (`val_hist = {"inf_zero": 2058, "6": 342}`), and a non-shift size-7 independent set `C7_sq_I7_sub` in $C_7^{\boxtimes 2}$ exhibits $\nu_{\mathfrak{p}} = 1$ (`val_hist = {"1": 42, "inf_zero": 6}`).
   - On $\mathbb{F}_7^n$, the unique indicator polynomial $\mathbf{1}_I \in \mathbb{F}_7[x_1,\dots,x_n]$ has `x_1^6 ... x_n^6` coefficient $(-1)^n |I| \bmod 7$: hence $\deg_{\mathbb{F}_7}(\mathbf{1}_I) = 6n$ iff $7 \nmid |I|$ (`C7_p4_best108`: `max_deg = 24, top_6666_coeff = 3`; `C7_p4_shift105`: `max_deg = 18, top_6666_coeff = 0`), and any defining polynomial system $\{P_1, \dots, P_m\}$ over $\mathbb{F}_7$ must satisfy the Chevalley–Warning / Ax–Katz degree floor $\sum_{j=1}^m \deg(P_j) \ge n$.

---

## 1. `M25-A1`: Weak-Clique 3-Tensors $\mathcal{T}_{\mathrm{weak}}(G)$ & CLP/Tao $\mathbb{F}_7^n$ Degree Barriers (`Thm A25.1`)

### 1.1 Definitions & Prior-Barrier Context (`Thm 12`, `Thm W26.3(c)`)

For a graph $G = (V, E)$, define the weak-clique 3-tensor class over a field $\mathbb{F}$:
$$
\mathcal{T}_{\mathrm{weak}}^{\mathbb{F}}(G)
:= \left\{ T \in \mathbb{F}^{V \times V \times V} \;\middle|\;
\begin{array}{l}
T(x, x, x) \neq 0 \quad \forall x \in V, \\
T(x, y, z) = 0 \quad \text{whenever } \{x, y, z\} \text{ is an independent set of size } \ge 2
\end{array}
\right\},
$$
i.e., $T(x, y, z) = 0$ whenever $x, y, z \in V$ are pairwise non-adjacent and $|\{x, y, z\}| \ge 2$ (allowing arbitrary entries when at least one pair in $\{x, y, z\}$ is an edge of $G$). Let $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(G) := \min_{T \in \mathcal{T}_{\mathrm{weak}}^{\mathbb{F}}(G)} \operatorname{srank}_{\mathbb{F}}(T)$ denote the minimum 3-tensor slice rank over $\mathbb{F}$.

By the standard sandwich inequality,
$$
\alpha(G) \;\le\; \operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(G) \;\le\; \operatorname{minrk}_{\mathbb{F}}(G) \;\le\; \overline{\chi}(G),
$$
since any $\mathbb{F}$-fitting matrix $M \in \mathbb{F}^{V \times V}$ yields a weak-clique fitting 3-tensor via $T(x,y,z) := M(x,y)\delta_{y,z}$ with slice rank at most $\operatorname{rank}_{\mathbb{F}}(M)$ (and any clique cover gives a diagonal/block fitting matrix).

This directly extends two sealed barriers recorded in [PRIOR_BARRIERS_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md):
- **`Thm 12`:** Universal `(1,1,1)` weakly-fitting 3-clique-cover forces $\overline{\chi}(G) \le 3$, and exact weak slice rank over $\mathbb{F}_2$ and $\mathbb{F}_3$ satisfies $\operatorname{wsr}_{\mathbb{F}_2}^{(3)}(C_7) = \operatorname{wsr}_{\mathbb{F}_3}^{(3)}(C_7) = 4$.
- **`Thm W26.3(c)`:** $\mathcal{W}_3(C_5)$ and $\mathcal{W}_3(C_7)$ fail $\boxtimes$-closure (`G3`) via `(0,1,3) x (0,3,1)`, and bounded-norm (`||T||_F <= 20`) real optimization yields zero solutions at rank $\le 3$ or $F < 4$ (pure border-rank divergence).

### 1.2 Explicit `G3` Counterexample & `Thm A25.1a` (Field-Independent Proof)

**Proposition (Failure of `G3` for $\mathcal{T}_{\mathrm{weak}}$).**
Let $T_{C_5} \in \mathcal{T}_{\mathrm{weak}}(C_5)$ and $T_{C_7} \in \mathcal{T}_{\mathrm{weak}}(C_7)$ be arbitrary admissible weak-clique tensors supported on cyclic triangles/edges (in particular the indicator weak-clique tensors $T_{\mathrm{weak}}(G)$). In $C_5 \boxtimes C_7$, consider the 3-tuple of vertices:
$$
p_1 = (0, 0), \qquad p_2 = (2, 1), \qquad p_3 = (1, 3).
$$
Then $\{0, 2, 1\}$ has an edge $\{1, 2\}$ in $C_5$ (so $T_{C_5}(0, 2, 1) = 1$) and $\{0, 1, 3\}$ has an edge $\{0, 1\}$ in $C_7$ (so $T_{C_7}(0, 1, 3) = 1$), giving $(T_{C_5} \otimes T_{C_7})(p_1, p_2, p_3) = 1.0 \neq 0$. Yet in $C_5 \boxtimes C_7$, $\{p_1, p_2, p_3\}$ is a size-3 **independent set** (every pair differs by at least distance $2$ in at least one factor: $0 \not\sim 2$ in $C_5$, $0 \not\sim 3$ in $C_7$, and $1 \not\sim 3$ in $C_7$). Hence $T_{C_5} \otimes T_{C_7} \notin \mathcal{T}_{\mathrm{weak}}(C_5 \boxtimes C_7)$, and $\operatorname{srank}_{\mathrm{weak}}$ is **not** $\boxtimes$-submultiplicative (`G3` fails). Verified in `thm_a25_1_weak_tensors_and_clp.g3_counterexample_C5xC7`.

**Theorem A25.1a (`srank_weak^F(C_5) = 3` over EVERY field $\mathbb{F}$).**
*For every field $\mathbb{F}$ (regardless of characteristic), $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(C_5) = 3$. In particular, no slice-rank-2 tensor in $\mathcal{T}_{\mathrm{weak}}^{\mathbb{F}}(C_5)$ exists, even without a $(1,1,0)$ or $(2,0,0)$ restriction.*

*Proof.* By symmetry of slice permutations, if $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(C_5) \le 2$ then at least two modes appear, or both slices lie in one mode (impossible since diagonal slices would force rank-2 matrices on $C_5$, whereas $\operatorname{minrk}_{\mathbb{F}}(C_5) = 3$ for every $\mathbb{F}$). Thus any counterexample has the form
$$
T(i, j, k) = u(i) M(j, k) + v(j) N(i, k) \in \mathcal{T}_{\mathrm{weak}}^{\mathbb{F}}(C_5)
$$
(the `(1,1,0)` slice split; `(2,0,0)` fails already on $T(i,i,i) \neq 0$ because a single-mode sum $u(i)M(j,k)$ has $T(i,y,y) = 0$ on non-edges, forcing $M(y,y)=0$, contradiction). Fix $T \in \mathcal{T}_{\mathrm{weak}}^{\mathbb{F}}(C_5)$ with vertices $\mathbb{Z}_5$:
1. **Case 1 (some $u(i) = 0$, WLOG $u(0) = 0$):** Since $T(0, 0, 0) = v(0) N(0, 0) \neq 0$, we have $v(0) \neq 0$. For $j \in \{2, 3\}$ (non-neighbors of $0$), $0 = T(0, j, 0) = 0 \cdot M(j, 0) + v(j) N(0, 0)$, and since $N(0,0) \neq 0$ we get $v(2) = v(3) = 0$. From $T(2, 2, 2) \neq 0$ and $T(3, 3, 3) \neq 0$, we obtain $u(2) \neq 0$, $u(3) \neq 0$, $M(2,2) \neq 0$, and $M(3,3) \neq 0$. Then $0 = T(4, 2, 2) = u(4) M(2, 2) + 0$ gives $u(4) = 0$. Since $T(4, 4, 4) \neq 0$, we have $v(4) \neq 0$ and $N(4, 4) \neq 0$. Now $0 = T(4, 1, 4) = 0 + v(1) N(4, 4)$ gives $v(1) = 0$. Finally $T(1, 1, 1) \neq 0$ implies $u(1) \neq 0$, whence $T(1, 3, 3) = u(1) M(3, 3) + v(3) N(1, 3) = u(1) M(3, 3) \neq 0$, contradicting $\{1, 3\} \notin E(C_5)$!
2. **Case 2 (all $u(i) \neq 0$ and all $v(j) \neq 0$):** Rescale $\widetilde{T}(i, j, k) := \frac{T(i, j, k)}{u(i) v(j)} = \widetilde{M}(j, k) + \widetilde{N}(i, k)$, where $\widetilde{M}(j, k) := M(j, k)/v(j)$ and $\widetilde{N}(i, k) := N(i, k)/u(i)$. Fix $k = 0$ and choose $y = 2$, which is non-adjacent to $0$ in $C_5$. Because $\{0, 2\}$ is a non-edge, $(0, 2, 0)$, $(2, 0, 0)$, and $(2, 2, 0)$ each span the independent set $\{0, 2\}$ of size $2$, so $\widetilde{T}(0, 2, 0) = \widetilde{T}(2, 0, 0) = \widetilde{T}(2, 2, 0) = 0$. By the alternating 2x2 sum identity for $\widetilde{M}(j, 0) + \widetilde{N}(i, 0)$,
$$
\widetilde{T}(0, 0, 0) = \widetilde{T}(0, 2, 0) + \widetilde{T}(2, 0, 0) - \widetilde{T}(2, 2, 0) = 0 + 0 - 0 = 0,
$$
contradicting $T(0, 0, 0) \neq 0$.

Therefore no slice-rank-2 decomposition exists over any field $\mathbb{F}$, while the clique-cover / indicator identity $T(i,j,k) = \delta_{ij}\delta_{jk}$ has slice rank $\le 5$ and `minrk(C_5) = 3` gives $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(C_5) = 3$. $\square$

### 1.3 Computational Verification Across $\mathbb{F}_2, \mathbb{F}_7, \mathbb{R}$ (`CP-SAT` & Bounded vs. Unbounded)

Every finite-field CP-SAT decision check (`<= 1.5s`) and bounded real L-BFGS-B screen (`|x| <= 6`) confirms `Thm A25.1a` and maps the gap between $\alpha(G)$ and $\operatorname{srank}_{\mathrm{weak}}(G)$ across all 6 benchmark graphs (`C5`, `C7`, `C7_compl`, `C5_sq`, `C7_sq`, `Haemers27`):

| Graph | $N$ | $\alpha(G)$ | $\overline{\chi}(G)$ | $\mathbb{F}_2$ & $\mathbb{F}_7$ CP-SAT (`exact`) | Bounded Real `|x|<=6` (`err`, `max|x|`) | Exact Status |
| :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| `C5` | 5 | 2 | 3 | `(1,1,0): INFEASIBLE`, `(2,0,0): INFEASIBLE` ($\mathbb{F}_2$); `(1,1,0): INFEASIBLE`, `(1,1,1): OPTIMAL` ($\mathbb{F}_7$) | `(1,1,0) -> 0.027228 (6.0)`<br>`(1,1,1) -> 1e-10 (1.199)` | $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(C_5) = 3$ for all $\mathbb{F}$ (`Thm A25.1a`) |
| `C7_compl` | 7 | 2 | 3 | `(1,1,0): INFEASIBLE` ($\mathbb{F}_2, \mathbb{F}_7$); `(1,1,1): OPTIMAL` ($\mathbb{F}_7$) | `(1,1,0) -> 0.029203 (6.0)`<br>`(1,1,1) -> 0.0 (1.457)` | $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(\overline{C_7}) = 3$ (`(1,1,1)`) |
| `C7` | 7 | 3 | 4 | `(1,1,1): INFEASIBLE`, `(2,0,1): INFEASIBLE` ($\mathbb{F}_2$); `(2,1,1): OPTIMAL` ($\mathbb{F}_2, \mathbb{F}_7$) | `(1,1,1) -> 0.534079 (6.0)`<br>`(2,1,1) -> 2e-10 (2.569)` | $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(C_7) = 4$ over $\mathbb{F}_2, \mathbb{F}_7$ (`Thm 12`, `Thm W26.3(c)`) |
| `C5_sq` | 25 | 5 | 8 | $\le \operatorname{minrk}_{\mathbb{F}_2}(C_5^{\boxtimes 2}) = 8$ | `(2,2,1) -> 10.057381`<br>`(3,3,2) -> 3.1338845142` | No bounded rank $\le 8$ found below 8 (`minrk=8`) |
| `Haemers27` | 27 | 6 | 9 | Explicit mod-2 $(A_{\mathrm{h27}}+I)$ matrix has $\operatorname{rank}_{\mathbb{F}_2} = 7$ | `(2,2,2) -> 13.61935`<br>`(3,2,2) -> 12.9718282364` | $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}_2}(\mathrm{Haemers27}) \le 7$ (`6 <= srank <= 7`) |
| `C7_sq` | 49 | 10 | 14 | $\le \overline{\chi}(C_7^{\boxtimes 2}) = 14$ | `(4,3,3) -> 37.368305`<br>`(4,4,3) -> 36.4378018514` | No bounded rank $\le 11$ solution (`max|x| <= 6`) |

**Unbounded Border-Rank Trap (`c5_unbounded_border_rank2`):** Without parameter bounds, L-BFGS-B on $C_5$ with split `(1,1,0)` drives residual error to `7e-08` while exploding parameters to `max_abs_param = 4455.65` (consistent with `Thm W26.3(c)`). Any tensor family with unbounded $\epsilon^{-K}$ cancellations on non-product supports blows up at rate $\epsilon^{1-K(n-1)}$ in $n$-fold powers, confirming that **unbounded finite-$n$ numerical weak-tensor slice-rank fits are invalid without an explicit coordinate/norm bound or exact algebraic certificate**.

### 1.4 `Thm A25.1b`: Alon–Füredi $D \ge 4n$ & Exact CLP/Tao Slice-Rank Obstruction over $\mathbb{F}_7^n$

To bypass 1-copy Haemers fitting directly via the Croot–Lev–Pach / Ellenberg–Gijswijt / Tao $k$-tensor polynomial method on $G = C_7^{\boxtimes n}$ over $\mathbb{F}_7^n$, let $P(x^{(1)}, \dots, x^{(k)}) \in \mathbb{F}_7[x^{(1)}, \dots, x^{(k)}]$ have total degree $\le D$ and satisfy the $k$-tuple indicator/edge-avoidance constraint:
- $P(x, x, \dots, x) = 1$ (or $\neq 0$) for all $x \in \mathbb{F}_7^n$;
- $P(x^{(1)}, \dots, x^{(k)}) = 0$ whenever $x^{(1)}, \dots, x^{(k)} \in \mathbb{F}_7^n$ are pairwise non-adjacent in $C_7^{\boxtimes n}$ (not all equal).

**Theorem A25.1b (Alon–Füredi Lower Bound & Exact $k=3,4$ CLP/Tao Rates).**
1. *(Unconditional Alon–Füredi degree barrier):* For **every** $k \ge 2$ and every $n \ge 1$, any polynomial $P \in \mathbb{F}_7[x^{(1)}, \dots, x^{(k)}]$ satisfying $P(x,\dots,x) \neq 0$ and vanishing on all pairwise non-adjacent non-diagonal $k$-tuples in $C_7^{\boxtimes n}$ must have total degree
   $$
   \deg(P) \;\ge\; 4n.
   $$
   *Proof.* Fix $x^{(2)} = \dots = x^{(k)} = 0 \in \mathbb{F}_7^n$ and consider the univariate-vector specialization $g(y) := P(y, 0, \dots, 0) \in \mathbb{F}_7[y_1, \dots, y_n]$. Let $B := \{0, 2, 3, 4, 5\} \subset \mathbb{F}_7$ be the closed non-neighborhood of $0$ in $C_7$ ($|B| = 5$, excluding neighbors $\pm 1 \equiv 1, 6$). Every $y \in B^n \setminus \{0\}$ is non-adjacent to $0$ in $C_7^{\boxtimes n}$, so $(y, 0, \dots, 0)$ is a pairwise non-adjacent non-diagonal $k$-tuple, forcing $g(y) = 0$ on $B^n \setminus \{0\}$ while $g(0) = P(0,\dots,0) \neq 0$. By the Alon–Füredi (1993) Combinatorial Nullstellensatz bound on the box $B^n = \{0,2,3,4,5\}^n$, $\deg(P) \ge \deg(g) \ge \sum_{i=1}^n (|B| - 1) = 4n$. $\square$

2. *(Exact finite-$n$ degree minima & asymptotic Tao slice-rank rates):* By symmetric Tao slice-rank splitting (grouping monomials of degree $\le \lfloor D/k \rfloor$ in at least one $x^{(r)}$ block), the slice-rank exponential base is $\Phi_7(k, d) := \min_{0 < u \le 1} u^{-d/k} \sum_{j=0}^6 u^j$ with $d = D/n$. Even the weaker $d = 4$ Alon–Füredi floor gives:
   - `clp_c7_k3` ($k = 3$): $\Phi_7(3, 4) = 4.800575 > 3.317667$. Moreover, exact $\mathbb{F}_7$-LP/rank minimization at $n=1$ gives `D_min_all1 = 6` and `D_min_any_nz = 6` (`nnz_monos = 33`, `in_K3 = false`, `in_P3 = false`), corresponding to $\Phi_7(3, 6) = 6.156206$.
   - `clp_c7_k4` ($k = 4$): $\Phi_7(4, 4) = 3.965093 > 3.317667$. Exact $n=1$ minimization gives `D_min_all1 = 8` and `D_min_any_nz = 8` (`nnz_monos = 136`, `in_K3 = false`, `in_P3 = false`), also giving $\Phi_7(4, 8) = 6.156206$.
   - `clp_c7_sq_infeasible` ($n = 2, k = 3$): Exact $\mathbb{F}_7$ linear-system verification proves `D = 6` (`n_monos = 924, feasible = false, rank = 925`) and `D = 7` (`n_monos = 1710, feasible = false, rank = 1167`) are **infeasible**, establishing `D_min(2, 3) >= 8` (matching $2 \cdot 4 = 8$, and note $D_{\min}(1,k) = 2k$ already exceeds $4$ for $k \ge 3$).

**Conclusion for `M25-A1`:** Both direct non-product weak-clique 3-tensors (`srank_weak^F`) and $k$-tuple $\mathbb{F}_7^n$ CLP/Tao polynomial degree bounds are **strictly blocked above `3.317667`**.

---

## 2. `M25-A2`: Exact $(1-\zeta_7)$-adic Fourier Valuation & Ax–Katz / $\mathbb{F}_7[x_1,\dots,x_n]$ Dichotomy (`Thm A25.2`)

Let $\zeta_7 = e^{2\pi i / 7}$, let $\mathcal{O} = \mathbb{Z}[\zeta_7]$, and let $\mathfrak{p} = (1-\zeta_7)$ be the unique prime ideal above $7$ in $\mathcal{O}$, satisfying $(7) = \mathfrak{p}^6$, residue field $\mathcal{O}/\mathfrak{p} \cong \mathbb{F}_7$, and $\nu_{\mathfrak{p}}(7) = 6$. For any non-empty subset $I \subseteq \mathbb{F}_7^n$, define its unnormalized Fourier transform
$$
\widehat{\mathbf{1}_I}(\xi) := \sum_{x \in I} \zeta_7^{\langle \xi, x \rangle} \in \mathbb{Z}[\zeta_7], \qquad \xi \in \mathbb{F}_7^n.
$$

**Theorem A25.2 ($(1-\zeta_7)$-adic Valuation & $\mathbb{F}_7$-Polynomial Indicator Dichotomy).**
Let $I \subseteq \mathbb{F}_7^n$ be any subset (in particular any independent set in $C_7^{\boxtimes n}$).
1. **$(1-\zeta_7)$-adic Fourier Congruence (extending `Thm S16.3`, `Thm G13 / Cor G13b`, `Thm S42`):** Because $\zeta_7^a \equiv 1 \pmod{\mathfrak{p}}$ for every $a \in \mathbb{F}_7$, every character value satisfies
   $$
   \widehat{\mathbf{1}_I}(\xi) \;\equiv\; |I| \pmod{\mathfrak{p}} \qquad \forall \xi \in \mathbb{F}_7^n.
   $$
   Consequently:
   - Whenever $7 \nmid |I|$, $\nu_{\mathfrak{p}}(\widehat{\mathbf{1}_I}(\xi)) = 0$ for **all** $7^n$ characters $\xi \in \mathbb{F}_7^n$ (in particular, $\widehat{\mathbf{1}_I}$ has **zero** vanishing frequencies).
   - Conversely, $\nu_{\mathfrak{p}}(\widehat{\mathbf{1}_I}(\xi)) \ge 1$ for some $\xi \neq 0$ (including character vanishing $\nu_{\mathfrak{p}} = \infty$) is possible **only** when $7 \mid |I|$.
2. **Exact $\mathbb{F}_7$-Polynomial Degree Dichotomy:** Let $F_I(x_1, \dots, x_n) \in \mathbb{F}_7[x_1, \dots, x_n]$ be the unique reduced polynomial ($\deg_{x_j} F_I \le 6$ for each $j$) representing the indicator $\mathbf{1}_I : \mathbb{F}_7^n \to \mathbb{F}_7$. Since $\sum_{x \in \mathbb{F}_7^n} x^\alpha = (-1)^n \mathbf{1}[\alpha = (6,\dots,6)]$ in $\mathbb{F}_7$, the coefficient of the top monomial $x_1^6 \cdots x_n^6$ in $F_I$ is exactly
   $$
   [x_1^6 \cdots x_n^6]\, F_I \;=\; (-1)^n |I| \pmod 7.
   $$
   Therefore $\deg_{\mathbb{F}_7}(F_I) = 6n$ if and only if $7 \nmid |I|$.
3. **Chevalley–Warning / Ax–Katz Defining-Degree Floor:** If $I = \{x \in \mathbb{F}_7^n : P_1(x) = \dots = P_m(x) = 0\}$ is the common zero locus of polynomials $P_j \in \mathbb{F}_7[x_1,\dots,x_n]$ with $7 \nmid |I|$, then Chevalley–Warning forces $\sum_{j=1}^m \deg(P_j) \ge n$ (equivalently, Ax–Katz forces $\nu_7(|I|) \ge \left\lceil \frac{n - \sum_j \deg(P_j)}{\max_j \deg(P_j)} \right\rceil \ge 1$ whenever $\sum_j \deg(P_j) < n$).

### 2.1 Verified Numerical Signatures (`C7_p4_shift105` vs. `C7_p4_best108` vs. `C7_sq_I7_sub`)

| Witness Set in $\mathbb{F}_7^n$ | $n$ | $|I|$ | $7 \mid |I|$ | $\nu_{\mathfrak{p}}(\widehat{\mathbf{1}_I}(\xi))$ Histogram ($\xi \neq 0$) | Reduced $\mathbb{F}_7[x]$ `max_deg` | `nnz_monos` | Top Monomial $x^{(6,\dots,6)}$ Coeff |
| :--- | :---: | :---: | :---: | :--- | :---: | :---: | :---: |
| `C7_p4_shift105` | 4 | 105 | `true` ($105 = 7 \times 15$) | `{"inf_zero": 2058, "6": 342}` | `18` ($\le 6(4-1)$) | `1900` | `0` |
| `C7_p4_best108` | 4 | 108 | `false` ($108 \equiv 3 \pmod 7$) | `{"0": 2400}` | `24` ($= 6n$) | `2091` | `3` ($=(-1)^4 \cdot 108 \bmod 7$) |
| `C7_sq_I7_sub` | 2 | 7 | `true` ($7 = 7 \times 1$) | `{"1": 42, "inf_zero": 6}` | — | — | `0` (since $7 \mid 7$) |

- On **`C7_p4_shift105`**, because the set is $H$-shift-invariant under a $1$-dimensional subgroup of $\mathbb{F}_7^4$, every character outside $H^\perp$ vanishes identically (`2058` chars with `inf_zero`) while every character in $H^\perp \setminus \{0\}$ picks up a uniform factor of $7$ ($\nu_{\mathfrak{p}}(7) = 6$) times a size-$15$ transversal sum congruent to $15 \equiv 1 \pmod 7$, yielding exact valuation `6` on all `342` remaining non-zero characters. Simultaneously, shift invariance collapses the indicator degree to `18 = 6(4-1)`.
- On **`C7_p4_best108`** (the record non-shift $108$-element independent set in $C_7^{\boxtimes 4}$), $7 \nmid 108$ forces $\nu_{\mathfrak{p}} = 0$ on **every single one** of the `2400` non-zero characters and forces maximal $\mathbb{F}_7$-degree `24` with `top_6666_coeff = 3`.
- On **`C7_sq_I7_sub`** (a non-shift 7-element independent set in $C_7^{\boxtimes 2}$), $7 \mid 7$ allows intermediate valuation $\nu_{\mathfrak{p}} = 1$ (`42` characters) alongside `6` exact zeros — proving that $\nu_{\mathfrak{p}} \ge 1$ is genuinely sensitive to non-shift arithmetic cancellations and not merely $\mathbb{F}_7$-linear subspace structure (cf. `Thm S16.3` / `Thm G13 / Cor G13b` where $\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3}$ and pure-kernel cutoff $\kappa_{\mathrm{pk}}^* = 1/3$ in `Thm S42`).

### 2.2 Why Naive Stickelberger / $\mathbb{F}_7$-Character Arguments Cannot Separate `108` from `108+` Without Non-Linear Lifting

`Thm A25.2` reveals an immediate **Stickelberger / $p$-adic barrier** on any purely mod-$\mathfrak{p}$ or mod-$7$ counting argument over $\mathbb{F}_7^n$:
- Every non-shift independent set of size $|I| \not\equiv 0 \pmod 7$ (including `C7_p4_best108`, or hypothetical sets of size `109, 110, 111`) sits in the **same** $\nu_{\mathfrak{p}} = 0$ and `max_deg = 6n` stratum.
- To separate a putative size `109+` independent set from `108` via cyclotomic valuations, one **cannot** use single-character $\nu_{\mathfrak{p}}(\widehat{\mathbf{1}_I}(\xi))$: one must combine **higher $\mathfrak{p}$-adic levels** (e.g., $\mathbb{Z}[\zeta_7]/\mathfrak{p}^k$ Gauss-sum / Stickelberger identities on the **product** $\widehat{\mathbf{1}_I}(\xi)\overline{\widehat{\mathbf{1}_I}(\xi)}$ weighted by a $C_7$-admissible dual spectral kernel, or Gröbner / Stickelberger monomial weights that distinguish $0$ vs. $\pm 1$ in $\mathbb{F}_7$).

---

## 3. Mandatory Controls, Cross-Check with Probe 1, and `gate_harness.py` Results

### 3.1 Mandatory Controls (`controls` in `cycle25_algebra_results.json`)

- `C5^4_lin25`: $N = 625$, `alpha = 25`, $n = 4$, `five_divides_I = true`
- `C5^4_nonlin25`: $N = 625$, `alpha = 25`, $n = 4$, `five_divides_I = true`
- `C5^6_lin125`: $N = 15625$, `alpha = 125`, $n = 6$, `five_divides_I = true`
- `C5^6_nonlin125`: $N = 15625$, `alpha = 125`, $n = 6$, `five_divides_I = true`
- `Haemers27`: `N = 27`, `alpha = 6`, `minrk_F2 = 7`, `theta = 9.0` (verified $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}_2} \le 7 < \vartheta(\mathrm{Haemers27}) = 9.0$)
- `K(7,3)`: `N = 35`, `alpha = 15`, `theta = 15.0`

### 3.2 Cross-Check Against `@lab-coder` Probe 1

Comparing [cycle25_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra_results.json) against [probe_quantum_indep_and_weak_tensors_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/coder/probe_quantum_indep_and_weak_tensors_results.json):
- `probe1_cyclotomic_cross_check.cyclotomic_exact_match = true`: our $\nu_{\mathfrak{p}}$ histograms for `C7_p4_shift105` (`{"inf_zero": 2058, "6": 342}`) and `C7_p4_best108` (`{"0": 2400}`), plus `C7_sq_I7_sub` (`{"1": 42, "inf_zero": 6}`), match Probe 1 verbatim.

### 3.3 Gate Harness (`gate_harness.py`) & Standalone Run

Running under strict single-threaded `1T`, `2 GiB` virtual memory, `-B -u -W error`:
- **Command:** `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/verify_cycle25_algebra.py`
- **Result:** Exit code `0`, `elapsed_s = 31.899`, zero warnings, `ALL CHECKS PASSED`.
- **Gate Harness (`Cycle25_TargetA_CyclotomicAnchor`):**
  - `G1 (C5 = 2.236068 >= sqrt(5))`: `True`
  - `G2 (C7 * C7c = 7.000000 >= 7, C7c = 2.109916 > theta(C7c) = False)`: `True`
  - `G3 (prod_submult)`: `True`
  - `G4 (C7 = 3.317667 < 3.317667)`: `False` (no `< 3.317667` break claimed in Cycle 25)
  - `harness = FULL_PASS (1.86s)`

---

## 4. Concrete Mathematical Mutations for Cycle 26 (Option 1)

Since Cycle 25 Target A seals `srank_weak^F`, $k$-tuple $\mathbb{F}_7^n$ CLP/Tao degree truncation (`D >= 4n`), and single-character $\nu_{\mathfrak{p}}(\widehat{\mathbf{1}_I}(\xi))$ against breaking `3.317667`, any genuine Cycle 26 Option-1 breakthrough along the algebraic/cyclotomic track must move to one of three concrete non-linear / cross-campaign constructions:

1. **Mutation `M26-A1` ($\mathfrak{p}$-adic / Stickelberger Spectral Dual Certificates on $C_7^{\boxtimes n}$, bridging `gen24` Cluster 2 & 3):**  
   Instead of evaluating $\nu_{\mathfrak{p}}(\widehat{\mathbf{1}_I}(\xi))$ pointwise (which freezes at `0` whenever $7 \nmid |I|$), replace the dual certificate by a **polynomial-weighted or $\mathfrak{p}$-adic congruence linear program** combining the $C_7$-cyclotomic autocorrelation $|\widehat{\mathbf{1}_I}(\xi)|^2 \in \mathbb{Z}[\zeta_7]^+$ with an explicit dual kernel $W(\xi)$ supported on $G_{\mathrm{edge}}(C_7^{\boxtimes n})$ and lifted into $\mathcal{O}/\mathfrak{p}^k$ ($k \in \{2, 3, 6\}$). Test whether `gen24` Cluster 2/3 witnesses (see [PRIOR_WORK_ARCHIVE_INDEX.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md)) admit tighter $C_7^{\boxtimes 4}$ (`< 121` or `= 108` vs. `121.14` Lovász $\vartheta^4$) or $C_7^{\boxtimes 5}$ dual bounds when **nonlinear $\mathbb{Z}_7$-quadratic / norm-form inequalities** on $(\widehat{\mathbf{1}_I}(\xi))$ are enforced via SDP/LP cuts in $\mathbb{Q}(\zeta_7)^+$.
2. **Mutation `M26-A2` (Tensor-Network / Matrix-Product Dual Witnesses Outside Fixed-Tree $H_0$ & $\operatorname{srank}_{\mathrm{weak}}$):**  
   Because both fixed-tree $H_0$-tensors (Cycle 24 `Thm A24.1–A24.2`) and arbitrary weak-clique 3-tensors (`Thm A25.1a–b`) fail to beat $\vartheta(C_7)$, test **bounded-bond-dimension MPO / cyclic-ring trace witnesses** $\operatorname{Tr}(A^{(x_1)} \cdots A^{(x_n)})$ (which factor multiplicatively under $\boxtimes$ via Kronecker product on auxiliary bonds — preserving `G3`!) where $A^{(x)}$ are **non-commuting** matrices violating the Cycle 24 tree/DAG acyclicity collapse (`Thm A24.1`) and differing from scalar rank (`Haemers`).
3. **Mutation `M26-A3` (Schrijver $\vartheta'$ / Exact Rational SOS Lifting of $C_7^{\boxtimes 4}$ & $C_7^{\boxtimes 5}$ via Cycle 26 `sprint5` / OpenAI Synthesis):**  
   Extract the strongest symmetric inequality families from Cycle 25 Targets B/C/D and the `gen24` + `sprint5` archive (`PRIOR_WORK_ARCHIVE_INDEX.md`), focusing exclusively on inequalities that separate $108 \approx 3.2237^4$ from $3.317667^4 \approx 121.148$ (to prove either $\Theta(C_7) < 3.317667$ or an exact structural characterization showing why $\Theta(C_7) = \sqrt{7+2\sqrt{7}}$).

---

## 5. Cross-Pollination Bridge

- **To `@inventor-entropy` (Target B):** `Thm A25.1b` shows why any polynomial/tensor degree reduction modulo $7$ hits the $D \ge 4n$ Alon–Füredi wall (`Phi_7(3,4) = 4.800575`, `Phi_7(4,4) = 3.965093`) purely because the closed non-neighborhood $\{0,2,3,4,5\}$ has size `5` around `0`. Any asymptotic entropy/profile argument over $\mathbb{F}_7^n$ must therefore avoid treating $B^n$ uniformly and must exploit **cycle adjacency correlation** (comparing $3$-point edge densities vs. $2$-point densities, or non-commutative tensor contractions that see the cyclic gap `1` vs `2,3`).
- **To `@inventor-spectral` (Target C):** `Thm A25.1a` closes $\operatorname{srank}_{\mathrm{weak}}^{\mathbb{F}}(C_5) = 3$ over all fields and shows why **unbounded** 3-tensor spectral/Frobenius fits (`4455.65`) give false positives (`G3` broken by `{(0,0),(2,1),(1,3)}`). Conversely, our `Haemers27` rank-7 witness (`minrk_F2 = 7 < theta = 9.0`) provides a clean finite control where `M_h27_f2` beats $\vartheta$ without passing `G2`/`G4` on $C_7$, useful for calibrating any non-commutative or quantum-Lovász spectral test.
- **To `@inventor-sdp-hybrid` (Target D) & `@lab-coder`:** Our exact Fourier valuations (`C7_p4_shift105` vs `C7_p4_best108` vs `C7_sq_I7_sub`) and `C7_sq` `D=6,7` infeasibility certificates give exact structural benchmarks for Cycle 26 Option-1 synthesis: any dual SDP/LP relaxation on $C_7^{\boxtimes 4}$ or $C_7^{\boxtimes 5}$ aiming below `121.148` must incorporate **arithmetic/non-shift constraints** beyond the $7$-divisible shift-invariant regime (`105`), because shift-invariant subsets already die at `18`-degree / $\nu_{\mathfrak{p}} = 6$ while the true `108` optimum sits in the maximal-degree `24` / $\nu_{\mathfrak{p}} = 0$ regime.
