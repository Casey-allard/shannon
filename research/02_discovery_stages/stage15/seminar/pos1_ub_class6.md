# Stage 15 — Round 1 Position Paper: Class-6 `[GAP-UB2]` Corner Probes & Collapse Theorems (`pos1_ub_class6.md`)

**Author:** `@ub-class6` (Stage 15 Specialist — Class-6 `[GAP-UB2]` Corners)  
**Certified Ground Truth (`ShannonC7/*.lean` Untouched):**
- Window: `3.258840066218353 <= Theta(C_7) <= lovaszThetaC7 < 3.317667207395` ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264` ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); `Theta(C_7 ⊠ C_7^c) = 7` ([`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)).
- `W32.3` Lock ([`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean) & [`Stage14UB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14UB.lean)): any `ValidUB2Functional` (`ge_indepNum`, `submult`, `iso_invariant`, `c5_eq_sqrt5`, `beats_c7`) must satisfy $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$ (when co-monotone via $C_7^c \le_{\mathrm{co}} C_5$) and cannot obey $\Phi \le \vartheta$ globally (`gap_ub2_not_le_lovasz`).
- Pre-Flight Compliance: Audited `CORE_THEORY_MAP.md`, `DEAD_ENDS_REGISTRY.md`, `STAGE14_CONVERGENCE_MEMO.md`, `Stage14UB.lean`, and `^theorem ` in `ShannonC7/*.lean`. All probes run `<10s` CPU (`PYTHONDONTWRITEBYTECODE=1`, zero `/tmp`, zero `.pyc`).

---

## Direct-Hit Relevance Gate (`Rule #2`)

Constructing explicit Class-6 operators via Nussbaum nonlinear Perron–Frobenius spectral radii or hyperbolic/free-probability/interactive-protocol functionals—and testing every formula across the 9-graph + tensor suite (`C_5^2, C_5^3, C_7^2`)—directly decides whether any non-matrix classical mechanism escapes `Stage14UB.lean`'s 5 sealed classes to beat $\vartheta(C_7) = 3.3176672074$, or extends the `[GAP-UB2]` impossibility reduction to nonlinear cone operators, free $C^*$-algebras, and interactive protocols.

---

## 1. Candidate A: Nussbaum Nonlinear Perron–Frobenius Spectral Radius $r(T_G)$

### 1.1 Exact Collapse of Vertex-Transitive Order-Preserving Operators
**Theorem A1 (Vertex-Transitive Nussbaum Collapse to Uniform Evaluation).**  
Let $T_G : \mathbb{R}_{\ge 0}^{V(G)} \to \mathbb{R}_{\ge 0}^{V(G)}$ be ANY graph-isomorphism-equivariant ($T_{\pi(G)}(x \circ \pi^{-1}) = T_G(x) \circ \pi^{-1}$), positively homogeneous of degree 1 ($T_G(\lambda x) = \lambda T_G(x)$ for $\lambda \ge 0$), and coordinatewise order-preserving ($0 \le x \le y \implies T_G(x) \le T_G(y)$) nonlinear map. For EVERY vertex-transitive graph $G$:
$$r(T_G) := \lim_{k \to \infty} \Big(\sup_{\|x\|_\infty \le 1} \|T_G^k(x)\|_\infty\Big)^{1/k} = \big(T_G(\mathbf{1}_{V(G)})\big)_{v_0}.$$
*Proof:* By $\mathrm{Aut}(G)$-equivariance on $\mathbf{1}_V$, $T_G(\mathbf{1}_V) = c_G \mathbf{1}_V$ for a scalar $c_G = (T_G(\mathbf{1}_V))_{v_0} \ge 0$. By degree-1 homogeneity, $T_G^k(\mathbf{1}_V) = c_G^k \mathbf{1}_V$, giving $r(T_G) \ge c_G$. Conversely, for every $x \in \mathbb{R}_{\ge 0}^V$, $0 \le x \le \|x\|_\infty \mathbf{1}_V$ implies $0 \le T_G^k(x) \le \|x\|_\infty c_G^k \mathbf{1}_V$ by order-preservation and homogeneity, so $r(T_G) \le c_G$. $\square$

*(Remark: All 9 benchmark graphs plus $C_5^2, C_5^3, C_7^2$ are vertex-transitive, so Theorem A1 collapses the entire infinite Nussbaum iteration $T_G^k$ to the single scalar $(T_G(\mathbf{1}_V))_{v_0}$ across the entire suite!)*

### 1.2 Concrete Candidate A Operators Tested & Exact Obstructions

1. **Candidate A1 (`(p,q)`-Power-Mean Couplings — 1-Hop & 2-Hop Distance Operators): KILLED.**
   - **1-Hop Coupling:** Consider $(T_G x)_i = \big(a x_i^q + b (\sum_{j \sim i} x_j^p)^{q/p} + c (\sum_{j \not\sim i, j\neq i} x_j^r)^{q/r}\big)^{1/q}$ ($a,b,c \ge 0$, $p,q,r > 0$). By Theorem A1, $r(T_G) = (a + b k^{q/p} + c \bar{k}^{q/r})^{1/q}$ on $(n,k)$-regular graphs. Soundness on $K_1$ ($a^{1/q} \ge 1 \implies a \ge 1$) and $K_2$ ($(a+b)^{1/q} = 1$) forces $a=1, b=0$. Calibrating $C_5$ ($\bar{k}=2$) to $\sqrt{5}$ and $C_5^2$ ($\bar{k}=16$) to $\le 5$ (and $\ge \alpha(C_5^2)=5$, hence $=5$) forces $1 + c \cdot 2^s = 5^{q/2}$ and $1 + c \cdot 16^s = 5^q$ ($s := q/r$), uniquely solving to:
     $$2^s = (5^{q/2} + 1)^{1/3}, \qquad c = \frac{5^{q/2} - 1}{(5^{q/2} + 1)^{1/3}}.$$
     **Analytic Kill (`E_2` Soundness):** Soundness on $E_2$ ($\bar{k}=1$) requires $c \ge 2^q - 1$, yet $\frac{5^{q/2}-1}{(5^{q/2}+1)^{1/3}} < 2^q - 1$ for **every** $q > 0$ (as $q \to 0^+$, ratio $\frac{\frac{1}{2}\ln 5}{2^{1/3}\ln 2} = 0.9214 < 1$; as $q \to \infty$, $5^{1/3} < 2$).
   - **2-Hop Distance Coupling (`Dist2PM`):** Separating distance-2 non-neighbors $k_2$ from distance-$\ge 3$ non-neighbors $k_{\ge 3}$, $(T_G x)_i = \big(x_i^q + u (\sum_{d(i,j)=2} x_j^r)^{q/r} + v (\sum_{d(i,j)\ge 3} x_j^r)^{q/r}\big)^{1/q}$ bypasses $E_2$ ($k_2=0, k_{\ge 3}=1 \implies v = 2^q - 1$), hits $C_5 = \sqrt{5}$, $C_5^2 = 5$, and even $C_7 = 3.2329 < 3.3177$ at $q=2$ ($s=0.86165, u=2.20128, v=3$), **ONLY TO FAIL SOUNDNESS** on $W(3,3)$ ($k_2=27, k_{\ge 3}=0 \implies 6.2187 < 7 = \alpha(W(3,3))$) and $C_7^2$ ($k_2=16, k_{\ge 3}=24 \implies 8.4490 < 10 = \alpha(C_7^2)$)! Indeed, for **all** $q > 0$, $(1 + u(q) \cdot 27^{s(q)})^{1/q} \le 5^{\frac{1}{2}(27/2)^{1/3}} = 6.7945 < 7$, killing all 2-hop couplings on $W(3,3)$!

2. **Candidate A2 (Clique-Min / Clique-$\ell_p$ Dual $\Phi_{\infty, q}$): KILLED.**
   - Consider $(T_G x)_i = \inf_{w \ge 0 \text{ valid}} \big(\sum_{C \in \mathcal{K}_{\max}(G)} w_C \|x|_C\|_p^q\big)^{1/q}$ enforcing $\sum_{C \cap I \neq \emptyset} w_C \ge |I|^q$ ($\forall I \in \mathcal{I}(G)$) so that $x = \mathbf{1}_I$ yields $\ge |I|$. On $K_2$, $\| \mathbf{1}_V|_C \|_p = 2^{1/p} > 1$ forces $p = \infty$ ($\max_{j \in C} x_j$). Then $\Phi_{\infty, q}(G) = \big(\bar\chi_f(G) \cdot \alpha(G)^{q-1}\big)^{1/q}$ on vertex-transitive $G$:
     - $q=1$ collapses to $\bar\chi_f(G)$ ($2.5$ on $C_5$, $3.5$ on $C_7$, Class 3/4).
     - $q=2$ yields $\Phi_{\infty, 2}(G) = \sqrt{\bar\chi_f(G)\alpha(G)}$, which **passes ALL 9 single benchmark graphs** (`1, 1, 2, 2.2361, 3.2404, 2.1602, 7.5609, 8.3666, 3.6742`, including `W32.3`!), yet **FAILS $\boxtimes$-SUBMULTIPLICATIVITY** on $C_5^2$ (`5.5902 > 5.0`), $C_5^3$ (`12.5000 > 11.1803`), and $C_7^2$ (`11.0680 > 10.5000`) because $\alpha$ is strictly supermultiplicative!

3. **Candidate A3 (Birkhoff Projective Contractions & Kubo–Ando PSD Mean $T_G(X) = (A_1 X A_1)\#(A_2 X A_2)$): KILLED.**
   - On $\mathbb{R}_{>0}^V$, any $\mathrm{Aut}(G)$-equivariant Birkhoff non-expansive/contractive degree-1 map fixes $\mathbb{R}_{>0}\mathbf{1}_V$ uniquely and collapses via Theorem A1.
   - On $S_{++}^V$ (Thompson metric), Kubo–Ando's matrix geometric mean $(U,V) \mapsto U \# V = U^{1/2}(U^{-1/2} V U^{-1/2})^{1/2}U^{1/2}$ is **jointly concave** and Loewner order-preserving. By Jensen concavity + $\mathrm{Aut}(G)$-averaging, any optimal sub-eigenvector $X^* \succ 0$ averages to an $\mathrm{Aut}(G)$-invariant $\overline{X} \succ 0$ with $T_G(\overline{X}) \succeq r \overline{X}$. On $C_5, C_7, C_7^c$, all $\mathrm{Aut}(G)$-invariant matrices are commuting circulants, reducing $(A_1 \overline{X} A_1) \# (A_2 \overline{X} A_2) = |A_1||A_2|\overline{X}$ identically to Class 1 / Class 5 Lozanovskii geometric interpolation (`r(T) = 5.0928` verified on perturbed $C_5$!).

4. **Candidate A4 (Non-Monotone Signed `ReLU` / `Abs` & Nonlinear Dual $\min_\lambda r(T_G(\lambda))$): KILLED.**
   - **Signed Fitting $T_M^+(x) = \max(M x, 0)$ & $T_M(x) = |M x|$** for $M_{ii}=1, M_{ij}=1$ ($i\not\sim j$), $M_{ij}=c$ ($i \sim j$):
     - Unconstrained $\inf_c r_{\mathrm{relu}}(M(c))$ collapses to $\alpha(G)$ (`2.0000` on $C_5$, `3.0000` on $C_7$ for $c \le -2$, since $\max(M \mathbf{1}_I, 0) = |I|\mathbf{1}_I$ on maximal $I$), unsound on $C_5^2$.
     - At exact Lovász $M_{\mathrm{Lov}}$, $r_{\mathrm{relu}} = \vartheta$ on $C_5$ (`2.2361`), $C_7$ (`3.3177`), $C_7^c$ (`2.1099`), $W(3,3)$ (`10.00`), yet jumps on $S_{27}$ to `4.5000 > 3 = theta(S_{27})` due to Lovász's negative eigenvalue `-6`.
     - Any sub-Lovász $c < c_{\mathrm{lov5}}$ (e.g., $c = -0.45$ on $C_5$) breaks **both** soundness ($r_2(M \otimes M) = 4.88994 < 5$) and submultiplicativity ($r_2 = 4.88994 > r_1^2 = 2.20700^2 = 4.87085$).
   - **Asymmetric Nonnegative Dual $\min_{M \ge 0} \lambda_{\mathrm{PF}}(M)$:** For symmetric $M \ge I + A_{\overline{G}}$, $\lambda_{\mathrm{PF}}(M) \ge 3$ ($C_5$), $5$ ($C_7$). Even relaxing to asymmetric $M \ge 0$ with $M_{ij} M_{ji} \ge 1$ on non-edges, **Kingman's log-convexity theorem** forces $\lambda_{\mathrm{PF}}(M) \ge \lambda_{\mathrm{PF}}(\sqrt{M \odot M^T}) \ge \lambda_{\mathrm{PF}}(I + A_{\overline{G}})$ (and Sinkhorn scaling $\inf_{\prod D_i=1} \lambda_{\mathrm{PF}}(D M D)$ minimizes at $D=I$ on vertex-transitive $G$).

---

## 2. Candidate B: Classical Protocols, Hyperbolic `(2,3,7)` Reps, & Free Probability

1. **Candidate B1 (Classical Interactive / Deterministic Decision-Tree Protocols): KILLED.**
   - On the zero-error confusability promise $D_G$ (`1` on diag, `0` on non-edges, `*` on edges), every `1`-leaf combinatorial rectangle $A_\ell \times B_\ell$ of **any** $r$-round deterministic or Las-Vegas randomized protocol satisfies $A_\ell \cap B_\ell \in \mathcal{K}(G)$ (a clique). Thus `#(1-leaves) >= bar_chi(G)` (and distributional / fractional cover $\ge \bar\chi_f(G) = 3.5$, collapsing to **Class 3**).
   - Bounded-error ($\epsilon > 0$) randomized protocols solve `Equality` in $O(\log(1/\epsilon))$ bits independent of $G$ (unsound on $E_m$); classical LHV / fooling sets collapse to $\alpha(G)$ (`2` on $C_5$, unsound on $C_5^2$).

2. **Candidate B2 (Hyperbolic `(2,3,7)` Automorphic Representations): KILLED.**
   - **Unitary reps** $(\pi, \mathcal{H})$ of $\Delta(2,3,7)$ yield PSD Gram matrices $G_{uv} = \langle \pi(g_u)\xi, \pi(g_v)\xi \rangle_{\mathcal{H}} \succeq 0$, embedding into **Class 1** ($\ge \vartheta$).
   - **Timelike $\mathbb{H}^d \subset \mathbb{R}^{d,1}$ vectors** satisfy $\langle u, v \rangle_M = \cosh d_{\mathbb{H}}(u,v) \ge 1$ everywhere (cannot vanish on edges/non-edges).
   - **Spacelike $dS^2 \subset \mathbb{R}^{1,2}$ vectors** at the exact $(2,3,7)$-heptagonal angle $\tanh^2 r = \cos(2\pi/7)$ yield the explicit $C_7$ Gram matrix $G_{\mathrm{hyp}}$ with row `[1.0, 0.0, -2.24698, -4.04892, -4.04892, -2.24698, 0.0]` and eigenvalues **`[-11.59179, 0^4, 9.29590^2]`**—which is **literally the cubic Galois conjugate** of Lovász's primal Gram matrix (`beta = -11.59179` is the negative conjugate root of $\vartheta(C_7)$ from `NonPerronBarrier.lean`)! It loses $(1,d)$ Lorentzian signature under $\otimes$ (`(-11.59)^2 = +134.37`) and collapses to PSD/NN under `ConicSubmultCollapse.lean` if forced to remain copositive across tensor powers.

3. **Candidate B3 (Non-Matrix Free-Probability Spectral Measures): KILLED.**
   - **Theorem B3 (Universal $C^*$-Algebra Projection Collapse to $\vartheta(G)$):** In **any** unital $C^*$-algebra or $II_1$ factor $\mathcal{A}$ (including free group factors $L(\mathbb{F}_\infty)$ and non-Connes-embeddable algebras), any projections $\{P_v \in \mathcal{A}\}_{v \in V(G)}$ with $P_u P_v = 0$ on edges ($u \sim_G v$) satisfy:
     $$\Big\|\sum_{v \in V(G)} P_v\Big\|_{\mathcal{A}} \le \vartheta(G)$$
     (and supremum over $\mathcal{A}$ equals $\vartheta(G)$). *Proof:* By GNS, embed $\mathcal{A} \hookrightarrow B(\mathcal{H})$. For any unit vector $\xi \in \mathcal{H}$, $y_v := P_v \xi$ are pairwise orthogonal on $E(G)$ and satisfy $\langle \xi, (\sum_v P_v)\xi \rangle = \sum_v \|y_v\|^2 = \sum_v |\langle \xi, y_v/\|y_v\| \rangle|^2 \le \vartheta(G)$ by Lovász's dual characterization. $\square$
     Consequently, any specific $C^*$/free-probability realization $\le \vartheta(G)$ globally cannot beat $\vartheta(C_7)$ without violating `W32.3` (`gap_ub2_not_le_lovasz`).
   - **Specific Non-Matrix Models Tested:** (i) $k$ free projections of trace $t \in (0,1)$ ($N=300$ Haar approx) follow Kesten–McKay $\sim kt + O(\sqrt{k})$ (`t=0.5`: `1.0, 2.0, 2.8961, 4.4632` for $k=1,2,3,5$; `t=0.2`: `1.0, 1.7639, 2.3473, 3.1484`), failing soundness on $E_m$; (ii) Graph-product Coxeter group $W_{\overline{G}} = \langle s_v \mid s_v^2=1, [s_u,s_v]=1 \text{ on } \overline{E}\rangle$ yields $\|s_1+s_2\|_{\mathrm{red}} = 2 > 1$ on $K_2$ ($\mathbb{Z}_2 * \mathbb{Z}_2$); (iii) Non-normal Brown measure / asymmetric spectral radius $\inf \rho(M)$ drops to `1.6342 < 2` on $C_5$ and `1.9340 < 3` on $C_7$ (unsound).

---

## 3. Mandatory 9-Graph + Tensor Suite Audit (`<10s` Python Verified)

| Graph | $\alpha$ | $\vartheta$ | $\bar\chi_f$ | `I+A_Gc` PF | `Dist2PM` ($q=2$) | $\sqrt{\bar\chi_f \alpha}$ ($\Phi_{\infty,2}$) | `ReLU(M_lov)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $K_1$ | `1` | `1.0000` | `1.000` | `1.0000` | `1.0000` | `1.0000` | `1.0000` |
| $K_2$ | `1` | `1.0000` | `1.000` | `1.0000` | `1.0000` | `1.0000` | `1.0000` |
| $E_2$ | `2` | `2.0000` | `2.000` | `2.0000` | `2.0000` | `2.0000` | `2.0000` |
| $C_5$ | `2` | `2.2361` | `2.500` | `3.0000` | `2.2361` | `2.2361` | `2.2361` |
| $C_7$ | `3` | `3.3177` | `3.500` | `5.0000` | `3.2329` | `3.2404` | `3.3177` |
| $C_7^c$ | `2` | `2.1099` | `2.333` | `3.0000` | `2.2361` | `2.1602` | `2.1099` |
| $C_7 \boxtimes C_7^c$ | `7` | `7.0000` | `8.167` | `35.0000` | `7.6968` | `7.5609` | `7.0000` |
| $W(3,3)$ | `7` | `10.0000` | `10.000` | `28.0000` | **`6.2187` (Fail `<7`)** | `8.3666` | `10.0000` |
| $S_{27}$ | `3` | `3.0000` | `4.500` | `11.0000` | `4.1240` | `3.6742` | **`4.5000` (`>3`)** |
| $C_5^{\boxtimes 2}$ | `5` | `5.0000` | `6.250` | `17.0000` | `5.0000` | **`5.5902` (`>5`, Submult Fail)** | `5.0000` (`4.8899` at `c=-0.45`) |
| $C_5^{\boxtimes 3}$ | `10` | `11.1803` | `15.625` | `99.0000` | `10.7424` | **`12.5000` (`>11.18`)** | `11.1803` (`10.8666` at `c=-0.45`) |
| $C_7^{\boxtimes 2}$ | `10` | `11.0069` | `12.250` | `41.0000` | **`8.4490` (Fail `<10`)** | **`11.0680` (`>10.50`)** | `11.0069` |

**Suite Verdict:** **ZERO** tested Candidate A or Candidate B operators satisfy `ValidUB2Functional` (`alpha <= Phi`, `submult`, `C_5 = sqrt(5)`, `Phi(C_7) < 3.317667`) + `W32.3` simultaneously across the 12-graph suite.

---

## 4. Round 2 Structural Hypotheses (For `@driver15` & `@lean-formal`)

1. **Formalize Class-6 Closure Extensions (`Stage15UB.lean`):** Formalize **Theorem A1 (Vertex-Transitive Nussbaum Collapse)** and **Theorem B3 ($C^*$-Algebra / Free-Probability Projection Collapse $\le \vartheta(G)$)** inside `Stage15UB.lean`, extending the 5-Class `[GAP-UB2]` Impossibility Reduction of `Stage14UB.lean` to seal monotone Nussbaum operators and non-matrix $C^*$-algebra / free-probability operators cleanly with zero Stage 3 compute.
2. **Last Remaining Class-6 Corner Check (Round 2):** Only two exotic, untested Class-6 mechanisms remain to audit analytically on the blackboard in Round 2: (i) **Non-commutative / Algebraic-Geometry Ideal or Tropical-Plücker Varieties** (whether Nullstellensatz / tropicalized independence ideals produce a sound submultiplicative functional escaping `minrk >= 3.5`), and (ii) **Asymmetric Minimax over Non-Cone / Indefinite Bilinear Forms** normalized by **non-linear entropy/free-energy** rather than spectral radius.
