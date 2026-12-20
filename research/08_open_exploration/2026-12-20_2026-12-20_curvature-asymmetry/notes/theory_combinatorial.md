# Non-rank / non-PSD / non-entropic combinatorial candidates for the curvature-asymmetry window

**Author:** combinatorial-inventor (task-3)
**Date:** 2026-12-20
**Campaign:** `research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/`
**Read for context:** `RESULTS.md`; `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`; `memory/WORKING_STATE.md` (closed families); archive hits in §7.
**Writes:** this file only. All numbers below are from read-only CPU computations (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`); the standalone snippets in §8 reproduce them.

---

## 0. Bottom line (for the lead)

I invented and analysed two genuinely new combinatorial candidates outside the eight closed engines. **Neither produces a spectral point in the target window.** One of them is a new valid submultiplicative upper bound; the other is a pointwise relaxation that realises the desired asymmetry at $n=1$ but collapses in the standard sound all-$n$ closure.

| Candidate | Validity $\alpha\le\phi$ | $\boxtimes$-behaviour | co-hom monotone? | $\phi(C_5)$ | $\phi(C_7)$ | $\phi(\overline{C_7})$ | Gate 3 $\phi(C_7)\phi(\overline{C_7})\ge7$ | Verdict |
|---|---:|---|---|---:|---:|---:|---:|---|
| **A.** fractional clique $+$ odd-hole cover LP $\phi_{\mathrm{OH}}$ | yes (pointwise) | **not submultiplicative** (C5²: $25/4>4$; C7²: $49/4>9$) | **no** ($\overline{C_7}\le C_5$: $7/3>2$) | $2<\sqrt5$ **FAIL** | $3$ | $7/3$ | $7$ (equality) | **dead**; all-$n$ collapse to fractional clique cover: $\phi_{\mathrm{OH}}(C_7^n)=(7/2)^n$ for $n\ge2$ |
| **A′.** A plus odd-antihole inequalities | yes (pointwise) | not submultiplicative | no | $2$ | $3$ | $2$ | $6<7$ **FAIL** | dead; equality Gate 3 is destroyed by the antipode cut |
| **B.** fractional biclique/rectangle cover of $I+A_G$, $\phi_{\mathrm{rect}}$ | yes (proved) | **submultiplicative** (proved); equality on tested powers | **no** (P4 $\le\overline K_2$: $3>2$) | $5\ge\sqrt5$ | $7$ | $14/3$ | $98/3>7$ | **valid new bound, far above $\vartheta$** ($7\gg3.3177$); not a Vrana spectral point; Fekete rate $\in[\Theta,7]$ |

Three structural findings make the negative verdict more than a list of failed attempts:

1. **The desired curvature asymmetry is realised exactly by the $n=1$ odd-hole relaxation and nothing else in this lane.** In jump coordinates $j(\phi)=\log_2(\phi(C_7)/3)$, $\bar j(\phi)=\log_2(\phi(\overline{C_7})/2)$:
   $$\phi_{\mathrm{OH}}:\quad (j,\bar j)=(0,\ \log_2(7/6))=(\phi_{\mathrm{OH}}(C_7),\phi_{\mathrm{OH}}(\overline{C_7}))=(3,7/3).$$
   This point has $x=3<\vartheta(C_7)$, $y=7/3>\vartheta(\overline{C_7})$, $xy=7$, and the *maximal* curvature asymmetry $j=0<j(\vartheta)$, $\bar j=\log_2(7/6)>\bar j(\vartheta)$. It is exactly the corner allowed by Vrana's affine axioms — but it is unsound ($\phi_{\mathrm{OH}}(C_5)=2<\sqrt5$) and non-multiplicative. Its standard sound all-$n$ closure is the fractional clique-cover point $(7/2,7/3)\approx(3.5,2.333)$ (symmetric jumps $\log_2(7/6)$), so the asymmetry is a finite-size artefact.
2. **Covering relaxations with a valid cost do not evade $\vartheta$.** For any submultiplicative $\alpha$-upper bound $c$, the fractional-cover closure $\phi_c(G)=\min\{\sum_i w_i c(H_i): H_i\le_{\text{ind}} G,\ \sum_{i:v\in H_i}w_i\ge1\}$ is submultiplicative and $\alpha\le\phi_c\le c$; for $c=\vartheta$ one gets exactly $\phi_{\vartheta}(C_5)=\vartheta(C_5)$, $\phi_{\vartheta}(C_7)=\vartheta(C_7)$, $\phi_{\vartheta}(\overline{C_7})=\vartheta(\overline{C_7})$ (verified by the induced-subgraph $\vartheta$-density table §3.2). The same holds for $c=\bar\chi_f$. So "adaptive covers with $\vartheta$/clique-cover weights" add nothing.
3. **The combinatorial squeeze.** Unsigned/zerosumfree rectangle-type measures collapse to clique cover $\ge7/2$ (prior `Thm P4-W3.4`); **signed** rectangle combinations are field ranks, hence asymptotically at least the fractional Haemers point $7/2$ (prior + §2); the full-support **fractional** rectangle cover is the new candidate B and evaluates to $5,7,14/3\ge7/2$. No valid (submultiplicative) combinatorial covering/rectangle/odd-hole/topological/order/semiring primitive in this lane got below $7/2$ on $C_7$; the only sub-$7/2$ value, $\phi_{\mathrm{OH}}(C_7)=3$, is a pointwise relaxation failing submultiplicativity, monotonicity and the $C_5$ gate. And $7/2>\vartheta(C_7)$.

No corridor movement; no new upper bound below $\vartheta(C_7)$.

---

## 1. What a candidate must satisfy

Write $M_G=I+A_G$ for the closed-neighborhood (confusability) matrix, $\overline G$ for the complement, and $G\boxtimes H$ for the strong product. Let $x=f(C_7)$, $y=f(\overline{C_7})$.

* **Validity (pointwise):** $\alpha(G)\le\phi(G)$ for all finite $G$.
* **$\boxtimes$-submultiplicativity:** $\phi(G\boxtimes H)\le\phi(G)\phi(H)$ for all $G,H$; with $\phi(\overline K_m)\ge m$ this implies $\Theta(G)\le\phi(G)$ by Fekete ($\alpha(G^n)\le\phi(G^n)\le\phi(G)^n$). This is already enough for a capacity upper bound; it does **not** require monotonicity.
* **Vrana spectral point** (stronger): add **exact strong-product multiplicativity** $\phi(G\boxtimes H)=\phi(G)\phi(H)$, $\phi(G\sqcup H)=\phi(G)+\phi(H)$, $\phi(K_1)=1$, and monotonicity under the co-homomorphism order
  $$G\le H \iff \exists\ \text{homomorphism }\overline G\to\overline H,\qquad \Theta(G)\le\Theta(H).$$
  A submultiplicative upper bound that fails monotonicity is a valid capacity bound but not an element of the asymptotic spectrum; submultiplicativity plus additivity/normalization/monotonicity alone would not imply spectrality.
* **Three gates of the obstruction map** (for a candidate aiming at the window): (i) valid and submultiplicative; (ii) $C_5$ calibration $\phi(C_5)\ge\sqrt5$; (iii) complement duality $\phi(C_7)\phi(\overline{C_7})\ge7$. For a genuine spectral point, $\phi(C_7)<\vartheta(C_7)$ forces the W32.3 window
  $$7/\vartheta(C_7)=\vartheta(\overline{C_7})\approx2.109916 < y\le\phi(C_5)\le5/2,$$
  and if $\phi(C_5)=\sqrt5$ then $y\le\sqrt5$.
* **Known points:** every previously known spectral point has $x\ge\vartheta(C_7)$: $\vartheta$ at $(3.3176672,2.1099163)$; $\bar\chi_f$ and $\mathcal H_f^{\mathbb F}$ at $(3.5,7/3)$; projective rank at $x=3.5$ (local synthesis `socratic_step20_theorists/02_SYNTHESIS_R2.md` §“Structural statements that survive”). Mixtures stay $\ge\vartheta$ at vertex-transitive graphs. So a win needs a new extreme point.

---

## 2. Why rank-type bounds above $3.5$ do not help

Let $\operatorname{minrank}_{\mathbb F}(G)$ be the Haemers (minimum-rank fitting-matrix) bound: $M_{uu}\neq0$, $M_{uv}=0$ on non-edges, $\alpha(G)\le\operatorname{rank}_{\mathbb F}M$. It is submultiplicative under $\boxtimes$ (Kronecker product of fitting matrices). Define the fractional Haemers number
$$H_f^{\mathbb F}(G):=\inf_{k\ge1}\operatorname{minrank}_{\mathbb F}(G^{\boxtimes k})^{1/k}.$$
Then for every field $\mathbb F$ and every $n\ge1$,
$$\operatorname{minrank}_{\mathbb F}(C_7^{\boxtimes n})^{1/n}\ \ge\ H_f^{\mathbb F}(C_7)=\frac72.$$
(The value $H_f^{\mathbb F}(C_7)=7/2$ in every characteristic is local `cycle21 A21.1` / Lean `fracHaemers_c7`; it is also the Bukh–Cox odd-cycle collapse.) Hence:
* every field-rank/Haemers bound has asymptotic rate $\ge3.5>\vartheta(C_7)$ and its $n$-th-root sequence never drops below $7/2$; finite improvements of minrank on low powers (e.g. $\operatorname{minrank}_{\mathbb F}(C_7^2)\ge12$ and $\operatorname{minrank}_{\mathbb F}(C_7^3)\ge35$ all fields in Lean; $\operatorname{minrank}_{\mathbb F_2}(C_7^3)\ge36$ by LRAT outside Lean) start **above** $(7/2)^n$ and converge to it from above, not below;
* slice rank, partition rank and higher-order tensor ranks of the clique tensor are bounded below by the minrank/algebraic-closure rank (`ShannonC7/HigherOrderPartitionRank.lean`), hence also $\ge(7/2)^n$;
* zerosumfree semiring ranks (Boolean, nonnegative, tropical, diagonal-covering) collapse to the clique-cover number $\bar\chi(G)$ and its fractional version $\bar\chi_f$ (`Thm P4-W3.4`, `research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/report.md` §3.5): $2.5$ on $C_5$, $3.5$ on $C_7$, $7/3$ on $\overline{C_7}$. Again $\ge7/2$ on $C_7$.

So a rank-type functional with $x<7/2$ cannot exist; and any candidate with $x\ge7/2$ cannot beat $\vartheta(C_7)=3.3177$. To enter the window below $\vartheta$ one needs a genuinely non-rank, non-zerosumfree, non-$\vartheta$ mechanism; $\vartheta$ itself is the only known point below $7/2$ on $C_7$.

---

## 3. Structural squeeze: coverings, rectangles, and the zerosumfree/signed trichotomy

### 3.1 Covering-family closure lemma

**Lemma 1.** Let $c$ be a submultiplicative $\alpha$-upper bound on all finite graphs ($c(H)\ge\alpha(H)$, $c(H_1\boxtimes H_2)\le c(H_1)c(H_2)$). For a graph $G$ put
$$\phi_c(G):=\inf\Big\{\sum_i w_i\,c(H_i):\ w_i\ge0,\ H_i\ \text{an induced subgraph of }G,\ \sum_{i:\,v\in V(H_i)}w_i\ge1\ \ \forall v\in V(G)\Big\}.$$
Then $\alpha(G)\le\phi_c(G)\le c(G)$ and $\phi_c(G\boxtimes H)\le\phi_c(G)\phi_c(H)$.

*Proof.* For an independent set $I$ of $G$: $|I|=\sum_v 1_I(v)\le\sum_v1_I(v)\sum_{i:v\in H_i}w_i=\sum_iw_i|I\cap V(H_i)|\le\sum_iw_ic(H_i)$ (using $|I\cap V(H_i)|\le\alpha(H_i)\le c(H_i)$). $\phi_c\le c$ by taking $H=G$ with weight 1. If $\{(H_i,w_i)\}$ covers $G$ and $\{(K_j,u_j)\}$ covers $H$, then $\{H_i\boxtimes K_j,\ w_iu_j\}$ covers $G\boxtimes H$ (coverages multiply) and $H_i\boxtimes K_j$ is an induced subgraph of $G\boxtimes H$; hence $\phi_c(G\boxtimes H)\le\sum_{i,j}w_iu_jc(H_i\boxtimes K_j)\le\sum_{i,j}w_iu_jc(H_i)c(K_j)=\phi_c(G)\phi_c(H)$. ∎

Taking $c\equiv1$ on cliques (formally $c(H)=1$ for cliques and $\infty$ otherwise) gives the fractional clique cover $\bar\chi_f$. Taking $c=\vartheta$ gives $\phi_\vartheta$, a valid submultiplicative functional with $\phi_\vartheta\le\vartheta$. The next subsection shows it is not a relaxation at all on the calibration graphs.

### 3.2 $\vartheta$-covering closure equals $\vartheta$ on $C_5,C_7,\overline{C_7}$

For a graph $G$ with $n$ vertices let $\rho(G):=\min_{\emptyset\neq H\le_{\rm ind}G}\vartheta(H)/|V(H)|$. Direct SDP evaluation (CLARABEL, all nonempty induced subgraphs; summary in §8) gives:

| $G$ | $\vartheta(G)/|V(G)|$ | $\min$ over proper nonempty induced $H$ of $\vartheta(H)/|H|$ | examples attaining it |
|---|---:|---:|---|
| $C_5$ | $0.4472136$ | $1/2$ | edges $K_2$ |
| $C_7$ | $0.4739525$ | $1/2$ | edges $K_2$ |
| $\overline{C_7}$ | $0.3014166$ | $1/3$ | triangles $K_3$ |

The facts behind the table are exact and elementary:
* every proper induced subgraph of $C_5$ or $C_7$ is a forest, so it is perfect and $\vartheta=\alpha\ge|H|/2$; and $1/2>\vartheta(C_5)/5$, $1/2>\vartheta(C_7)/7$;
* $\overline{C_7}$ has clique number $3$ (so every proper induced subgraph with $\ge4$ vertices has an independent pair: $\alpha\ge2$), and on $3$ vertices the minimum $\alpha$ is $1$; hence $\alpha(H)\ge|H|/3$ for every proper induced subgraph, while $\alpha(\overline{C_7})=2$. Since $\vartheta(H)\ge\alpha(H)$ and
  $$\frac13=0.333333\ldots>\frac{\vartheta(\overline{C_7})}{7}=\frac{1+\sec(\pi/7)}7=0.3014166\ldots,$$
  the minimum is attained at $H=\overline{C_7}$ itself.

Consequently, for any fractional cover $\{(H_i,w_i)\}$ of $G$ by induced subgraphs,
$$\sum_i w_i\vartheta(H_i)\ \ge\ \frac{\vartheta(G)}{|V(G)|}\sum_iw_i|V(H_i)|\ \ge\ \frac{\vartheta(G)}{|V(G)|}\cdot|V(G)|=\vartheta(G),$$
and the single piece $H=G$ gives the reverse inequality. Therefore
$$\phi_\vartheta(G)=\vartheta(G)\qquad (G\in\{C_5,C_7,\overline{C_7}\}).$$
The same density computation with $c=\bar\chi_f$ (for proper induced forests $\bar\chi_f(H)=\alpha(H)\ge|H|/2$; $\bar\chi_f(C_7)=7/2$; $\bar\chi_f(\overline{C_7})=7/3$, and proper induced subgraphs of $\overline{C_7}$ have $\bar\chi_f\ge\alpha\ge|H|/3=(7/3)/7\cdot|H|$) gives $\phi_{\bar\chi_f}(C_7)=\bar\chi_f(C_7)=7/2$ and similarly on the other two.

**Interpretation.** A "fractional cover by pieces with costs from a known valid bound" can only improve if some piece has strictly smaller cost density than the whole graph. For $\vartheta$ and $\bar\chi_f$ there is no such piece among induced subgraphs of the calibration graphs. Beating $\vartheta$ by a covering route would already require a new cost $c$ with $c(C_7)<\vartheta(C_7)$ — i.e. the original problem — or a non-$\alpha$-bound cost (which then fails validity).

### 3.3 Rectangle-cover trichotomy

Let $M_G=I+A_G$ and call $A\times B\subseteq V\times V$ an **all-1 rectangle** of $M_G$ if $M_G(a,b)=1$ for all $a\in A,b\in B$. Three natural cover functionals live on $M_G$:

1. **Zero-sumfree / integer** rectangle cover of all ones: the Boolean rank $\operatorname{rk}_{\mathbb B}(M_G)$ and its semiring variants. Prior `Thm P4-W3.4` proves that a zerosumfree rank-1 term supported on $E(G)\cup\Delta$ covers a clique on its diagonal support, so the diagonal-covering rank equals the clique-cover number $\bar\chi(G)$ (all $n$ asymptotically $\bar\chi_f$). Full-support Boolean rank is $\ge$ the diagonal value: computed $5,7,6$ on $C_5,C_7,\overline{C_7}$ (prior `P4-W3.4` table).
2. **Diagonal-only fractional** rectangle cover: restricting coverage constraints to the diagonal entries $(v,v)$. A rectangle $A\times B\subseteq\operatorname{supp}M_G$ with $v\in A\cap B$ has $A\cap B$ a clique of $G$ (for distinct $u,v\in A\cap B$, $(u,v)$ is a 1-entry, so $u\sim_G v$). Hence the diagonal-only fractional optimum is exactly $\bar\chi_f(G)$: $5/2,7/2,7/3$.
3. **Full-support fractional** rectangle cover: cover all ones of $M_G$. This does **not** collapse to $\bar\chi_f$; it is Candidate B below, with values $5,7,14/3$.

**Signed** rectangle combinations (allow coefficients of either sign) are simply rank decompositions of the matrix; restricting to matrices supported on $M_G$ (fitting matrices) gives Haemers/fractional Haemers and rate $\ge7/2$ (§2). Thus "fractionalisation" of a rectangle cover either collapses (diagonal), equals the new full-support point B (above $\vartheta$), or becomes field rank ($\ge7/2$). This is the precise sense in which the communication-complexity / rectangle lane is closed, refining `FTC-3` (`c7_discovery_lab/seats/field-tcs-optimization.md`).

---

## 4. Candidate A — fractional clique + odd-hole cover LP ("asymmetric odd-hole packing")

### 4.1 Definition

For a graph $G$, let $\mathcal K(G)$ be its cliques and $\mathcal O(G)$ its **induced** odd cycles (odd holes) of length $\ge5$, matching the executable `phi_oh_small`. (Allowing all odd-cycle subgraphs gives the same values on the tested graphs because the uniform feasible points below satisfy the stronger constraints.) Define the LP
$$\phi_{\mathrm{OH}}(G):=\max\Big\{\sum_{v\in V(G)}x_v:\ x_v\ge0,\ \ \sum_{v\in K}x_v\le1\ \ (\forall K\in\mathcal K(G)),\ \ \sum_{v\in C}x_v\le\frac{|C|-1}{2}\ \ (\forall C\in\mathcal O(G))\Big\}.$$
Its dual is a fractional **cover by cliques (cost 1) and odd holes (cost $\alpha(C)=(|C|-1)/2$)**:
$$\phi_{\mathrm{OH}}(G)=\min\Big\{\sum_K u_K+\sum_C\frac{|C|-1}{2}v_C:\ u,v\ge0,\ \ \sum_{K\ni v}u_K+\sum_{C\ni v}v_C\ge1\ \forall v\Big\}.$$
It is asymmetric because the extra covering pieces are **odd holes only**; odd antiholes are not included. For $n=1$ it is the standard clique $+$ odd-hole relaxation of $\mathrm{STAB}(G)$. It is a pure LP (not a PSD/SDP certificate), hence outside the $\vartheta$/Haemers/entropy engines.

### 4.2 Pointwise validity, failure of multiplicativity and monotonicity

**Pointwise validity:** every independent set satisfies every clique inequality ($\le1$) and every odd-cycle inequality ($\le(|C|-1)/2$), so $\alpha(G)\le\phi_{\mathrm{OH}}(G)$ for all $G$. In particular it is pointwise sound and is **not** a "too-good-to-be-true" bound by itself.

**Exact n=1 values** (computed by exact-enumeration LP, §8):
$$\phi_{\mathrm{OH}}(C_5)=2,\qquad \phi_{\mathrm{OH}}(C_7)=3,\qquad \phi_{\mathrm{OH}}(\overline{C_7})=\frac73.$$
On $\overline{C_7}$ there is no induced odd hole of length $\ge5$: every proper induced subgraph of $C_7$ is a forest, so $\overline{C_7}$ has no induced $C_5$ (since $\overline{C_5}=C_5$ is not a forest, so $C_7$ has no induced $C_5$), and $\overline{C_7}$ itself is not a cycle; hence the LP value is just the fractional clique cover $7/3$. On $C_7$ the single constraint $\sum x\le3$ caps the optimum at $3=\alpha(C_7)$; on $C_5$ the hole constraint caps it at $2=\alpha(C_5)$.

**Gate scorecard (n=1):**
* $C_5$ calibration: $2<\sqrt5$ — **FAIL**.
* Gate 3 at $C_7$: $3\cdot\frac73=7$ — **passes with equality** (the most asymmetric boundary point of the Vrana cone: $(j,\bar j)=(0,\log_2(7/6))$).
* At $C_5$ (self-complementary): $2\cdot2=4<5$ — Gate 3 fails (a spectral point could not take value $2$ on $C_5$ since $\Theta(C_5)=\sqrt5$).
* Submultiplicativity: **FAILS**. $\phi_{\mathrm{OH}}(C_5)=2$ but $\phi_{\mathrm{OH}}(C_5^{\boxtimes2})=25/4=6.25>4=2^2$; likewise $\phi_{\mathrm{OH}}(C_7^{\boxtimes2})=49/4=12.25>9=3^2$.
* Co-homomorphism monotonicity: **FAILS**. In the co-homomorphism order $\overline{C_7}\le C_5$ (there is a homomorphism $C_7\to C_5$: $0,1,2,3,4,0,1$ traverses $7$ edges with closure $1\sim0$), but $\phi_{\mathrm{OH}}(\overline{C_7})=7/3>2=\phi_{\mathrm{OH}}(C_5)$.

### 4.3 All-$n$ collapse theorem (the finite-size asymmetry is washed out)

**Theorem A1.** Let $n\ge1$. Then
$$\phi_{\mathrm{OH}}(C_7^{\boxtimes n})=\begin{cases}3,&n=1,\ (7/2)^n,&n\ge2,\end{cases}\qquad
\phi_{\mathrm{OH}}(C_5^{\boxtimes n})=\begin{cases}2,&n=1,\ (5/2)^n,&n\ge2,\end{cases}\qquad
\phi_{\mathrm{OH}}(\overline{C_7}^{\boxtimes n})=(7/3)^n.$$
Consequently the standard sound all-$n$ closure
$$\phi_{\mathrm{OH}}^{\mathrm{asym}}(G):=\sup_{n\ge1}\phi_{\mathrm{OH}}(G^{\boxtimes n})^{1/n}\ \ge\ \Theta(G)$$
(note $\phi_{\mathrm{OH}}\ge\alpha$ pointwise, so $\Theta(G)=\sup_n\alpha(G^n)^{1/n}\le\sup_n\phi_{\mathrm{OH}}(G^n)^{1/n}$) takes the values $7/2$ on $C_7$, $5/2$ on $C_5$, $7/3$ on $\overline{C_7}$: i.e. **the fractional clique-cover point**. The odd-hole inequalities improve only $n=1$ and are asymptotically absorbed.

*Proof.* Let $G=C_7$; the other cases are identical with the clique number replaced by $\omega(C_5)^n=2^n$ and $\omega(\overline{C_7})^n=3^n$. Recall $\omega(G^{\boxtimes n})=\omega(G)^n$ for the strong product.
*Upper bound:* the maximum cliques of $C_7^{\boxtimes n}$ are the products of $n$ edges. There are $7^n$ of them, each has size $2^n$, and each vertex lies in exactly $2^n$ of them. Giving every such clique weight $2^{-n}$ is a fractional clique cover of total weight $7^n/2^n=(7/2)^n$; hence the LP (whose dual is the fractional clique cover) has value $\le(7/2)^n$.
*Lower bound:* put $x_v=2^{-n}$ for every vertex. Clique constraints: $\sum_{v\in K}x_v\le|K|2^{-n}\le\omega(G^n)2^{-n}=1$. Odd-cycle constraints: for every odd cycle of length $L\ge3$,
$$\sum_{v\in C}x_v=\frac{L}{2^n}\le\frac{L-1}{2}\iff 2L\le2^n(L-1),$$
which holds for $n\ge2$ because $2^n\ge4$ and $2L\le4(L-1)\iff L\ge2$. Hence $x$ is feasible and objective $=7^n/2^n=(7/2)^n$; combine with the upper bound. For $n=1$ the uniform $x\equiv1/2$ violates the single odd-hole inequality ($7/2>3$), and the LP optimum is $3$ by the hole constraint and an independent-set indicator. For $\overline{C_7}$: $\omega(\overline{C_7})=3$, the maximum cliques are products of triangles ($7^n$ of them, size $3^n$, each vertex in $3^n$ of them), so weight $3^{-n}$ gives total $(7/3)^n$; the uniform point $x\equiv3^{-n}$ satisfies every clique constraint and every odd-cycle constraint since $L/3^n\le(L-1)/2$ for all $L\ge3,n\ge1$ ($2L\le3^n(L-1)$ at $n=1$ is $2L\le3L-3\iff L\ge3$). ∎

The same proof gives $\phi_{\mathrm{OH}}(C_5^n)=(5/2)^n$ for $n\ge2$ ($\omega(C_5^n)=2^n$ and $2L\le2^n(L-1)$ for $n\ge2$).

**Why this kills the curvature-asymmetry hope for A.** The asymmetric point $(3,7/3)$ exists only at $n=1$. The sound asymptotic rate functional $\phi_{\mathrm{OH}}^{\mathrm{asym}}$ equals the fractional clique-cover functional $(7/2,7/3)$, whose jumps are symmetric: $j=\bar j=\log_2(7/6)$. The tensor-stable closure cannot preserve the asymmetry because at $n\ge2$ the high clique number $2^n$ makes the uniform fractional-clique-cover solution automatically satisfy every odd-hole constraint.

**Odd-antihole variant A′.** Adding $\sum_{v\in H}x_v\le\alpha(H)=2$ for every induced odd antihole $H\cong\overline{C_{2k+1}}$ ($k\ge2$) changes only $\overline{C_7}$ at $n=1$: the whole graph is an odd antihole, so $\phi_{\mathrm{OH}+\overline{\mathrm{OH}}}(\overline{C_7})=2$ while $\phi(C_7)=3$ and $\phi(C_5)=2$ stay. Gate 3 then fails already on $C_7$: $3\cdot2=6<7$. For $n=2$, $C_7^{\boxtimes2}$ has **no** induced odd antihole of length $\ge5$ (an exhaustive chordless-path search in the complement dies at path length $5$, so there is no induced cycle of length $\ge5$ there at all); hence the value remains $49/4$. (For larger $n$ the variant is untested; it cannot repair the $C_5$ gate or the non-submultiplicativity at $n=2$ anyway.)

**Mixtures do not rescue A.** For $\beta\in(0,1]$ let $\phi_\beta=\beta\phi_{\mathrm{OH}}+(1-\beta)\psi$ with $\psi\in\{\vartheta,\bar\chi_f,\phi_{\mathrm{rect}}\}$. Then $\phi_\beta(C_5^{\boxtimes2})=\beta\cdot25/4+(1-\beta)\psi(C_5^2)$ while $\phi_\beta(C_5)^2=(\beta\cdot2+(1-\beta)\psi(C_5))^2$. Since $\phi_{\mathrm{OH}}(C_5^2)=\phi_{\mathrm{OH}}(C_5)^2+(9/4)$ and every known $\psi$ satisfies $\psi(C_5^2)=\psi(C_5)^2$ (for $\vartheta$: $5$; for $\bar\chi_f$: $25/4$; for $\phi_{\mathrm{rect}}$: $25$), the derivative of $[\phi_\beta(C_5^2)-\phi_\beta(C_5)^2]$ at $\beta=0$ is
$$(25/4-\psi(C_5)^2)-2\psi(C_5)(2-\psi(C_5))=(\psi(C_5)-2)^2+9/4>0,$$
so Gate 1 fails for every $\beta>0$ in a neighbourhood of $0$ (and globally on direct check below); at $\beta=1$ it fails by $25/4-4=9/4$. Direct checking also rules out the range where Gates 2/3 pass: with $\psi=\bar\chi_f$, the window $\beta\in(0.3647,0.5279)$ passes Gates 2–3 (and pointwise validity) but fails submultiplicativity on $C_5^2$. Convex/log-convex mixtures cannot repair a violation of submultiplicativity on $C_5^2$. (Also $\phi_{\mathrm{OH}}(C_5)<\sqrt5$ already excludes any mixture with weight on $\phi_{\mathrm{OH}}$ from Gate 2 when mixed only with $\vartheta$, which is tight on $C_5$.)

### 4.4 Verdict for A

* **Status:** precise definition; pointwise valid; exact values; **refuted** as a spectral-point candidate (fails C5 calibration, submultiplicativity, co-hom monotonicity, and Gate 3 at $C_5$).
* It exhibits precisely the target curvature asymmetry at $n=1$ $(3,7/3)$, which explains *why* one is tempted; but its standard multiplicatively sound closure collapses to the symmetric fractional clique-cover point.
* Prior art comparison: Stage 13 (`pos1_e1.md` Thm E1-3A) already noticed that pure classical LP relaxations (Sherali–Adams, odd-hole) at $n=1$ fail Stage 12 Thm 1D ($\sqrt5\notin\mathbb Q$) or collapse to $\alpha(C_5)=2$; Stage 22 showed that adding all odd holes/antiholes to the *Schrijver/Lovász theta body* gives $\vartheta(C_7)^d$ for $d\ge4$; the archive has no all-$n$ formula for the pure clique+odd-hole LP. Theorem A1 is the new content here: the pure LP's all-$n$ collapse to $(7/2)^n$ / $(5/2)^n$ / $(7/3)^n$, and the exact jump-coordinate reading.

---

## 5. Candidate B — fractional biclique (rectangle) cover of the closed-neighborhood matrix

### 5.1 Definition

For a graph $G$ with $n$ vertices and $M_G=I+A_G\in\{0,1\}^{n\times n}$, let $\mathcal R(G)$ be the family of all rectangles $A\times B\subseteq V\times V$ (nonempty $A,B\subseteq V$) such that $M_G(a,b)=1$ for all $a\in A,b\in B$. Define
$$\phi_{\mathrm{rect}}(G):=\min\Big\{\sum_{R\in\mathcal R(G)}w_R:\ w_R\ge0,\ \sum_{R\ni(u,v)}w_R\ge1\ \ \ \forall (u,v)\ \text{with }M_G(u,v)=1\Big\}.$$
This is the **fractional biclique cover number of $M_G$** (equivalently the fractional nondeterministic rectangle-cover number of the confusability relation; it is *not* the diagonal-only relaxation of §3.3(2), which collapses to $\bar\chi_f$). It is a covering LP over the all-1 rectangles of the closed-neighborhood matrix.

### 5.2 Validity, submultiplicativity, additivity

**Claim B1 ($\alpha$-validity).** $\alpha(G)\le\phi_{\mathrm{rect}}(G)$.

*Proof.* Let $S$ be independent in $G$. By the cover constraints, $|S|=\sum_{s\in S}1\le\sum_{s\in S}\sum_{R\ni(s,s)}w_R=\sum_R w_R\,|S\cap A_R\cap B_R|$. For any rectangle $R=A_R\times B_R\subseteq\operatorname{supp}M_G$, $A_R\cap B_R$ is a clique of $G$: distinct $u,v\in A_R\cap B_R$ give $(u,v)\in A_R\times B_R\subseteq\operatorname{supp}(I+A_G)$, hence $u\sim_G v$. Therefore $|S\cap A_R\cap B_R|\le1$ for every $R$ and $|S|\le\sum_Rw_R$. ∎

**Claim B2 ($\boxtimes$-submultiplicativity).** $\phi_{\mathrm{rect}}(G\boxtimes H)\le\phi_{\mathrm{rect}}(G)\,\phi_{\mathrm{rect}}(H)$.

*Proof.* The closed-neighborhood matrices satisfy the exact Kronecker identity
$$M_{G\boxtimes H}=(I+A_G)\otimes(I+A_H)=M_G\otimes M_H.$$
If $\{R_i=A_i\times B_i,w_i\}$ covers $M_G$ and $\{R'_j=C_j\times D_j,u_j\}$ covers $M_H$, then $\{(A_i\times C_j)\times(B_i\times D_j),\,w_iu_j\}$ covers $M_G\otimes M_H$: products of all-1 rectangles are all-1 rectangles, and for a 1-entry $((g,h),(g',h'))$ the total weight is $(\sum_{i:(g,g')\in A_i\times B_i}w_i)(\sum_{j:(h,h')\in C_j\times D_j}u_j)\ge1$. ∎

**Claim B3 (other spectral axioms).** $\phi_{\mathrm{rect}}$ is additive on disjoint unions (a rectangle of the block-diagonal $M_{G\sqcup H}$ is contained in one diagonal block) and $\phi_{\mathrm{rect}}(K_1)=1$, $\phi_{\mathrm{rect}}(\overline K_m)=m$ (for $M=I_m$ every rectangle is a singleton diagonal cell and one needs weight $1$ on each). **However it is not monotone for the co-homomorphism order** (§5.4). We do not prove equality in B2 for all products; B2 gives only submultiplicativity (equality holds on the tested powers).

Because $\phi_{\mathrm{rect}}\ge\alpha$, $\phi_{\mathrm{rect}}(\overline K_m)=m$ and B2 holds, Fekete gives the valid all-$n$ bound
$$\Theta(G)\le\lim_{n\to\infty}\phi_{\mathrm{rect}}(G^{\boxtimes n})^{1/n}\le\phi_{\mathrm{rect}}(G)$$
(the limit exists by submultiplicativity). So B is a legitimate upper-bound functional even though it is not a Vrana spectral point.

### 5.3 Exact values and gates

All values are exact rational LP optima (HiGHS status `optimal`; primal and dual values agree; the exact certificates are listed in §8).

| graph | $\phi_{\mathrm{rect}}$ | note |
|---|---:|---|
| $C_5$ | $5$ | primal: weight 1 on $\{u\}\times N[u]$; dual: $y_{uv}=1/2$ on directed edges |
| $C_7$ | $7$ | same construction; value $=\,|V|$ |
| $\overline{C_7}$ | $14/3$ | explicit $1/3$-weights on 14 rectangles in §8; dual marginals rational |
| $C_5^{\boxtimes2}$ | $25=5^2$ | equals $\phi(C_5)^2$ |
| $C_7^{\boxtimes2}$ | $49=7^2$ | equals $\phi(C_7)^2$ |
| $\overline{C_7}^{\boxtimes2}$ | $196/9=(14/3)^2$ | equals $\phi(\overline{C_7})^2$ |
| $P_4$ (path on 4 vertices) | $3$ | used for monotonicity counterexample |
| $\overline K_2=2K_1$ | $2$ | |

**Gate check.** Validity ✓, submultiplicativity ✓ (Claim B2); $C_5$ calibration $5\ge\sqrt5$ ✓; Gate 3 $7\cdot(14/3)=98/3\ge7$ ✓. Jump coordinates: $(j,\bar j)=(\log_2(7/3),\log_2(7/3))$ — symmetric, and far above $\vartheta$'s. So B passes all three formal gates but is useless for beating $\vartheta$: $\phi_{\mathrm{rect}}(C_7)=7>\vartheta(C_7)$, and its Fekete rate lies in $[\Theta(C_7),7]$; the two computed powers are equal to $7^n$, so if the equality persists the rate is $7$, worse than the fractional clique-cover point $3.5$.

### 5.4 Not a Vrana spectral point: monotonicity fails

Take $G=P_4$ (path $0-1-2-3$) and $H=\overline K_2$ (two isolated vertices). Then $\overline G\cong P_4$ is bipartite, so there is a homomorphism $\overline G=P_4\to K_2=\overline H$; hence $G\le H$ in the co-homomorphism order. But
$$\phi_{\mathrm{rect}}(P_4)=3>2=\phi_{\mathrm{rect}}(\overline K_2).$$
Explicitly, $M_{P_4}$ is covered with weight $1$ by the three rectangles $\{0,1\}\times\{0,1\}$, $\{1,2\}\times\{1,2\}$, $\{2,3\}\times\{2,3\}$ (total $3$), and the dual marginals $y_{00}=y_{12}=y_{33}=1$ certify $\ge3$; for $\overline K_2$ the only rectangles are the two singletons $\{v\}\times\{v\}$ so the value is $2$. Thus B fails the monotonicity axiom; it is **only a submultiplicative upper-bound functional**, not an element of $\operatorname{Spec}(\mathcal G_{\text{finite}})$.

(A brute-force scan over all labelled graphs with at most 4 vertices finds this violation; no claim of uniqueness is made.)

### 5.5 Verdict for B

* **Status:** new valid submultiplicative upper bound with exact rational values and a clean Kronecker proof; **not** a Vrana spectral point (monotonicity fails); far above $\vartheta$ on $C_7$ so it gives no new corridor information beyond $\Theta(C_7)\le7$ (which is weaker than the known $\vartheta$ bound).
* It nevertheless answers the requested question precisely: the fractional full-support rectangle cover does **not** collapse to $\bar\chi_f$ (so it is genuinely different from the zerosumfree collapse), it passes the three formal gates, but its scale is wrong ($\ge5$ on $C_5$, $7$ on $C_7$) and it is not monotone.
* Prior art: `FTC-3` lists standard deterministic/nondeterministic/fractional rectangle *communication* bounds as exhausted at $3.5$; `Thm P4-W3.4` covers integer/zerosumfree Boolean rank and diagonal-covering rank. The full-support **fractional** biclique cover of $I+A_G$ and its exact values do not appear in the archive (queries in §7).

---

## 6. What would be needed to leave this lane alive

1. A new submultiplicative $\alpha$-upper bound $c$ with $c(C_7)<\vartheta(C_7)$ (the original problem), or a new **non-covering** combinatorial mechanism whose tensor-stable closure stays asymmetric.
2. Any covering/rectangle/odd-hole family built from a cost $c$ with $c(C_7)\ge\vartheta(C_7)$ cannot produce a value below $\vartheta(C_7)$ on $C_7$ unless some piece has cost density below $c(C_7)/7$; for $\vartheta$ and $\bar\chi_f$ the density table of §3.2 rules this out on the calibration graphs, and for A the all-$n$ collapse (Theorem A1) rules out the only asymmetric candidate found.
3. A future attempt at a combinatorial spectral point should avoid the C5² trap: any object with $\phi(C_5^2)>\phi(C_5)^2$ is dead for the Fekete route, and any convex behaviour in log coordinates is barred by Vrana's affine axioms (see `socratic_step20_theorists/02_SYNTHESIS_R2.md` for the known-points list and the non-convexity remark).
4. The odd-antihole variant of A (n=1 values $(3,2)$, Gate 3 failure $6<7$) and the full-support fractional rectangle cover of other graphs (e.g. $K_r$, Petersen, $G_{27}$) are natural finite checks, but neither can repair the C5 calibration or the scale problem on $C_7$.

---

## 7. Archive-search log (prior art; diagnostic only)

Queries were run by importing `scripts/archive_index.py` and `scripts/archive_search.py`, patching `REPO_ROOT=Path.cwd()`, `DB_PATH=root/'memory'/'ARCHIVE_INDEX.sqlite'`, `LOCK_PATH=root/'.agents'/'state'/'archive_index.lock'`, and calling `archive_search.search(q, skip_sync=True, kind='all', limit=8)`. The DB was only read.

Queries (representative):
`biclique cover`, `rectangle cover`, `communication complexity`, `Boolean rank`, `odd hole LP`, `odd-hole relaxation`, `odd cycle inequality`, `t-perfect`, `fractional odd cycle cover`, `odd antihole`, `asymmetric odd hole packing`, `clique cover number capacity`, `Witsenhausen rate`, `chromatic entropy`, `odd hole LP value C7 squared`, `clique odd hole inequalities LP`, `stable set polytope C7^2`, `split closure VSC C7`, `theta body odd hole`, `independence complex homology`, `topological bound Shannon capacity`, `box complex chromatic`, `Kneser graph homomorphism capacity`, `order dimension poset independence`, `hypergraph fractional cover independent sets`, `fractional local rank`, `biclique partition number`, `fooling set bound`, `protocol partition number`, `fractional biclique cover`, `fractional rectangle cover`, `fractional Boolean rank`, `closed neighborhood matrix`, `odd-hole LP asymptotic`, `odd-hole LP fractional clique cover`, `odd-cycle inequalities fractional clique cover strong powers`, `Delsarte LP C7 value`, `Hoffman bound C7 strong powers`.

Key hits and what they already close:

| prior file | fact used | what it closes / how this note differs |
|---|---|---|
| `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-tcs-optimization.md` §3 (`FTC-3`) | deterministic/nondeterministic/fractional/partition CC rectangle parameters at $\ge\bar\chi_f=3.5$; only protocol-partition bound is a CC lower bound | standard rectangle lane closed; B is a different full-support fractional functional and its values confirm the no-go |
| `research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/report.md` §3.5; `.../p4_w3_phaseB_slack_spinor_h2.py` L573–L737 (`Thm P4-W3.4`) | any zerosumfree semiring rank with diagonal support collapses to $\bar\chi$ (values 3,4,3,3; asymptotic $\bar\chi_f$); Boolean full-support values 5,7,6,12 | A (unsigned) and the diagonal-only fractional cover collapse; B's full-support fractional version is not covered by this theorem |
| `research/02_discovery_stages/stage13/seminar/pos1_e1.md` Thm E1-3A | pure classical LP relaxations between STAB and QSTAB (odd-hole etc.) fail at n=1 ($\sqrt5\notin\mathbb Q$ / $\alpha$ values) | matches A's n=1 failure; Theorem A1 adds the all-n collapse formula |
| `research/02_discovery_stages/stage22/cycle1/wedge_d_c1.md` | Schrijver + all $2^d$-cliques + MET + odd holes/antiholes closes at $\vartheta^d$ for $d\ge4$ (SDP theta body) | an SDP analogue, not the pure LP; suggests strong odd-cut SDPs stay at $\vartheta$ asymptotically |
| `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-topology.md` | topology only gives lower bounds on $\alpha$ or $\chi$; homotopy blind on $C_5/C_7/\overline{C_7}$; equivariant character virtual | no topological upper-bound candidate to add here |
| `research/01_spectral_and_upper_atlas/c7_new_math/cycle26/packing/cycle26_packing.md` Thm P26.1a | Colin de Verdière/SAP and expectation-threshold hypergraph lanes retired (values ≥5/≥3.5 or fail gates) | avoids re-treading; cites the hypergraph lane as closed |
| `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_shared.md` | inertia bound not submultiplicative; tropical/Boolean/Kapranov ranks lift through Puiseux ⇒ ≥H_f=3.5; $K_m$ tropical rank unsound | rank-type paragraph §2 |
| `research/06_socratic_steps/socratic_step20_theorists/02_SYNTHESIS_R2.md` | list of known points, all with $x\ge\vartheta$; mixtures/interpolation cannot enter the window | context for the target window |
| `research/02_discovery_stages/stage28_direct_c7_attack/cycle2/...` etc. (S28_3) | Witsenhausen/chromatic-entropy and graph-entropy routes are entropy-based, closed engine 7 | excluded from this note; entropy lane is a different task |

No archive hit contains the exact expressions $\phi_{\mathrm{rect}}(I+A_G)$ or the formula of Theorem A1; the terms "fractional biclique cover", "fractional rectangle cover" return only the Boolean/zerosumfree material above (plus the standard CC no-go). Novelty caveats: the n=1 unsoundness of plain classical LP relaxations was known (Stage 13); the full-support fractional biclique-cover functional is a natural object that may be folklore in communication complexity/nonnegative-rank literature (not located in the local index) and its monotonicity failure is elementary.

---

## 8. Reproducible standalone snippets (no files written)

Run as `PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" python3 -B -` and paste:

```python
import numpy as np, itertools
from scipy.optimize import linprog
from fractions import Fraction as F

def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n): A[i, (i-1) % n] = A[i, (i+1) % n] = 1
    return A

def complement(A): return 1 - A - np.eye(len(A), dtype=int)

def strong(A, B):
    M = A + np.eye(len(A), dtype=int); N = B + np.eye(len(B), dtype=int)
    return ((np.kron(M, N) - np.eye(len(A)*len(B))) > 0).astype(int)

# ---- Candidate B: fractional biclique cover of M = I + A ----------------
def phi_rect(A):
    n = len(A); M = ((A > 0) | np.eye(n, dtype=bool)).astype(int)
    rows = [sum(1 << v for v in range(n) if M[u, v]) for u in range(n)]
    Bs = set(rows); stack = list(rows)                    # all distinct row intersections
    while stack:
        b = stack.pop()
        for r in set(rows):
            nb = b & r
            if nb and nb not in Bs: Bs.add(nb); stack.append(nb)
    rects = set()
    for B in Bs:                                          # maximal rectangles (A, closure(B))
        Am = sum(1 << u for u in range(n) if rows[u] & B == B)
        B2 = (1 << n) - 1
        for u in range(n):
            if (Am >> u) & 1: B2 &= rows[u]
        rects.add((Am, B2))
    rects = sorted(rects)
    ones = [(u, v) for u in range(n) for v in range(n) if M[u, v]]
    C = np.array([[1.0 if (Am >> u & 1 and Bm >> v & 1) else 0.0
                   for Am, Bm in rects] for u, v in ones])
    res = linprog(np.ones(len(rects)), A_ub=-C, b_ub=-np.ones(len(ones)),
                  bounds=(0, None), method="highs")
    assert res.status == 0
    return res.fun

# ---- Candidate A: clique + odd-hole cover LP (n <= 8 brute enumeration) --
def phi_oh_1(A):
    n = len(A); rows = []; rhs = []
    for r in range(1, n+1):
        for S in itertools.combinations(range(n), r):
            if all(A[u, v] for u, v in itertools.combinations(S, 2)):  # clique
                x = np.zeros(n); x[list(S)] = 1; rows.append(x); rhs.append(1.0)
    for L in range(5, n+1, 2):                                      # induced odd cycles >=5
        for S in itertools.combinations(range(n), L):
            d = [sum(A[v, w] for w in S if w != v) for v in S]
            if any(t != 2 for t in d): continue
            seen = {S[0]}; st = [S[0]]
            while st:
                u = st.pop()
                for w in S:
                    if w not in seen and A[u, w]: seen.add(w); st.append(w)
            if len(seen) == L:
                x = np.zeros(n); x[list(S)] = 1; rows.append(x); rhs.append((L-1)/2)
    res = linprog(-np.ones(n), A_ub=np.array(rows), b_ub=np.array(rhs),
                  bounds=[(0, 1)]*n, method="highs")
    assert res.status == 0
    return -res.fun

C5, C7 = cycle(5), cycle(7); C7b = complement(C7)
print("phi_rect C5,C7,C7bar,C5^2,C7^2,C7bar^2 =",
      [round(phi_rect(X), 10) for X in
       [C5, C7, C7b, strong(C5, C5), strong(C7, C7), strong(C7b, C7b)]])
P4 = np.zeros((4, 4), int)
for u, v in [(0, 1), (1, 2), (2, 3)]: P4[u, v] = P4[v, u] = 1
K2b = np.zeros((2, 2), int)
print("phi_rect(P4), phi_rect(2K1) =", round(phi_rect(P4), 10), round(phi_rect(K2b), 10))
print("phi_OH C5,C7,C7bar =", [round(phi_oh_1(X), 10) for X in [C5, C7, C7b]])
for n in (5, 7):
    for k in (2, 3):
        print(f"phi_OH value formula C{n}^{k} = (n/2)^k =", F(n, 2)**k)
```

Output (this workspace, 2026-12-20):

```
phi_rect C5,C7,C7bar,C5^2,C7^2,C7bar^2 = [5.0, 7.0, 4.6666666667, 25.0, 49.0, 21.7777777778]
phi_rect(P4), phi_rect(2K1) = 3.0 2.0
phi_OH C5,C7,C7bar = [2.0, 3.0, 2.3333333333]
phi_OH value formula C5^2 = (n/2)^k = 25/4
phi_OH value formula C5^3 = (n/2)^k = 125/8
phi_OH value formula C7^2 = (n/2)^k = 49/4
phi_OH value formula C7^3 = (n/2)^k = 343/8
```

$\vartheta$-density check (same imports plus `import cvxpy as cp`; returns per-cardinality minima of $\vartheta(H)/|H|$ over induced $H$):

```python
def theta(A):
    n = len(A); X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    cons += [X[i, j] == 0 for i in range(n) for j in range(i+1, n) if A[i, j]]
    p = cp.Problem(cp.Maximize(cp.sum(X)), cons); p.solve(solver="CLARABEL")
    return p.value

for name, A in [("C5", cycle(5)), ("C7", cycle(7)), ("C7bar", complement(cycle(7)))]:
    n = len(A); vals = {}
    for r in range(1, n+1):
        for S in itertools.combinations(range(n), r):
            vals[r] = min(vals.get(r, 99), theta(A[np.ix_(S, S)]) / r)
    print(name, {r: round(v, 7) for r, v in vals.items()})
```

Reported values: $C_5: r=5\to0.4472136$ (all proper $r$ give $\ge0.5$); $C_7: r=7\to0.4739525$ (proper $r$ give $\ge0.5$); $\overline{C_7}: r=7\to0.3014166$ (proper $r\ge3$ give $\ge1/3$, $r=1,2$ give $1,0.5$). The exact proof of §3.2 does not rely on the SDP numerics.

Additional exact certificates/checks used above (same method):
* $\phi_{\mathrm{rect}}(C_7)=7$: primal $w=1$ on the seven rectangles $\{u\}\times N[u]$; dual $y_{uv}=\tfrac12$ on each directed edge and $0$ on the diagonal — every all-1 rectangle contains at most two directed edge pairs, so the dual is feasible and has value $14\cdot\tfrac12=7$.
* $\phi_{\mathrm{rect}}(\overline{C_7})=14/3$: HiGHS primal has 14 rectangles of weight $1/3$; dual marginals are $(0,3),(0,4),(1,4),(2,5),(2,6),(3,1),(3,5),(4,0),(5,2),(5,5),(6,1),(6,2),(6,6)$ (values $1/3$ except $(4,0)=2/3$), total $14/3$.
* $\phi_{\mathrm{OH}}$ at $n=2$: the clique-only LP on $C_5^{\boxtimes2}$ / $C_7^{\boxtimes2}$ has value $25/4$ / $49/4$ at the uniform point $x\equiv1/4$; a single cutting-plane separation pass (shortest odd cycle with lengths $1-x_u-x_v$) finds shortest odd-cycle length $3/2>1$, so no violated odd-cycle inequality exists and the full odd-hole LP has the same value. (Theorem A1 proves this for all $n\ge2$.)
* $\phi_\vartheta$ density table: solve $\vartheta(H)=\max\{\langle J,X\rangle:\operatorname{tr}X=1,\ X\succeq0,\ X_{uv}=0\ (uv\in E(H))\}$ with CLARABEL for every nonempty induced subgraph $H$ of $C_5,C_7,\overline{C_7}$; minima are $1/2,1/2,1/3$ on proper subgraphs (attained at $K_2,K_2,K_3$), versus whole-graph values $0.4472136,0.4739525,0.3014166$. The exact argument of §3.2 needs only $\vartheta\ge\alpha$ on forests/perfect graphs and $\omega(\overline{C_7})=3$.

---

## 9. Honest status / handoff

* **No new bound below $\vartheta(C_7)$**; no change to the corridor $3.2588407547461085<\Theta(C_7)\le3.3176672073940954$.
* **Confirmed prior-art obstructions:** rank/fractional-Haemers rates $\ge7/2$; zerosumfree and diagonal rectangle covers collapse to $\bar\chi_f\ge7/2$; communication rectangle family exhausted at $\bar\chi_f$; topological invariants give only lower bounds or are homotopy-blind; Colin de Verdière/SAP and expectation-threshold hypergraphs already retired.
* **New here:** (i) precise fractional full-support biclique-cover functional B with exact values $5,7,14/3$ (and powers $25,49,196/9$), proof of validity/submultiplicativity/additivity, and an explicit co-homomorphism monotonicity counterexample $P_4\le\overline K_2$ ($3>2$); (ii) all-$n$ collapse theorem for the asymmetric odd-hole LP A, $\phi_{\mathrm{OH}}(C_7^n)=(7/2)^n$ for $n\ge2$, with the jump-coordinate observation that the only asymmetric point $(3,7/3)$ is an $n=1$ artefact; (iii) covering-closure lemma and the $\vartheta/\bar\chi_f$ density computation showing induced-subgraph fractional covers with known costs reproduce those costs on $C_5,C_7,\overline{C_7}$; (iv) the C5² no-rescue argument for convex/log-convex mixtures with A.
* **Status labels:** A's n=1 values, non-submultiplicativity and monotonicity witnesses: proved/computed (exact LP). A's all-$n$ formula: proved (Theorem A1) and numerically cross-checked at $n=2$. B's values and counterexample: computer-assisted exact rational LP (HiGHS, primal-dual) via the snippet; proofs of B1/B2 are elementary written proofs. The $\vartheta$ density table: numerical SDP corroboration of the exact argument in §3.2.
* **For the independent auditor / lead:** the strongest falsifiable claim to re-check is Theorem A1's uniform feasibility inequality $2L\le 2^n(L-1)$ (valid for all odd cycles $L\ge3$, $n\ge2$) and the exact values of B. The natural next combinatorial test (not run here) would be the odd-antihole variant of A on $C_7^{\boxtimes3}$ and the full-support fractional rectangle cover of $G_{27}$/Petersen, though neither is expected to enter the target window.
