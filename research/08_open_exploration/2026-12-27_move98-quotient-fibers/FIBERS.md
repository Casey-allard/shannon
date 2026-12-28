# Partial cosets and a rank bound for their support

**Question.** Can a lift reach the Lovász rate by using many quotient words and filling only part of each coset? [B48](../../../docs/OBSTRUCTION_MATRIX.json) concerns an upper estimate on the quotient. The [original sufficient construction](../2026-12-21_shannon-c7-first-principles-program/PHASE1_SYNTHESIS.md) took entire cosets, which forces the support itself to be a code. We allow independent choices of subsets in different cosets, including adjacent cosets. This changes the construction without assuming a converse to the quotient implication.

## Exact constraint

Use $\pi(a,b,c)=(b-2a,c-3a)$ over $\mathbb F_7$, with kernel $H=\langle(1,2,3)\rangle$. The [quotient $Q$](../2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w5_qh_cert/README.md) has 49 vertices. Write $x\sim y$ if $y-x$ lies in the image of $\{-1,0,1\}^3$, including equality. Every nonzero kernel word has a coordinate of Lee size three. Thus no two ternary differences have the same image. Write $\nu(y-x)$ for the first coordinate of the unique ternary lift when $x\sim y$, and set it to zero elsewhere.

A point over $x$ with parameter $t$ is $(t,x_1+2t,x_2+3t)$. Over quotient words $x\in Q^n$ take fibers $F_x\subseteq\mathbb F_7^n$ and denote their nonempty support by $S$. The union $C$ is a code in $C_7^{\boxtimes 3n}$ exactly when
$$
(F_x+\nu(y-x))\cap F_y=\varnothing
\quad(x,y\in S,\ x\ne y,\ x\sim y).
$$
Here both the relation and $\nu$ are coordinatewise. Within one fiber the only confusable differences are zero. Between fibers the unique shift is forced by the displayed parametrization.

For example, take $F_x=\ker L$ for one rank-$r$ linear map on $\mathbb F_7^n$. The only forbidden pairs on $S$ are confusable quotient pairs with $L\nu(y-x)=0$. The code then has size $7^{n-r}|S|$. Affine translates of this common kernel give at most a factor $7^r$ improvement in support by retaining a most frequent translate. With $r=o(n)$ this costs zero asymptotic rate. There is no such common-kernel hypothesis in the theorem below.

## A necessary condition for every dense lift

Write $G=Q^{\boxtimes n}[S]$. A fitting matrix $M$ over $\mathbb F_7$ has $d\times d$ identity diagonal blocks and zero blocks on distinct nonadjacent pairs. Let $h(G)$ be the infimum of $\mathrm{rank}(M)/d$ over all such matrices and positive $d$ (fractional Haemers). For integer $w\ge0$ put
$$
T_w=\#\{a\in\{0,\ldots,6\}^n: |\textstyle\sum_i a_i-3n|>w\},\qquad
D_w=\sum_{j=0}^{\min(n,2w)}\binom nj49^j.
$$
**Theorem.** For any such code,
$$
|C|\le 2|S|T_w+7^n D_w h(G).
$$
In particular, if $\delta=|C|/(7^n|S|)=e^{-o(n)}$ along a sequence of nonempty codes, then
$$
|S|e^{-o(n)}\le h(G)\le h(Q)^n.
$$
This applies anew to every subfamily satisfying the density condition.

**Proof.** Replace each block $M_{xy}$ by $M_{xy}\otimes T_{\nu(y-x)}$, with row $t$, column $s$ entry of $T_v$ given by $[s-t=v]$. Restriction of this lifted matrix to $C$ on both sides gives the identity of order $d|C|$ by the exact constraint. Thus the full matrix has rank at least $d|C|$.

On each **full** fiber identify the basis vector at $s$ with $\prod_i(1+u_i)^{s_i}$ in $\mathbb F_7[u_1,\ldots,u_n]/(u_1^7,\ldots,u_n^7)$. This is an invertible triangular basis change by the binomial formula. The shift acting on columns is multiplication by $\prod_i(1+u_i)^{-v_i}$ since $(1+u_i)^7=1$. Project on both sides to the monomials of total degree within $w$ of $3n$. Each side loses rank at most $d|S|T_w$. The code restriction was used **before** this projection.

Expand each local shift as $I+(T-I)$. A term selecting the second summand on axes $J$ raises degree by at least $|J|$, so it vanishes after compression if $|J|>2w$. For a surviving $J$, fix the row letters $x_J=a$. The product of the selected differences on the fiber space now depends only on the column $y$. The term restricted to these rows factors as a row projector times $M\otimes I_{7^n}$ times a block diagonal operator indexed by $y$, with the degree projections outside. Its rank is at most $7^n\mathrm{rank}(M)$. There are at most $49^{|J|}$ choices of $a$. Sum the ranks, divide by $d$ and take the infimum.

For completeness, the omitted fraction is at most $2\exp(-w^2/(18n))$. A centered uniform digit in $[-3,3]$ has moment generating function at most $\cosh(3t)\le e^{9t^2/2}$ by convexity and the power series. Multiply for independent digits and apply the exponential tail estimate at $t=w/(9n)$ on each side. Choose $w=\lceil\sqrt{18n\log(8/\delta)}\rceil=o(n)$. Then $2|S|T_w\le|C|/2$ and $D_w=e^{o(n)}$ by $\binom nj\le(en/j)^j$ for $j>0$. Finally tensor a fitting matrix for $Q$ and restrict to $S$, then take the infimum. This proves the assertion.

## What this changes

Let $\tau$ be the supremum of $\limsup |S|^{1/n}$ over these dense sequences, allowing subsequences of lengths. Full cosets, the theorem and the cycle bound give
$$
\Theta(Q)\le\tau\le\min\{h(Q),\Theta(C_7)^3/7\}\le\vartheta(C_7)^3/7=\vartheta(Q).
$$
The last identity is from the linked quotient certification. Reaching the right endpoint forces equality on C7. A smaller $h(Q)$ would exclude **every dense lift**, leaving exponentially sparse fibers and the unrestricted cycle question open. [Move 11a](../2026-12-23_move11a-s4-qh-minrk-decision/README.md) ruled out scalar rank five over the prime fields of orders two and three. It did not compute $h(Q)$ in characteristic seven.

The [older modular argument](../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_REP.md#L114) used the same truncated algebra. B11 pays the total degree to fit the ambient cycle. Here the fitting matrix already handles quotient nonedges. We discard a controlled number of dimensions **per occupied fiber**, then only short products of shift differences survive. For exponentially sparse fibers the width need no longer be sublinear, and the proof loses its rate conclusion.

**Controls.** With independent support the fitting matrix is forced to be an identity, giving $h(G)=|S|$ exactly. More generally with zero shifts the fibers at a fixed parameter always form a code, consistent with the diagonal and nonlinear keyed pentagon controls. A fitting matrix restricts to an identity on every independent set, including for Haemers' graph. We require characteristic seven for the shift calculation and infer no comparison between fields. No new multiplicative graph parameter or W32.3 complement claim is made. The [finite check](checks/shifts.py) verifies the local identities. The asymptotic inequality is a written proof.

## One parity and the remaining extraction problem

Take $L(v)=\sum_i c_i v_i$ and require $L\nu(y-x)\ne0$ on all edges of $G$. The ambient matrix
$$
P_{xy}=1-\left(\sum_i c_i\nu(y_i-x_i)\right)^6
$$
has diagonal one and vanishes on those edges by Fermat. It fits the **complement** of $G$. Its rank is at most $\sum_{j=0}^{\min(6,n)}\binom nj49^j$ because every expanded term involves at most six row coordinates. Group by their support and fix their letters. Each group then has at most $49^j$ distinct rows. Multiplying the blocks of any fitting matrix for $G$ by the corresponding scalars of $P$ gives an identity. Decomposing $P$ into rank-one terms bounds this identity's rank by the product of the original ranks. This gives a polynomial version of the necessary condition. It also bounds every clique of $G$ polynomially. Neither argument supplies a large independent set.

If the edge labels $L\nu(y-x)$ sum to zero on every oriented cycle, path sums from a base point in each component give a seven-coloring. Partition into $e^{o(n)}$ induced subgraphs with this property and one obtains an independent subset of relative size $e^{-o(n)}$. Such a partition is equivalent up to a factor seven to a coloring, since independent sets satisfy the cycle condition vacuously.

**Failure of a single global potential.** Use $n=1$, $c_1=1$, $a=(1,2)$ and $S=\{0,a,2a\}$. Both $\nu(a)$ and $\nu(2a)$ are $-1$. The three directed differences $a,a,-2a$ are legal and sum to zero, but the shifts sum to $-1$. Every pair passes the parity test. This triangle alone gives no exponential separation. In a Cartesian product of copies, the pair $(0,a),(a,0)$ already cancels for equal weights. More generally all powers of this triangle are cliques in the ordinary quotient graph and the polynomial bound applies to any one-parity admissible subset.
