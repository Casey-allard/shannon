# The unrestricted comparison is equivalent to a weighted Gram inequality

The [entry cap](SHELLS.md) is sufficient but can fail. Here is an exact test, removing both the graph parameter optimization and the requirement of a constant handle from the question. Its converse uses arbitrarily long powers, so a proof at a single fixed input length does not transfer automatically.

Fix $3\le r<7/2$. Write $D=aI+bA(C_7)$ as in [Profiles](PROFILES.md). The following are equivalent.

1. For every nonempty finite graph $H$, $F_r(H)\le\vartheta(H)$.
2. For every finite list of unit real vectors $v_i$ and associated input strings $x_i$ of common arbitrary length $m$, with $v_i\perp v_j$ whenever the strings are separated, and every nonnegative $p$,
$$
 \left\|\sum_i p_i v_i\right\|^2
 \le \sum_{i,j:\langle v_i,v_j\rangle\ne0}p_i p_j D^{\otimes m}(x_i,x_j).
$$

From 2 to 1, take an optimal theta dual Gram for $H$ and copy the unit vector of each label to all its occurrences. Its Gram dominates $J/\vartheta(H)$ and its nonzero support is contained in the tested pairs. Thus 2 gives the required lower bound on energy.

Conversely suppose 2 fails. Write $M$ for the Gram and $K$ for the right-hand kernel including the nonzero mask. Let $L=p^\top Mp>R=p^\top Kp>0$. Take $n$ copies and split $p^{\otimes n}$ into vectors $p_P$ supported on the different empirical types of index strings. Their number $t$ is at most $(n+1)^{|p|}$ where $|p|$ denotes the number of indices. Gram Cauchy and entrywise nonnegativity respectively give
$$
 L^n\le t\sum_P p_P^\top M^{\otimes n}p_P,
 \qquad R^n\ge\sum_P p_P^\top K^{\otimes n}p_P.
$$
Choose $n$ with $(L/R)^n>t$. On some type the first quadratic form exceeds the second. The product weight is constant there. Make the distinct index strings of that type the vertices of a graph, joining pairs for nonzero tensor Gram entries. This is a valid output graph with concatenated inputs because nonzero entries require confusability in every block.

By transitivity of coordinate permutations the restricted Gram has constant row sum $s$, and is PSD with diagonal one. If the type has size $N$, it dominates $(s/N)J$ and hence its graph has theta at most $N/s$. Uniform mass on this type has energy strictly below $s/N$, since the restricted tensor of $K$ is exactly its energy matrix. This violates 1.

A failure of this test gives an actual graph violating the comparison. It need not give an improved code on the heptagon. The output graph is selected by Gram support and the proof supplies no efficient separation-preserving realization in heptagon powers.

### The one-input weighted test and cycle constraints

This is stronger than testing one input before taking powers. For $3\le r\le T$ we prove 2 for one input whenever the graph of nonzero off-diagonal entries has no $K_4$ minor. In fact the proposed completion below satisfies **all** cycle inequalities even without that hypothesis.

Take $3\le r\le T$, $b=7/r-2$, $q=1-b=a-1$. To eliminate adjacent indices with equal input, shift their combined mass to one endpoint. The difference between the left and right sides is convex on this segment by Gram positivity and constancy of the two-by-two energy block. A violation persists at some endpoint. Discard zero masses. The remaining graph is properly mapped into the seven-cycle, hence every odd cycle has length at least seven. The argument below needs only this odd girth condition.

Write $p_i>0$ and set
$$
 \lambda_i^2=q+b\sum_{k\sim i}p_k/p_i.
$$
On each edge request correlation $-1/(\lambda_i\lambda_j)$ on unit vectors. Indeed $\lambda_i^2\lambda_j^2\ge(q+bt)(q+b/t)\ge1$ for $t=p_i/p_j$. If these correlations are completable, multiply their Gram on both sides by the diagonal of $p_i\lambda_i$ and pair with $M$. Nonnegativity of this trace gives
$$
 \sum_{i\sim j}p_i p_j M_{ij}\le\sum_i p_i^2\lambda_i^2
 =q\sum_i p_i^2+b\sum_{i\sim j}p_i p_j
$$
using ordered edges. Adding the ordinary diagonal proves 2.

Let $\delta_{ij}=\arccos(1/(\lambda_i\lambda_j))\in[0,\pi/2]$. By [Laurent, Theorem 4.7](https://pure.uvt.nl/ws/files/1216905/Real.pdf) on graphs without a $K_4$ minor it suffices to check each cycle and each odd subset of its edges. The sum of $\delta$ on that subset plus $\pi-\delta$ off it must be at least $\pi$. With two or more excluded edges this is automatic. With exactly one excluded edge we need its $\delta$ bounded by the sum on the complementary path. The internal vertices of this path pair along edges, so the product of the endpoint factors $\lambda_i\lambda_j$ is at most the product of edge factors along the path. This gives the angle inequality since cosine of a sum up to $\pi/2$ is at most the product of cosines. Larger sums are automatic.

It remains to lower bound the sum of deficits on an odd cycle of length $n\ge7$. Drop neighbors outside this cycle. Products $\lambda_i^2\lambda_j^2$ only decrease. We can further decrease $b$ to $b_0=1/\cos(\pi/7)-1$. Indeed for the two neighbor sums $A,B$ we have $AB\ge1$, $A+B\ge2$ and
$$
 (q+bA)(q+bB)=1+b(1-b)(A+B-2)+b^2(AB-1)
$$
is increasing through $b\le1/3$.

Use indices modulo $n$, $t_i=\log(p_{i+1}/p_i)$ and $\delta_i$ on that edge. Cauchy on the two three-term sums gives
$$
 \lambda_i\lambda_{i+1}\ge1+b_0\exp((t_{i+1}-t_{i-1})/2).
$$
For $s\le5$, $f(s)=\arccos(1/(1+b_0 e^s))$ lies above its tangent at zero. Indeed $f'(s)=\sqrt z/((1+z)\sqrt{2+z})$ with $z=b_0e^s$, increasing then decreasing with turning point $1-z-z^2=0$. The tangent comparison therefore follows from $f(5)>1.50>\pi/7+5f'(0)$ and convexity up to the turning point. If all $|t_i|\le5$, summing the tangent estimate gives at least $n\pi/7$ by cancellation.

Otherwise a vertex has a neighbor more than $e^5$ times heavier. Both edges at this vertex have $\delta>1.31$ by $\lambda_i^2\lambda_j^2\ge q(q+b_0 e^5)$ at $q=1-b_0$. Any two consecutive cycle edges have sum of deficits at least $0.27$. Indeed if both are below $0.27$, each has $|t_i|<1$ by
$$
 \sec^2\delta_i\ge1+b_0 q(e^{t_i}+e^{-t_i}-2).
$$
Then for each edge the other contributes an extra term at least $b_0 q/e$ beyond one in this bound on the product, so each deficit exceeds $0.15$. Among the remaining $n-2$ edges choose two disjoint consecutive pairs. The total exceeds $2(1.31)+2(0.27)>\pi$.

For transparent numerical margins one can use $0.1099<b_0<0.1100$, $2.718<e<2.719$ and $3.14159<\pi<3.14160$, with alternating cosine series through degrees six and eight as lower and upper bounds. The cycle conditions alone give no completion theorem on the remaining graphs. No claim about weighted one-input tests on arbitrary support follows from the unweighted result in G81.

### Reducing a counterexample in any input dimension

Choose a violating family with fewest positive indices, then smallest Gram rank. The support graph is connected and has no clique separator. The independent reviewer supplied this split. If a clique $C$ separates nonempty sets $A,B$, the vector spans on $A,B$ are orthogonal. Extend these to an orthogonal decomposition of the ambient space. Project onto each summand, absorb each projected norm into the mass, normalize and discard zero vectors. The two left sides sum to the original by Pythagoras. No new edge is possible except within $C$, already complete. For each pair the two products of projected masses sum to at most the original mass product by Cauchy, so the right sides sum to at most the original. One smaller family must violate.

There is also a rank restriction. On the span of the vectors every symmetric operator $Z$ satisfying
$$
 \langle v_i,Zv_j\rangle=0\quad\text{whenever }i\ne j,\quad\langle v_i,v_j\rangle=0
$$
must be scalar. Otherwise subtract a scalar to make $Z$ indefinite. The positive semidefinite segment $I+tZ$ has two finite singular endpoints and $I$ is their convex combination. Apply the square roots of the endpoints to the vectors, again absorbing norms into masses. The weighted average of left sides is unchanged. No new edge can appear and weighted Cauchy on each pair bounds the average of right sides by the original. Either endpoint giving a violation has smaller rank or fewer indices, impossible. In particular rank $k$ needs at least $k(k+1)/2-1$ unordered nonedges.

Independent review verified the equivalence and cycle calculation. [Rational angle bounds](../checks/gram_angles.py) check the constants. These conclusions test the all-graph comparison and do not improve either endpoint for the heptagon.

### A residual estimate and its shortfall

We can remove the minor hypothesis from a weaker estimate if the Gram entries are nonnegative. After the same elimination, choose $b_0=2u-1$, $u=1/(2c)$ and $c=\cos(\pi/7)$. Write $M=I+W$, $A$ for its off-diagonal support, $N=\|p\|^2$ and $d=p^\top A p$. The target is
$$
 p^\top Wp\le (1-b)N+b d.
$$
If $d\le N$, use $W\le A$ entrywise. If $d>N$, it suffices to work at $b=b_0$ since $r\le T$.

Let $U$ be diagonal with entries $\exp(6\pi i x_v/7)$ for the one-symbol input. The real part of $U^*MU$ is $I-cW$ by proper coloring. Hence $W\preceq I/c$ and $\Delta=N/c-p^\top Wp\ge0$. We need $\Delta\ge b_0(2N-d)$.

On each of the seven adjacent color pairs $e$ let $p_e$ be the restricted vector and $W_e,A_e$ the restricted matrices. Include all vertices of those two colors, including isolated ones. At a vertex let $X,Y$ be the two incident entries of $W_e p_e-u p_e$, one for each neighboring color. The corresponding component of $U^*MU p$ has real part $-c(X+Y)$ and imaginary part $\pm\sqrt{1-c^2}(X-Y)$. Consequently
$$
 2(1-c^2)\sum_e\|W_e p_e-u p_e\|^2
 \le \|MU p\|^2\le (1+1/c)c\Delta.
$$
The second inequality uses $0\preceq M\preceq(1+1/c)I$.

On a single pair, abbreviate $z=p_e$, $V=W_e$. Nonnegativity gives
$$
 \|Vz\|^2\ge\sum_{ij} V_{ij}^2 z_j^2
 \ge\sum_{ij} V_{ij}^2 z_i z_j
 \ge 2u z^\top Vz-u^2 z^\top A_e z,
$$
by symmetry and completing squares on edges. Thus
$$
 \|Vz-uz\|^2\ge u^2(\|z\|^2-z^\top A_e z).
$$
Each vertex appears twice and every edge once. Summing yields
$$
 b_0(2N-d)\le\frac{b_0(1+1/c)c}{2(1-c^2)u^2}\Delta=2c\Delta.
$$

This coefficient is strictly greater than one. The estimate by itself does not prove the desired result. For signed entries even the first inequality in the bound on $\|Vz\|^2$ can fail by cancellation.

#### Charging the positive residuals

The independent reviewer improved the factor while retaining nonnegativity. On a color pair let $h=Vz/u-z$. Then
$$
 \|z\|^2-z^\top A_e z\le\|h\|^2-\tfrac23\|h_+\|^2.
$$
For one edge with entries $x\le y$, $t=V_{ij}/u$, put $P=ty-x$, $Q=tx-y$. We need $P^2+Q^2-(x-y)^2\ge2(P_+^2+Q_+^2)/3$. If both residuals are nonpositive this follows from the previous argument. If both are positive then $t\ge1$ and $(1+t)(y-x)=P-Q$, proving the claim. When only $P>0$, divide by $y^2$ and write $s=x/y\le\min(t,1/t)$. The required nonnegative expression is
$$
 (t^2-2/3)s^2+(2-8t/3)s+t^2/3.
$$
For $t\ge1$ the discriminant is $4(1-t)^3(3+t)/3\le0$. For $0\le t\le1$ the endpoint values at $0,t$ are $t^2/3$ and $t(t-1)^2(t+2)$. The quadratic is concave or its derivative at $t$ is $2(t-1)(t^2+t-1)\le0$ in the convex case. To sum edges, at a vertex of mass $x$ combine nonnegative contributions $s_j$ to $Vz/u$. The function $s^2-2(s-x)_+^2/3$ is convex and vanishes at zero, hence superadditive on nonnegative arguments. The linear terms add exactly.

Put $k=2c^2-1$ and $l=2-\sqrt{1+3k^2}$. The local squared residual $X^2+Y^2+2kXY$ dominates $l(X^2+Y^2-2(X_+^2+Y_+^2)/3)$. For opposite signs this is the smaller generalized eigenvalue against diagonal weights $1/3,1$, and equal signs are immediate. Thus the improved inequality reads
$$
 b_0(2N-d)\le \frac{b_0(1+c)}{u^2 l}\Delta.
$$
The coefficient is still about $1.28$. Improving it to one would solve this nonnegative case, with the signed and many-input cases still separate.

### Completion is necessary at every length

The earlier Caro–Wei argument (cycle25/sift) compared unweighted totals. Retain each vertex separately and test membership in the theta body. This also avoids assuming nonnegative Gram entries in the residual approach.

Fix a graph $G$ whose edges map to confusable inputs. Put $K_{ij}=D^{\otimes m}(x_i,x_j)$ on the diagonal and edges, zero otherwise. Require the Gram test with this fixed right side for all unit Grams supported in $G$ and all masses. Allowing zero Gram entries on edges is harmless for the universal question by nonnegativity of $K$ and taking the exact support for the converse.

**Equivalence.** For every strictly positive $p$, require a PSD completion with diagonal $(Kp)_i/p_i-1$ and edges $-1$. Equivalently, $p_i/(Kp)_i$ are the squared projections of unit vectors onto a common unit handle with adjacent vectors orthogonal. Indeed add $J$ to the completion by adjoining a common unit component and normalize. Conversely orient projections positively, scale to projection one and subtract the handle.

Sufficiency follows by pairing with $Z=\operatorname{diag}(p)M\operatorname{diag}(p)$ and taking limits. For necessity, projections of PSD matrices to the specified entries form a closed cone since bounded diagonal bounds every entry. Separating a failed completion gives a PSD $Z$ supported in $G$ with negative pairing, by self-duality and filling unspecified positions of the separator with zeros. But with $s_i=\sqrt{Z_{ii}}$, normalize its nonzero rows and columns to a correlation matrix, supplying orthogonal unit vectors at zeros. The Gram test and AM–GM yield
$$
 \langle J,Z\rangle\le s^\top K s\le\sum_i s_i^2(Kp)_i/p_i,
$$
a contradiction. The last inequality pairs the two orientations of each edge.

**Size of a neighborhood.** Independent review confirmed the equivalence and gave this additional restriction. For a minimum-order failure maximize the ratio $p^\top Mp/(p^\top Kp)$ for fixed Gram on the simplex. Its maximum $\rho>1$ is interior. Hence $\rho K-M$ is PSD by varying along every line through the maximizer in the positive cone. Its kernel is the span of the maximizer since any other direction in the kernel can be combined with it to reach the boundary of the simplex. Consequently $K$ is positive definite, as any null vector would also annihilate $M$ and the maximizing vector has positive energy.

Adjacent equal inputs are excluded by the two-by-two minor. For any independent set $I$ in the neighborhood of $i$, the Schur complement now gives
$$
 \sum_{j\in I}(b/a)^{2d_H(x_i,x_j)}<1.
$$
For one coordinate the neighborhood is independent, so at $3\le r\le T$ every degree is at most 295 (use $b\ge 0.1099$). In general, neighbors with identical input form an independent set. Summing the bounds over possible nonzero differences gives degree below $(1+2(a/b)^2)^m-1$ for $m\ge1$. Order remains unbounded.

**Projection.** If a set of $s$ coordinates meets every edge difference and $B^s\le a^m$ with $B=7/T$, completion is automatic. Tensor the heptagon primal unit representations on those positions, giving squared projection $B^{-s}$ and orthogonality on edges. After scaling to projection one, increase the diagonal independently with private orthogonal directions to reach $(Kp)_i/p_i\ge a^m$. This extends the single-coordinate exclusion in G82 to the weighted test.
