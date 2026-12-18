# Smooth geodesic balls for the heptagon powers

Let $T_n=(\mathbb R/7\mathbb Z)^n$, and put $V_n=(\mathbb Z/7\mathbb Z)^n$. Write $d_\infty$ for the maximum of the shortest circular distances in the coordinates. Two distinct words are confusable in $C_7^{\boxtimes n}$ exactly when $d_\infty=1$.

## Realization on the physical torus

**Proposition.** For every $n\ge1$ and $\epsilon>0$, the physical torus admits a smooth Riemannian metric $g$, invariant under all integer translations, such that

$$d_\infty(x,y)\le d_g(x,y)\le(1+\epsilon)d_\infty(x,y)\qquad(x,y\in V_n).$$

In particular choose $\epsilon<1$. A physical independent set is exactly a packing of mutually disjoint open geodesic balls of radius one centered at its words. The balls are congruent by translation.

**Proof.** Construct the tensor on the period-one quotient $\mathbb R^n/\mathbb Z^n$. For each nonzero ternary vector $d\in\{-1,0,1\}^n$, identified with $-d$, take the closed straight loop $t\mapsto td$, $t\in\mathbb R/\mathbb Z$. These loops have no self-intersections, since $d$ has a coordinate of size one. Distinct loops meet only at parameters $0$ or $1/2$. An interior intersection forces equal supports. A same-sign coordinate then forces $t=s$, and an opposite-sign coordinate forces $t=1-s$. For distinct unoriented loops of the same support both signs of agreement occur.

Fix $1<L<1+\epsilon$. For the loop of direction $d$, write a real tangent vector $v=\alpha d+w$ with $w\perp d$ in the ordinary Euclidean inner product. Let

$$Q_d(v)=L^2\alpha^2+C\|w\|_2^2,\qquad C=(1-L^{-2})^{-1}.$$

For each $j$, Cauchy–Schwarz gives $|v_j|^2\le(|\alpha|+\|w\|_2)^2\le Q_d(v)$, while $Q_d(d)=L^2$. The Euclidean metric also dominates $|v_j|^2$.

Delete short open parameter intervals around $0$ and $1/2$ from each loop. The remaining finitely many compact arcs of different loops are disjoint and have disjoint open neighborhoods. Choose a smooth cutoff supported in each loop's neighborhood and equal to one on its remaining arcs. On that neighborhood take the convex combination of the Euclidean metric and $Q_d$ given by this cutoff. Elsewhere use the Euclidean metric. The resulting tensor is smooth, positive definite, and still dominates $|v_j|^2$ for every $j$. Choose the neighborhoods sufficiently small to avoid all the other loops, including their deleted portions, which are disjoint from these compact arcs. Away from its remaining arcs a loop then sees only its own blend and the Euclidean metric. If the deleted parameters have total length $\eta$, the length of each loop is at most $L+\eta\max(L,\sqrt n)$. Taking $\eta$ small gives the upper bound $1+\epsilon$ for every loop.

Pull the metric back to the seven-torus. Domination of each coordinate speed implies $d_g\ge d_\infty$, even for arbitrary real points. Integer translations preserve the tensor. Thus every ternary step between integer words costs at most $1+\epsilon$. Any two words can be joined in $d_\infty$ ternary steps by taking shortest circular steps simultaneously in each unfinished coordinate. This gives the upper inequality. On the compact Riemannian torus a minimizing geodesic has a midpoint, so two open balls of radius one intersect exactly when the distance between their centers is less than two. This proves the packing statement for grid centers.

## Arbitrary real centers can be allowed at fixed dimension

**Theorem.** For each fixed $n$ one can choose a smooth periodic metric on the physical torus whose maximum number of disjoint open geodesic balls of radius one, allowing centers anywhere, is exactly $\alpha(C_7^{\boxtimes n})$. The discrete packing uses the same integer centers.

First refine the period of the preceding construction to $1/k$, for an integer $k\ge1$. In coordinates its tensor at $z$ is the preceding tensor evaluated at $kz$, with no change of tangent-vector scale. A ternary step of the refined grid now costs at most $(1+\epsilon)/k$. All tensor values are bounded above by $R^2$ times the Euclidean tensor with $R=\max(1,L,\sqrt C)$. Round two real points to nearest fine-grid vertices. Each endpoint costs at most $R\sqrt n/(2k)$ to move, and rounding increases $d_\infty$ by at most $1/k$. Consequently, on the entire real torus,

$$d_\infty(x,y)\le d_g(x,y)\le (1+\epsilon)d_\infty(x,y)+\frac{1+\epsilon+R\sqrt n}{k}.$$

Since $d_\infty\le7/2$, first choosing small $\epsilon$ and then large $k$ makes the uniform additive error at most any prescribed $\tau>0$. The metric retains the integer-grid comparison of the proposition by concatenating refined steps.

Here is a finite choice of the required accuracy. For $M\ge2$, if $M$ real centers have all pairwise $d_\infty\ge2-\tau$ with $M\tau<1$, there exists a physical independent code of size $M$. In fact for each pair choose a channel coordinate and an integer $h$ so that its directed representative difference there, plus $7h$, lies in $[2-\tau,5+\tau]$. In each coordinate this imposes directed difference constraints $z_j-z_i\le c_{ij}+\tau$ with integer constants. Around any simple directed cycle of length $r\le M$ the constants sum to at least $-r\tau>-1$, hence to at least zero. The system with the slacks removed therefore has no negative cycle. Add a zero-weight edge from an auxiliary source to each vertex. Its integral shortest-path distances give potentials meeting every original bound $z_j-z_i\le c_{ij}$. Reducing the resulting integer positions modulo seven gives a separating coordinate for each pair.

Choose $\tau<1/(\lfloor(7/2)^n\rfloor+1)$. The physical volume bound gives $\alpha\le\lfloor(7/2)^n\rfloor$. If the smooth metric admitted $M=\alpha+1$ disjoint unit balls, their centers would have $d_\infty\ge2-\tau$ and hence would produce an integer packing of size $M$, a contradiction. Conversely every physical optimum has $d_g\ge d_\infty\ge2$ on its distinct centers. This proves the theorem. It gives an equality of maximum counts for a carefully refined metric at each fixed dimension. The metric may vary with $n$, and the refinement need not efficiently find an optimum.

## Why the intrinsic product construction stops at dimension three

Suppose each letter in coordinate $i$ is represented in a Riemannian manifold $M_i$, full words have the corresponding product placements, and distances use the ordinary product metric on $\prod_i M_i$. Let $D_i$ be the largest distance between neighboring letters in coordinate $i$. Some confusable pair in the product has distance $\sqrt{\sum_i D_i^2}$, by choosing maximizing adjacent pairs independently. A pair that differs by two letters only in a coordinate of smallest $D_i$ has distance at most $2\min_iD_i$, by the triangle inequality there. If $n\ge4$ no single distance threshold can separate all confusable from all distinguishable pairs. For $n\le3$ the ordinary flat product with standard seven-circles does separate them by the threshold two. The variable metric above couples directions to position.

## A volume ceiling for every such representation

Let $B_x$ be equal-volume measurable regions in a probability space, one per word, with physically distinguishable words assigned disjoint regions. A point belongs to at most $2^n$ regions. Indeed their word labels form a clique, whose projection to any coordinate has at most two letters. Integrating this multiplicity gives $7^n\operatorname{vol}(B_x)\le 2^n$. The upper estimate $|I|\le1/\operatorname{vol}(B_x)$ obtained from disjoint regions is therefore always at least $(7/2)^n$. The half-open physical cubes attain this volume ceiling. Any stronger upper estimate from a deformed metric must control packing density or other relations among multiple regions. Pointwise geodesic realization alone leaves the capacity interval unchanged.

## The optimal margin on a round sphere with orthogonal distinguishable words

There is a different Riemannian realization compatible with tensor products. Put $s=2\cos(\pi/7)$ and $a=1/s$. The matrix $I+aA(C_7)$ is positive semidefinite, since the cycle has least eigenvalue $-s$. Its $n$th tensor power is the Gram matrix of unit vectors in a round sphere. The ambient spherical distance is $\pi/2$ for distinguishable pairs and at most $\arccos(a^n)<\pi/2$ for confusable pairs. This is the angular form of the [Lovász representation](README.md). Tensoring vectors differs from using the intrinsic Riemannian product metric.

**Sharpness.** Consider any real unit Gram representation indexed by the words with zero inner product for each distinguishable pair. The average inner product over pairs that move by one in every coordinate is at most $a^n$. Consequently the tensor construction maximizes the minimum confusable inner product, even allowing arbitrary dimensions and nonproduct representations. The optimal angular margin from the right angle is $\arcsin(a^n)$.

To prove the average bound, symmetrize the Gram matrix under translations and independent sign changes in all coordinates. This preserves that average, positive semidefiniteness and the diagonal one. The result is a convolution kernel. For ternary differences its value is $b_S$ where $S$ is the support of the difference, with $b_\varnothing=1$. It vanishes at all other differences. Its Fourier eigenvalues are the values of the multiaffine polynomial

$$P(z)=\sum_{S\subseteq[n]}b_S\prod_{j\in S}z_j,\qquad z_j=2\cos(2\pi k_j/7).$$

In particular $P\ge0$ at all corners of $\{-s,2\}^n$, which are actual frequency samples. Let the $Z_j$ be independent samples from these two endpoints with mean zero. Set $d(2)=1/s$ and $d(-s)=-1/2$. Directly $\mathbb E d(Z)=0$ and $\mathbb E[Zd(Z)]=1$. Independence extracts the top coefficient,

$$b_{[n]}=\mathbb E\!\left[P(Z)\prod_j d(Z_j)\right]\le s^{-n}\mathbb E P(Z)=s^{-n}.$$

Here $|d|\le1/s$ and $P(Z)\ge0$. The coefficient $b_{[n]}$ is precisely the average asserted. The tensor kernel has $b_S=a^{|S|}$ and attains equality.

**Uniqueness.** Equality in the average bound forces the original Gram matrix itself to be the stated tensor. Indeed $s<2$, so the multiplier $\prod_jd(Z_j)$ is strictly less than $s^{-n}$ whenever an endpoint $-s$ occurs. Each of those corners must have $P=0$. For every nonzero frequency $k\in\{0,3,-3\}^n$, the corresponding character then has zero quadratic form against the symmetrized Gram matrix. This form is an average of nonnegative quadratic forms and includes the original matrix. Hence the character is in the kernel of the original positive semidefinite Gram matrix as well. Fix any original word $x$. Its row is supported on $x+\{-1,0,1\}^n$. In the relative coordinates $u=y-x$, its Laurent polynomial must vanish at the $3^n-1$ nonzero frequencies just described. Evaluation at the whole $3^n$-point grid is invertible, since in each coordinate the exponents $-1,0,1$ evaluated at the three distinct seventh roots for $0,3,-3$ give a Vandermonde matrix up to nonzero column factors. Thus the row coefficients lie in a one-dimensional subspace. The tensor kernel row belongs to it, and both have coefficient one at $u=0$. They coincide for every $x$.

This restricts angular-margin improvements under exact nonedge orthogonality. The proof supplies no stronger estimate on the cardinality of an independent code.
