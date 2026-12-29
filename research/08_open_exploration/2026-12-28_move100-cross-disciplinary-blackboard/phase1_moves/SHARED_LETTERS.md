# B153 · One common positive lift for both global pools

[Shared letters from G68](../G68.md) · [Two lifts](TWO_CORES.md) · [Direct multiplication](JOIN.md) · [Integer and rational checks](../checks/latent.py)

B152 multiplied ratios on observed boards. We multiply on the ternary inputs **before** projecting to boards. The common core restores exactly the B151 final weight. Its intermediate lifts can differ from B151's. The particular prescribed-strip completion of B152 remains separate.

## Construction

Use the simple connected cubic bipartite global graph of B151. Write $p=L/(1+2u)$ on $0,\pm1$. At every edge take independent $i,j,k\sim p$, independently between edges. The board and ports are
$$
 (x,y)=(j+k,i+j-k),\qquad h_1=2i+4j,\qquad h_2=-2i+4k .
$$
Thus the board law is $\kappa$. At a left vertex absorb each incidence sign into $i,j$. At a right vertex absorb the sign into $-i,k$. Locally write $I$ for the three resulting shared letters and $J'$ for the private letters. Put $v=2\sum I+4\sum J'$ modulo seven and $J_a(I)=\Pr(v=a\mid I)$. All seven probabilities are positive.

We give a real ratio $f(I,v)\in[-1,1]$, symmetric in the three positions, equal to one on $v=0,\pm1$. Write $\mathcal R$ for its product over vertices. With $E,c(d)$ from B151, set
$$
 F_0(d)=\delta_0(d)+E T^{2r}\kappa^{\otimes m}(d)
       \left[6-.8c(d)\,\mathbb E(\mathcal R\mid d)\right].
$$
This core is nonnegative, has unit origin and satisfies the board envelope by B151. On restoring both pools all ratios on the surviving support are one. Thus the entire restored weight, the limiting $.6$ frequency, and the B147 joint law proved for it in B151 are unchanged. Each intermediate lift is nonnegative and bounded by the same majorant used there, so its projection after removing the origin has the same exponentially small maximum. Its total mass is at least a constant times $T^r$ by $6-.8>0$, independent triples in the opposite pool and negligible cutoff. This retains both B141 estimates. We prove $F_0$ has nonnegative transform, hence so do its intermediate lifts by multiplication by positive-definite factors.

## Balancing the conditional corrections

Use $b_a,d_a$ from B148. For $a=2,3$ require
$$
 Y_a(I)=J_a(I)(1-f(I,a)),\qquad
 \mathbb E[Y_a(I)\mid I_1,I_2]=(b_a-d_a)/T.
$$
Define negative fibers by $f(I,-a)=f(-I,a)$. There are ten sorted ternary triples, indexed from zero in lexicographic order. Supplement the six equations for sorted pairs by these values of $Y_a/J_a$.

| Fiber | Indices | Ratios of removed mass |
|---|---|---|
| 2 | 0,1,4,8 | 1.811 on each |
| 3 | 0,2,7,8 | .814, .001, .814, .814 |

Rational interval elimination brackets the unique solution. All ratios are strictly between zero and two. The displayed free parameters are exact decimals.

## Fourier tensors

Put $\omega=e^{2\pi i/7}$. Any board frequency decomposes uniquely into the two incident signed port forms, since they are a basis. The Fourier transform of $T^{2r}\kappa^{\otimes m}\mathbb E(\mathcal R\mid d)$ is the edge contraction of the following tensors, with $\ell\in\mathbb F_7^3$ the three incident coefficients:
$$
 B_\ell(I)=\sqrt{p^{\otimes3}(I)}\ T
 \mathbb E_{J'}[f(I,v)\omega^{\ell\cdot(2I+4J')}].
$$
Indeed the private letters separate by vertex and the two square roots on each edge multiply to the law of the shared letter. Each edge identifies its two indices up to negation, an orthogonal permutation fixing $e=(\sqrt{p(t)})_t$.

For $\ell=(x,x,x)$ with $x\in S=\{0,\pm1,\pm2\}$,
$$
 B_\ell=e^{\otimes3}+C_\ell,\qquad C_\ell\in(e^\perp)^{\otimes3},\qquad \|C_\ell\|_F<.88 .
$$
Remove the square-root weights and average over any one shared letter with law $p$. The uncorrected term is constant in the other two. For $x\ne0$ it vanishes since $\widehat p(2x)\widehat p(4x)=0$, and for zero it is $T$. Every correction has constant conditional mean by the six equations. The resulting constant is thus its unconditional mean $\sum_a d_a\omega^{xa}=1$. This proves the three separate orthogonalities. The energy computation in the checker gives the claimed bound after subtracting one. Each flattening with one index on one side and two on the other has operator norm one by orthogonal blocks.

For the remaining 338 choices the checker gives $\|B_\ell\|_F<1.3$ and **every** such flattening has operator norm below $.98$. It suffices to check the first index against the other two for all choices by permutation symmetry. The fourth power of the operator norm is at most $\operatorname{tr}((BB^*)^2)$ for the flattened matrix. We also have $\|B_\ell\|_F<1.3$ in the five preceding cases by the directly checked energy.

## Contraction in a vertex order

The graph has no bridge. The difference of the degree sums on the two sides of a component cut by one edge would give a multiple of three equal to one in absolute value. A cut vertex in a cubic graph would imply a bridge, so the graph is biconnected. Given adjacent first and last vertices, start with a cycle through their edge ordered along the complementary path. While vertices remain, some outside component joins two distinct ordered vertices. Insert the interior of a connecting path between its earlier and later endpoints in path order. Thus each intermediate vertex has neighbors both earlier and later.

Process vertices in this order on the tensor product of crossing edge spaces. Each intermediate step applies one of the flattenings or its transpose, tensored with identities up to permutations. The endpoint costs are Frobenius norms. Hence if there are $d$ vertices outside the five special cases, the absolute contraction is at most $1.3^2(.98)^{d-2}$ for $d\ge2$. This is below one for $d\ge30$.

Otherwise a largest connected component of special vertices has size tending to infinity uniformly. Deleting at most 29 vertices leaves at most $1+3\cdot29$ components. Choose adjacent first and last vertices within this component of size $n$. Expanding only this component, the only surviving choices are all constant or all centered, since an edge between the two choices gives zero. The first contribution has modulus at most one, the second at most $.88^n$, using the same order and the smaller endpoint norms. Therefore the uniform transform bound is $1+o(1)$.

The positive product in $F_0$ has nonnegative transform before the cutoff. The two translates from the cosine cost at most $.8(1+o(1))$ together. The cutoff changes the transform by exponentially little by the board ball estimate of B152. Thus $\widehat F_0\ge .2-o(1)$ everywhere.

## Arithmetic and scope

Run `python3 -B -W error checks/latent.py` from the campaign directory. The checker imports the cubic root intervals of B147. It uses outward rational rounding to $10^{-32}$ in elimination with pivots separated from zero. It evaluates the constant-label energies by cosine differences. For all other tensors it uses integer fixed point at $10^{20}$. Input coefficients and cosines are within two units. Sines are within 12 units by the square-root argument of B150 and the probability square roots within 20 since the smallest letter probability exceeds $.26$. Each entry sums 27 products with coefficient modulus below four. Including the final floor gives entry error below $10^{-14}$. Thus Frobenius error is below $10^{-12}$. The computed squared Frobenius norm is below $1.5$ and the fourth moment below $.90$. The latter bounds the approximate operator norm by $.90^{1/4}<.975$, leaving more than enough slack.

This refutes a near-unit pointwise floor derived from both global pools and a common nonnegative positive-definite core with these envelope and empirical constraints. The constructed core does **not** impose the actual remaining rows on ports 3,4,5. It supplies no independent code or capacity bound.
