# A finite transport bound from polynomial dimension

The [face argument](FACES.md) has a second use. The earlier [torus Hilbert calculation](../../01_spectral_and_upper_atlas/c7_new_math/cycle20/sift/cycle20_sift.md) concerned the ambient alphabet. Here polynomial dimension measures **only the permitted moves at one label**, and we interpolate different points on different faces. B62 excludes a cheap cover of legal arrays. No such cover is needed.

## Statement

Use nats. Take a uniform label $X$ among $\ell$ independent words of length $n$, arbitrary conditional binary masks $M$, output $Z=X+M$ with law $\mu$, and [coupling excess](TRANSPORT.md) $D$. For any common block $J$ of $k$ coordinates write $V=(X,M_{J^c})$, $h=H(M_J\mid V)$. Choose any lists $L_v$ supporting the conditional interior laws. Outside masks need not be fixed.

Over the binary field let $R_d(L)$ be the dimension of restrictions to $L$ of multilinear polynomials of degree at most $d$, with $R_{-1}=0$. Put
$$
 P_L(t)=\sum_{d=0}^k(R_d(L)-R_{d-1}(L))t^d.
$$
For $0<s\le1$ define $K_s(z,w)$ to be $s^{d_H(z_J,w_J)}$ on closed confusable pairs and zero otherwise. Let $m(s)$ be the minimum of its quadratic form on probability laws over the allowed output alphabet, which may be enlarged. Then for every real $p\ge1$,
$$
 \boxed{h\le p\big(-\log(\ell m(s))+D\big)+\mathbb E\log P_{L_V}(s^p).}
$$
In particular this relates the mask problem to the [Move 96 energy](../2026-12-27_move96-tilted-activity/README.md) when all coordinates are selected.

## Weighted deletion

Fix any nonempty list $L$ in a binary cube and $0<t<1$. For a face $F$ fixing $j$ bits and a center in the free bits write $d(z)$ for $j$ plus distance from that center on the free bits. There is a subset $S$ of at least three quarters of the list such that simultaneously for every face and center,
$$
 \sum_{z\in S\cap F}t^{d(z)}\le\lambda|L\cap F|,
 \qquad \lambda=4P_L(t)/|L|.
$$
Start with the entire list. Whenever the bound fails, delete the remaining part of that face and charge the deleted points their individual weights for this center. For each $d$, the points charged at distances at most $d$ across all batches are interpolated by degree at most $d$. Indeed use [ball interpolation](FACES.md#removing-small-pieces-of-faces) on each batch times its face indicator, which vanishes on later batches. The triangular evaluation matrix stays invertible over the binary field. Thus at most $R_d(L)$ points were charged at distance at most $d$. Summation by parts bounds the total weight charged by $P_L(t)$. Every batch costs more than $\lambda$ times its deleted size. This proves the lemma, also trivial at $t=1$.

Restriction to a smaller list cannot increase $P_L(t)$ by the same summation by parts. For Cartesian products these polynomials multiply. Choose a basis of functions on each factor adapted to the degree filtration, adding $R_d-R_{d-1}$ vectors at level $d$. Products of basis functions of total level at most $d$ span exactly the degree-$d$ space since each monomial factors and the product basis is independent.

## A bound for every physical coupling

For a self-coupling $Q$ of $\mu$ on closed confusable pairs put $I(Q)$ for mutual information and $d(Q)$ for expected interior Hamming distance. Let $I_*=\min I(Q)=\log\ell-D$. Independent review suggested comparing a single joint type directly to the total count of confusable pairs. This gives
$$
 h\le\mathbb E\log P_{L_V}(t)+d(Q)\log(1/t)+I(Q)-I_* .
$$

First take rational $Q$. On $N$ copies use the exact type class of its marginal for multiples of a common denominator. Each output determines $V$ and its interior mask. Each realized $V$-sequence has the same number $m=\exp(Nh+o(N))$ of possible interior sequences by the multinomial formula. Apply weighted deletion separately on each such fiber. Each list is contained in its product of conditional lists. Their multiplicativity and the prescribed type give the common bound
$$
 \lambda=4\exp(N\mathbb E\log P_{L_V}(t))/m .
$$

For a fixed second output and fixed first $V$-sequence with confusable exterior, the admissible first masks form a face, possibly empty. Interior distance is exactly that used in the lemma by the consecutive-letter rule in FACES. Thus the surviving weighted pair sum is at most $\lambda$ times the original unweighted count of confusable pairs. That count is at most $\exp(N(2H(\mu)-I_*)+o(N))$ by enumerating polynomially many joint types. Within the joint type $Q$, each marginal is uniform on the original class by permutation symmetry. Hence at least half the pairs survive both deletions. They contribute at least
$$
 \tfrac12\exp(N(2H(\mu)-I(Q))+o(N))\,t^{Nd(Q)}.
$$
Comparison proves the claim. Arbitrary $Q$ may be approximated by rational ones on the same support with equal marginals and uniform labels. These are rational linear constraints, so rational points are dense by elimination. On passage to the limit the liminf of the minima $I_*$ is at least the target minimum by compactness and continuity. This is the required direction.

## From couplings to minimum energy

Write $\tau=-\log s$ and minimize $I(Q)+\tau d(Q)$ over the same couplings. On positive marginal support there is a feasible coupling positive at every allowed pair, by perturbing the diagonal in both directions. As in [M99.21](TRANSPORT.md#a-precise-geometric-target), strict entropy concavity gives a unique optimizer, positive on allowed pairs. The row and column potential equations and symmetry give $Q_{zw}=a_z K_s(z,w)a_w$ with positive weights on this support. Therefore
$$
 I(Q)+\tau d(Q)=2\sum_z\mu_z\log(a_z/\mu_z)
 \le 2\log\sum_z a_z\le-\log m(s)
$$
by Jensen and $1=a^\top K_s a\ge m(s)(\sum a_z)^2$. Use this $Q$ in the preceding bound with $t=s^p$. Since $I(Q)\ge I_*$, the sum $p\tau d(Q)+I(Q)-I_*$ is at most $p(-\log m(s)-I_*)$. This proves the theorem without any product assumption on the minimum energy.

## Consequences

* At $s=1/2$ the edge expansion in [FACES](FACES.md#comparing-physical-neighborhoods) gives $m(s)\ge(2/7)^k/A_{n-k}$. With $P_L(t)\le(1+t)^k$, minimization over $p\ge1$ gives the **error-free** entropy bound $h/(k\log2)\le g(\eta+D/(k\log2))$ in the notation of FACES. For arguments up to $1/3$ use $2^{-p}=z/(1-z)$ at argument $z$, with a limit at zero. Beyond this use $p=1$ and the trivial cap. The separate proof in FACES also controls the mass of rare conditional atoms.
* At $s=u=1/(2\cos(\pi/7))$, $T=\vartheta(C_7)$, for $k=n$ one has $m(u)\ge T^{-n}$ by the physical Gram kernel. For a smaller block and **fixed** exterior at each label one may instead use $B=T^k\vartheta(Y)$ for exterior support $Y$, since the exterior Gram entries are at most one on confusable pairs and zero otherwise. The same comparison works with the support of actual exterior outputs when these vary. Put $z=(\log(B/\ell)+D)/k$. If $d=z/(-\log u)\le u/(1+u)$, minimizing $pz+\log(1+u^p)$ gives $h/k\le h_2(d)$ in nats. For $k=n$ take $B=T^n$. At $\ell\ge3.25884^n$ and $D=o(n)$ the asymptotic ceiling is below **0.197 bits per axis**.
* If $L_v$ is an affine binary space of dimension $m_v$, then $P_{L_v}(t)=(1+t)^{m_v}$. Affine parametrization and its affine inverse on the image preserve degree in characteristic two. For a uniform mask in each affine list with $k=n$ take $p=1$ to obtain
$$
 D\ge\mathbb E m_V\log\frac{2}{1+u}-\log(T^n/\ell).
$$
For nonuniform laws subtract the mean entropy deficit inside the affine spaces. Directions, dimensions and offsets may vary arbitrarily across labels. At root $3.25884$ a mean dimension at least $0.072n$ forces $D$ linear in $n$, hence exponential mean conflicts. This includes arbitrary label-dependent subcubes in [G08](G08.md) and subsets of those spaces with sublinear entropy loss.
* For uniform lists the obstruction at $p=1$ depends on $\log(|L|/P_L(u))$. The list size alone does not determine this quantity. In the four-bit cube an affine plane gives $1+2t+t^2$ while zero and three distinct basis vectors give $1+3t$.

These are restrictions on potential witnesses. Low positive dimension is open at the actual rate. The pentagon version holds with its own endpoint, forcing zero conditional entropy at zero deficit and $D=0$, including on the nonlinear keyed control. This binary interpolation argument has no complement or Haemers implication. See [finite checks](checks/faces.py).
