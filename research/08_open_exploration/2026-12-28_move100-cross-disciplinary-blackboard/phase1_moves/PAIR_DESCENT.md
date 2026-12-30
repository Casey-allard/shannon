# When pair counts force a Cartesian product

[Phase trace](PHASE_TRACE.md) tests a phase assignment. Here the
**full ordered difference counts alone** can force a split. The
[earlier homometric pair](../../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE2_MIXED_CUBIC.md#an-exact-homometric-pair)
shows that they need not determine the factors individually.

## Projected divisibility

Let $D_S(u)=|\{(s,t)\in S^2:s-t=u\}|$ for a nonempty set in
a power of $\mathbb F_7$. For any linear map L let
$g(y)=|S\cap L^{-1}(y)|$. Then $D_g=g*g^-$ with $g^-(y)=g(-y)$
satisfies $D_g(y)=\sum_{Lu=y}D_S(u)$.

Suppose every prime factor of m is congruent to $3,5,6$ modulo
seven. Then
$$
 m^2\mid D_g(y)\text{ for every y}
 \quad\Longleftrightarrow\quad
 m\mid g(y)\text{ for every y}. \tag{1}
$$
For the nontrivial direction work in the group algebra over
$\mathbb F_p$ for $p\mid m$. Choose $j=3,3,1$ respectively, so
$p^j=-1\bmod7$. In this commutative algebra Frobenius permutes
group elements by multiplication by p. Thus $g^{p^j}=g^-$ and
$g^{p^{2j}}=g$. Since $gg^-=0$ we get $g=0$ modulo p. Divide g
by p and repeat. The proof works for signed integers too. It gives
the stronger identity
$$
 \min_y v_p(D_g(y))=2\min_y v_p(g(y))
$$
by dividing out the common power and using the same argument modulo p.

In particular when L deletes a coordinates of a separated code,
each nonempty fiber supplies a code on a sites. So the product of
all the indicated prime powers extracted by (1) is at most
$\alpha(C_7^{\boxtimes a})$. This necessary test uses only pair
counts and applies simultaneously to all projections.

## Descent even for candidate tables

On two blocks of arbitrary lengths suppose a set S of size $m l$
has difference counts $D_S(x,y)=P(x)Q(y)$, where P and Q are integer
tables with $P(0)=m,\sum P=m^2,Q(0)=l,\sum Q=l^2$. Suppose m
satisfies the prime condition. **Then $S=A\times B$, $D_A=P$ and
$D_B=Q$.** Either block can serve as the first. Thus a nonrealizable
factor cannot become realizable in such a product.

In fact we need only the following three tests for splitting,
writing $S_y=\{x:(x,y)\in S\}$ and $g(y)=|S_y|$.
$$
 m^2\mid D_g(y)\quad(\text{all }y),\qquad
 D_g(0)=m^2l,\qquad \sum_yD_S(0,y)=ml^2. \tag{2}
$$
The tensor hypothesis implies all three. By (1), $g/m$ is nonnegative
integral. Its sum and squared norm are both l, so $g=m1_B$ with
$|B|=l$. The last test sums $|S_y\cap S_z|$ over all ordered
$y,z\in B$. Each summand is at most m. Equality forces all these
sets to coincide. In the tensor case recover P and Q on the axes.
Conversely a product supplies the tensor table. Separation of a
nonempty product is equivalent to separation in both factors.

If only the first two tests hold, put $E=ml^2-\sum_yD_S(0,y)$.
By averaging, some $y\in B$ has
$$
 |S\mathbin{\triangle}(S_y\times B)|\le 2E/l .
$$
If S is separated, at least $l-2E/(ml)$ rows have intersection
strictly greater than $m/2$ with this chosen row. Their indices
are a separated code, since any two such rows share a word.
Together with $S_y$ this constructs a separated product of size
at least $ml(1-2E/(ml^2))$. This estimate retains exact divisibility.

## Both sides occur at arbitrary lengths

Every realization of a power of the difference table of the
[367 code](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json)
splits into realizations of its individual tables, even with an
arbitrary extra factor. Indeed 367 is prime and is 3 modulo seven.
Likewise for the two nine-word examples U and V of Phase trace.
All realizations of $D_U^{\otimes k}\otimes Q$ split into k
nine-word factors and a realization of Q. No phase list is assumed.

The arithmetic hypothesis cannot simply be deleted. Put
$R=\{1,2,4\}$ and $A=R\cup\{0\}$. The 16 points
$$
 S=(\mathbb F_7\times\{0\})\cup(\{0\}\times\mathbb F_7)
       \cup\{(r,r):r\in R\}
$$
have $D_S=D_A\otimes D_A$ but project onto all seven letters in
both directions. To verify, $R,-R$ partition the nonzero letters
and the six directed nonzero differences of R occur once each.
Hence $D_A$ is four at zero and two elsewhere. For both shifts
nonzero, the two axes contribute two cross pairs. The diagonal
against the horizontal axis adds one. The diagonal against the
vertical axis with origin removed contributes one when the shifts
differ, replaced by one internal diagonal pair when they agree.
For just one nonzero shift the parallel axis contributes seven
and the diagonal with the other axis contributes one. These are
exactly the required counts.

Apply $x\mapsto(x,2x)$ separately to each symbol. This is additive,
injective and has separated image, giving a physical four-site
counterexample. Appending the same arbitrary separated code to
both constructions preserves the failure across the original cut
and allows rates tending to capacity.

Total size can be restricted to powers of three at a loss below
a factor three, hence without limiting rate loss. This does not
force (2) on any proper block. An unrestricted converse would need
a reason that sufficiently large codes either admit repeated cheap
splits down to controlled lengths or pay a rate penalty elsewhere.

[Checks](../checks/gln_transfer.py) · [Review](../G259.md)

## Changing a construction without changing its spectrum

The counterexample connects back to [Seed volume](SEED_VOLUME.md).
Directly taking the union of the 16 ternary neighborhoods on four
sites gives **1008** for the lifted S and **1024** for the lifted
rectangle. These are homometric separated codes, so the switch
preserves every Fourier magnitude. Apply the switch independently
on k blocks. Relative to repeating the rectangle, the neighborhood
shrinks by $(63/64)^k$. The guarantee for the translated-copy rate
improves by the factor $(64/63)^{1/4}$ per coordinate. Both remain
below the threshold for beating the transfer curve since
$81\cdot16^{0.71}<1008$ and the required exponent is below 0.71.

Appending the same sequence of near-capacity tails of length n
and taking $k\to\infty$ with $k=o(n)$ preserves the limiting rate
and makes the volume ratio tend to zero. This gives no constant
improvement in rate for those long tails. Equality of full pair
data cannot recover the actual usable space even at rates tending
to capacity.
