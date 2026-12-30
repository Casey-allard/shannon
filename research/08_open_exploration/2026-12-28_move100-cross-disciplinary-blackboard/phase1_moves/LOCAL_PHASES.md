# Lifting common phase choices through linear projections

[Phase trace](PHASE_TRACE.md) uses the denominator of the full
inverse. B51 and [Wave rounding](WAVE_ROUNDING.md) permit local
subset laws without a shared integral realization. Here the same
one-dimensional histograms must be used on every intersecting
frequency subspace. No seed, product assumption or prime condition
on M is needed for the main test.

## An exact test at dimension $\log_7 M+O(1)$

Suppose a candidate difference table D on $\mathbb F_7^n$ has
$D(0)=M$, $\sum D=M^2$, and vanishes at every nonzero ternary
difference. Fix one representative v per projective direction.
For each v choose a nonnegative integer histogram $h_v$ of mass M
whose cyclic autocorrelation is the pushforward of D under
$x\mapsto v\cdot x$. The choices on multiples of v are obtained
by rescaling the labels. Define $A(tv)=\sum_j h_v(j)\zeta^{tj}$
and $A(0)=M$. Its real inverse f has total M and
$f*f^-=D$ by Fourier inversion, hence $\sum f^2=M$.

Set
$$
 d=\min\{n,1+\lfloor\log_7(6M+1)\rfloor\}.
$$
**D is realizable by a separated set if and only if one such
common choice gives nonnegative integer projections on all
d-dimensional frequency subspaces.** For d less than n the strict
inequality $M<(7^d-1)/6$ matters.

For a subspace W of dimension d, its projection g is a function
on the linear functionals y on W. Compute it from just those lines.
$$
 7^{d-1}g(y)=\sum_{v\text{ representing a line in }W} h_v(y(v))
       -\frac{7^{d-1}-1}{6} M .
$$
Indeed all directions of W count a word mapping to y, and exactly
the directions of one hyperplane count any other word. This also
works by linearity for f. Thus the tests are integer congruences
and inequalities on histogram entries. With one histogram missing,
the formula determines each of its entries modulo $7^{d-1}$.
If $M<7^{d-1}$ there is at most one completion.

**Proof of lifting.** In any projection g of dimension $d+1$,
every affine line has a nonnegative integer sum, by projecting
along that line. In any affine plane through x, add the eight line
sums through x and subtract the plane total. The latter is integral
by parallel lines, so $7g(x)$ is integral. Now add *all*
$L=(7^{d+1}-1)/6$ line sums through x. Their sum is
$$
 M+(L-1)g(x).
$$
A negative value of g at x would be at most $-1/7$, requiring
$M\ge(L-1)/7=(7^d-1)/6$. Therefore g is nonnegative everywhere.
At a fractional value each of these lines now has sum at least
$\lceil g(x)\rceil$. Hence
$M\ge g(x)+L(\lceil g(x)\rceil-g(x))\ge g(x)+L/7$,
again impossible. Increase the dimension and repeat. Thus f is
nonnegative integral. Its two moments force Booleanity, and D
gives separation. The converse uses actual projection counts.

At the Lovász exponent this requires $d/n\to 0.616298696\ldots$.
The number of subspaces is the Gaussian binomial
$\prod_{i=0}^{d-1}(7^{n-i}-1)/(7^{d-i}-1)$.
There is no computational efficiency claim. The new unrestricted
implication is that an obstruction to gluing at this dimension
suffices. A proof for only some D, or incompatibility of choices
made independently, cannot bound capacity.

## How the allowed choices branch

Here assume $7\nmid M$ and center as in Phase trace. Put
$\pi=\zeta-1$. At stage s start with the Fourier transform B of a
signed integer function of total M. Keep amplitudes agreeing with B
modulo $\pi^s$. Start at $s=1$ with $B=M$. Seek a polynomial over
$\mathbb F_7$ of degree at most s with each exponent at most six,
zero constant term, all degrees congruent to s modulo six. At every
representative v it must take a value from the retained list
$$
 (A(v)-B(v))/\pi^s\bmod\pi.
$$
Choose one polynomial, discard all mismatches and lift B one digit.
All feasible branches are allowed.

To prove necessity, if A has integral inverse then every mixed
forward difference of order r of $A-B$ is divisible by $\pi^r$,
by expanding characters. After division by $\pi^s$, Newton
interpolation on the seven residues in each variable leaves only
degree at most s modulo $\pi$. The binomial denominators up to
six are units. Galois covariance gives the scaling $t^s$ because
$(\zeta^t-1)/\pi\equiv t\bmod\pi$. Uniqueness of reduced
polynomials gives the stated degrees.

For sufficiency at one digit, lift each monomial $c v^a$ by adding
to B the term
$$
 b\,7^j\prod_i(\zeta^{v_i}-1)^{a_i},\qquad j=(s-|a|)/6,
 \quad b(7/\pi^6)^j\equiv c\bmod\pi.
$$
It has signed integral inverse and zero mass. The unit used here
is justified in Phase trace. Iterate until precision $6n$, when the
difference is divisible by $7^n$. Inversion and Galois covariance
give a rational algebraic integer at each word, hence integrality.
The same reasoning on each W needs precision $6d$ plus the
nonnegativity test there.

Branching occurs only at odd s. Indeed two different retained
amplitudes on a line with difference $\pi^s u$ for a unit at
$\pi$ have equal squared norm. Divide that difference of norms by
$\pi^s$ and reduce to obtain $M(1+(-1)^s)u=0$ in the residue field.
Centering fixes the first digit. The first possible branch is
therefore cubic, followed by quintic, then degree seven and higher.

For example, on a plane, agreement on four distinct directions
forces an entire cubic and six force a quintic, by the root bound
on the projective line. In dimension n a nonzero homogeneous sextic
can vanish on many directions. [Prime lines](PRIME_LINES.md)
uses exact evaluation rank instead. This is related to
[projective Reed–Muller evaluation](https://www.math.iitb.ac.in/~srg/preprints/AMC-GhorpadeLudhani.pdf)
and uses only elementary interpolation.

## How many choices can actually coexist?

Take any nonempty family of distinct M-element sets, with at most
$b_v$ possible histograms on each line v. This includes a whole
family realizing a fixed pair table. Write $H$ for the uniform
average of $\log b_v$ over projective directions. Then
$$
 \log |\mathcal F|\le\frac{64}{7}(n+1/6) M H .
$$
This uses an adaptive recovery argument. It bounds the number of
solutions, not the cardinality of an individual solution.

Choose a uniform member of the family. With m remaining unknown
words, use a fresh uniform random linear map L with r rows, where
$q=7^r$ is the least power at least $8m/7$. Use a fresh uniformly
random basis of linear forms $t_1,\ldots,t_n$ independently of L.
Query the original line histograms for every direction in the span
of the rows of L and each $t_i$, sharing the row span across all i.
Subtract previously recovered words. Fourier inversion in these
spaces gives all joint counts of $(Lx,t_i x)$, even if the forms
are dependent. For each singleton bin of L these determine the word.
Repeat on the remaining words.

A word survives only if another word collides, with probability at
most $(m-1)/q$. At every stage at most $(n+1/6)q$ directions are
queried. Conditional on the past and the remaining set, this fresh
query design is invariant under the invertible linear group. Thus
the expected sum of the log list sizes charged is at most
$(n+1/6)q H$. Since $8/7\le q/m<8$,
$$
 q\le (64/7)m(1-m/q).
$$
The right side is at most $64/7$ times the expected number removed.
Summing gives the claim by the entropy chain rule. More explicitly,
condition on the independent public random coins, making each query
determined by past answers. Each answer costs at most its log list
size. Truncate after j stages and bound remaining entropy by the
failure probability times $\log|\mathcal F|$, as success is known
from the transcript. The failure probability is at most
$M(7/8)^j$. Let j grow. This does not require a fixed set of
directions separating every member.

For a complementary nonadaptive approach the sparse Fourier
[restricted isometry literature](https://arxiv.org/abs/1507.01768)
controls recovery from sampled complex amplitudes. Here a query
reports a discrete line choice and its price can be zero. The
elementary proof above does not require a restricted isometry
hypothesis. Unobserved phases in an arbitrary fake assignment
cannot be certified by the recovery procedure.

[Independent review](../G260.md) · [Finite controls](../checks/local_phases.py)

## Why the logarithmic scale can be necessary

For every $r\ge1$ take a separated linear subspace H of dimension
$r+1$, for example by encoding each symbol t as $(t,2t)$.
Let $A\subset H$ have size $3\cdot7^r$. The genuine code
$H\setminus A$ and the **nonintegral** density
$$
 f=1_A+\tfrac17 1_H
$$
have the same mass $M=4\cdot7^r$ and the same full pair table.
On H both pair counts are $D_A+7^r$, and off H both vanish.
In particular Parseval and separation hold for the candidate
spectrum. Each rank-r linear projection is a nonnegative integer
histogram of f. Nonempty fibers on H have size divisible by seven
by rank-nullity. But a rank-$(r+1)$ map injective on H detects
the bad assignment.

Thus the sufficient dimension above is within one of the necessary
dimension for this sequence of masses. The example concerns recovery
of a **given phase assignment**. The table itself is realizable.
It also clarifies the distinction between linear projections and the
proper coordinate marginals in Phase trace. Appending any actual code
as a product preserves the failure at rank r since the projection
of a product is a convolution of projected factors. This can give
examples at rates approaching capacity by using much longer tails,
but then r is no longer close to the log of the total mass.
