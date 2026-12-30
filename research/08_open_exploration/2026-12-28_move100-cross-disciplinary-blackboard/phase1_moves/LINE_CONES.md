# Four overlapping waves and the failure at five

[Rival waves](RIVAL_WAVES.md) · [G236](../G236.md) · [G237](../G237.md) · [Rational replay](../checks/line_cones.py)

Let $M=I+A$ be the closed neighborhood matrix, $P=I+uA$,
$u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$ and J the all-ones matrix.
For a word law p put $E=p^t M^{\otimes n}p$, $B=-\log(E)/n$.
By merging conflicting atoms as in Rival waves the supremum of B
over lengths and laws is log capacity.

**Result.** A positive fraction of sites restricted to four continuous
third-harmonic factors each prevents B approaching log T. This holds
even after every frequency has appeared. At five the same kind of
nonnegative PSD replacement cannot improve T on any finite block.
Exactly separated supports still pay a penalty at five.

## Conditional replacement

A line is the law on one site given all other letters at an assignment
of positive probability. Unlike the scalar comparison in Rival waves
keep a matrix. If for every two lines v,w at site i we have
$v^tMw\ge v^t H_i w$, with $H_i$ PSD, entrywise nonnegative of
row sum $7z_i$, then
$$
 E\ge p^t(\bigotimes_i H_i)p\ge\prod_i z_i,
$$
taking P and $z_i=1/T$ on unrestricted sites. Indeed fix the exterior
letters of both words when replacing one site at a time. Both line
masses and all other matrix entries are nonnegative multipliers.
Finally retain the constant eigenvector. The law p never changes.

## Explicit second harmonic test

If on m sites every line has $|\widehat v(2)|\le1/2000$ (expectation
of the character), then $e^B\le T^{1-m/n}(3.15)^{m/n}$. At the
Ocean checkpoint this requires $m<0.35n$. Two or fewer factors with
frequencies in $0,\pm3$ touching a site give exact zeros there since
the two-fold sum misses $\pm2$. Grid nonnegativity suffices.

For exact zeros take $H=.725P+.099J$. The three real linear equations
force vertices of the line polytope to have at most three positive
entries. At least three are required since seven is odd. In doubled
coordinates the three points surround zero iff the cyclic gaps are
at most three, hence 1,3,3 or 2,2,3. Take a center and offsets
$\pm j$ with j=3 or 2. Unnormalized weights are $-\cos(2\pi j/7)$
at the center and 1/2 on both sides. Undo doubling. The checker
verifies $v^t(M-H)w>.0008$ on all 196 ordered vertex pairs by
rational intervals. Extend by bilinearity. Consecutive triples
0,1,2 and 4,5,6 have a single cross edge and give $v^tMw<.168$,
refuting a scalar floor of $1/T$.

For approximate zeros mix each line with a distribution whose
second coefficient is on the opposite ray at radius $\cos(\pi/7)$,
available in the inscribed disk. Reaching zero costs at most
$1/(2000\cos(\pi/7))$ in total variation. Entries of $M-H$ range
from $-.099$ to $1-.725u-.099$. Thus the total change is at most
$2(1-.725u)/(2000\cos(\pi/7))<.0008$. Apply replacement with
$z=.725/T+.099$.

## Four waves, even with all frequencies

Let $V_d$ consist of sampled nonnegative real trigonometric polynomials
of degree at most d on the **whole circle**, evaluated at angles
$6\pi j/7$ for letters j and normalized to sum one. This includes
products of d nonnegative shifted sinusoids and mixtures. The other
letters may choose phases arbitrarily on each line. For $d<7$ the
mean on the circle equals the sample mean 1/7, hence bounds every
Fourier coefficient in magnitude. These families are compact.

Every member of $V_4$ has at least three positive entries. Every
zero has multiplicity at least two, and multiplying by the fourth
power of the circle variable gives an ordinary polynomial of degree
at most eight. If $v,w\in V_4$ and $v^tAw=0$, their supports S,U
have no cross adjacency. U avoids $(S+1)\cup(S-1)$, of size at
least $|S|+1$ for proper nonempty S. Equality is necessary and both
sizes are three. Thus S overlaps its shift by two in two places,
making it a run of three in step two, with $U=S$. Four common
double zeros determine the polynomial up to scale. Hence $v=w$
and $v^tw\ge1/3$.

Choose $1/T<c<1/3$. For some fixed $0<e<1$ the replacement
$H=(1-e)P+ecJ$ works. Indeed the difference in the comparison is
$(1-u)v^tAw+e(v^tPw-c)$. On the compact set $v^tPw\le c$ the
first term has strictly positive minimum if the set is nonempty.
Thus $z=(1-e)/T+ec>1/T$ gives
$B\le\log T-(m/n)\log(Tz)$ for m sites with lines in $V_4$.

## What changes at five

Every uniform two-point law belongs to $V_5$. Multiply
$1-\cos(t-t_j)$ over the five missing angles. The two remaining
values agree by reflection. At six the same recipe gives point
masses, so nonnegative **sums** of products can represent any law.
Frequency generation alone does not imply universality of a single
product.

On a block of length l suppose H is nonnegative PSD with constant
row sum and $v^t H w\le v^t M^{\otimes l}w$ for all products of
these pair laws. For any nonconfusable x,y choose at a separating
site the pairs extending their letters one step away from each
other along the shorter arc's directions outward. At distance two
or three all four cross distances are at least two. Elsewhere take
any pairs containing the required letters. Then $H_{xy}=0$. At x
take the two products uniform on factors $\{x_i,x_i+2\}$ and
$\{x_i,x_i-2\}$ respectively. Their sole confusable cross pair is
$(x,x)$, giving $H_{xx}\le1$.

Let $Q_{ij}=1+2u\cos(6\pi(i-j)/7)$. This is PSD with row sum
seven, diagonal $7/T$ and zero on neighbors. So
$\langle H,Q^{\otimes l}\rangle\le7^l(7/T)^l$.
Since $Q^{\otimes l}-J_{7^l}$ is PSD, the sum of H is at most
the same quantity. Thus the row sum divided by $7^l$ cannot exceed
$T^{-l}$. This excludes all such finite block replacements.

### Exact separation still pays

If a separated support has m sites with at least two letters on
every occupied line, as forced by $V_5$, delete one such site.
Two distinct confusable projected words would have disjoint mutually
separated fibers each of size at least two. Their union cannot be
independent in the seven-cycle. Thus projection preserves separation.
Remaining line size lower bounds persist by projecting a witnessing
pair on each line. Each deletion costs at most a factor three, giving
$$
 |C|\le3^m\alpha(C_7^{\boxtimes(n-m)})\le3^m T^{n-m}.
$$
This does not transfer by merging conflicting atoms, since merging
may destroy every line condition. The open issue is a rate loss for
B at five before merging. It would need to use common origins of
the conditional lines or other information beyond cross comparison.
Even such a loss would require a new transfer to unrestricted laws.

The pentagon diagonal has singleton lines. Two highest-frequency
factors there already span every mode and the analog of $V_4$
contains point masses. The seven-letter argument does not apply.
No complement trade (W32.3) or theta equality on G27 is used.
