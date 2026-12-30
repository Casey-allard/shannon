# Which codes can improve the Fourier transfer by filling unused space?

[Priority](PRIORITY.md) gives a lower guarantee, never an upper bound
on a particular realization. We test whether that **guarantee** can
already break the line by starting from a better separated seed.
Unlike B18 we assume nothing about its peaks. Unlike the box argument
in [G246](../G246.md), we lower-bound the actual neighborhood, even
when it occupies only part of the available box.

Let $m=|C|>0$, $V=C+\{-1,0,1\}^n$, $v=|V|/7^n$, $b=\log(7/3)$
and $a_T=b/\log T=0.7065161\ldots$. Powering this seed gives bias
exponent $s=-\log v/(2n)$ and guaranteed log rate $\log(m/v)/n$.
It beats the theta transfer line at that s exactly when
$$|V|<3^n m^{a_T}.$$
This follows by substitution, and both sides multiply under products.
At the midpoint one can also accept stronger bias, so the direct test
is $|V|\le21^{n/2}$ and $7^n m/|V|\ge (7T/3)^{n/2}$.

## A bound for every separated code

Slice on an arbitrary coordinate. For each letter i let $C_i$ be
the suffix set and $m_i$ its size. Merge it with the larger of its
two neighboring slices, breaking ties arbitrarily. The merged set
$D_i$ is separated with size $d_i=m_i+\max(m_{i-1},m_{i+1})$,
since neighboring letters cannot separate words or share a suffix.
The ith row of V contains the entire suffix neighborhood of $D_i$.
Iterate on these actual unions, choosing coordinates adaptively.

Take $a=359/500=.718$, $r=7(2/7)^a/3<1$. Call a split full if
all seven letters occur. If B is the largest number of full splits
on any nonempty path, then
$$
 |V|\ge3^n m^a r^B,\qquad m\le3^n(7/6)^B.                 \tag{1}
$$
In fact $\sum_i d_i^a\ge3m^a$ at a nonfull split and at least
$3rm^a$ at any split. Normalize the counts to sum one and fix
their order. Each maximum is now linear, so the sum is concave.
The ordered simplex is the convex hull of uniform distributions
on initial segments (weights $j(p_j-p_{j+1})$ in descending order,
$p_8=0$). At a proper support of size k the test reduces to
$c_1+c_2 2^a\ge3 k^a$ where $c_j$ counts rows with merged indicator
size j. The [checker](../checks/seed_volume.py) proves all 126
inequalities by integer powers, including ties. At full uniformity
the value is exactly $3r$. Summing the child bounds proves the first
claim. For the second, pair the six remaining letters consecutively
after an omission. Each pair total is bounded by a child size. At
a full split the largest child has size at least $2m/7$ by averaging.
Induction gives the result.

Thus **every coordinate omitting at least one letter**, with a
different omission allowed at each site, rules out a seed gain on the
whole curve. More generally this holds for adaptive omission in the
merged tree. The exponent .718 even exceeds $b/\log(3.2588588840205)$.
For a strict gain one must have
$B>(a-a_T)\log m/\log(1/r)$. The factor r cannot simply be dropped
from this scalar argument, as the full uniform vector shows. Independently,
using $a_0=b/\log(7/2)$ makes the full split pass with equality
and all proper tests only easier after normalization, giving
$|V|\ge3^n m^{a_0}$ without restrictions.

Adaptive omission on individual prefix branches does not suffice.
For the separated triples $(0,x,2x)$ for $0\le x<6$ together with
$(1,6,5)$, each ordinary prefix has an omission, but the first
merge recovers the entire diagonal $(x,2x)$ with both axes full.

## The concrete midpoint proposals

The same recursion with exact integer sizes gives lower envelopes
$f_n(m)$ by minimizing $\sum_i f_{n-1}(d_i)$ over all count vectors
of sum m, discarding impossible children. Start with
$f_1=(0,3,5,7)$. The checker bounds every direct seed through length
four, using monotonicity under taking subsets beyond the table.
In particular $f_3(7)=105>\sqrt{21^3}$ and $f_4(12)=489>441$.
Even six and eleven words respectively exceed those volume budgets.
For smaller sizes the rate and volume requirements cannot both hold.
These are lower envelopes, not assertions of attainable minima.

## Consequence for the unrestricted attack

The scalar recursion alone loses precisely at the full alphabet.
It cannot prove a midpoint ceiling for all flat codes. Indeed the
[tracial pair row](TRACIAL.md#a-probability-row-and-an-exact-triangle)
already passes the midpoint **and every bias cap on the transfer line**
in the pair relaxation. For $q=T^n$, take the difference probability
$R=q^{-1}\delta_0+(1-q^{-1})p$ from that row. It has zero mass
on nonzero hard displacements, and for nonconstant frequencies
$0\le\widehat R(k)\le2/q$ by the displayed transform of G there.
Thus the apparent normalized amplitude is at most $\sqrt{2/q}$,
even smaller than $e^{-bn/2}$ eventually. The row is a relaxation,
not a code. The global question requires joint phases or another
condition beyond these squared amplitudes. In particular no upper
ceiling follows by excluding the seeds tested here.
