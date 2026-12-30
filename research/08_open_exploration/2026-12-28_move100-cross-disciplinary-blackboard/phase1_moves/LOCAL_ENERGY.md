# A local criterion for the physical theta rate

[Partner counts](PATH_PARTNERS.md) and even total weight at one
center can survive far below the target. Keep the **ratio** from
[Small masks](SMALL_MASK.md), now directly on the physical channel.
Unlike fixed endpoint activity in [Move 96](../../2026-12-27_move96-tilted-activity/README.md),
test each site against the constant component, including pairs
whose sole separator is there. There is no hypothesis on list size.

Let V be the unit-diagonal heptagon Gram with neighbor value
$u=1/(2\cos(\pi/7))$ and zeros elsewhere, $T=7/(1+2u)$.
Write $B=J/T$ and $W=V-B$. Both B and W are PSD by cycle
diagonalization. For any nonempty list of length-n words,
partition its occurrences into L separated classes. Equal words
must be in different classes. Take nonnegative occurrence weights
a, not all zero. Let E be the sum over ordered pairs of weight
products times the product of the n entries of V. Let $r_i$ be
the same sum replacing just factor i by B, divided by E.
These ratios lie in $[0,1]$ by PSD order.

**Criterion.** Physical theta equality holds iff there exist
lists along growing n with $\log L=o(n)$ and
$\sum_i(1-r_i)=o(n)$. In the forward direction unit weights
and $\min_i r_i\to1$ suffice. In reverse one can even replace
$\log L$ by
$$
 b=\log\left(\frac{(\sum_l\|a_l\|_2)^2}{E}\right),
$$
where $a_l$ is the vector of weights of class l. Indeed
$0\le b\le\log L$ since within each class the tensor vectors
are orthonormal and all cross inner products are nonnegative.
This permits exponentially many classes if their vector sums
align sufficiently well.

## A finite bound

Put $p_i=1-r_i$ and $f(p)=h_2(p)+p\log(T-1)$ using binary
entropy in nats. For the largest class size A,
$$
 \log A\ge n\log T-b-\sum_i f(p_i).
$$
In particular this is a lower certificate using the energy ratios
and b alone. Expand V as B plus W on each site, normalizing each
term by E. The result is a probability law q on subsets S of
W sites by PSD. Its inclusion probabilities are precisely $p_i$.
The diagonal of W is $1-1/T$, so its absolute entries are
at most that. Cauchy on each class gives
$(\sum a)^2\le A(\sum_l\|a_l\|_2)^2$. Thus
$$
 q(S)\le A e^b T^{-n}(T-1)^{|S|}.
$$
Take the q-average of log on its support and use
$H(q)\le\sum_i h_2(p_i)$. This proves the finite bound and
the reverse implication by concavity. The full entropy H(q)
can replace its upper estimate in the bound.

## Necessity and a quantitative converse

For a separated code of size M and deficit
$d=n\log T-\log M$, define F(I) as the unweighted energy
with B on I, V elsewhere, divided by M. It decreases from
one to $e^{-d}$. Minimize $\log F(I)+\lambda|I|$ for
$\lambda>0$. Thus $|I|\le d/\lambda$ and
$F(I+i)/F(I)\ge e^{-\lambda}$ for each remaining site.
Erase I, keeping occurrences, and color by the erased word.
Within a color all separations survive. There are at most
$7^{|I|}$ colors. The ratios on this list are exactly the
increment ratios since B is constant on the erased sites.
For $d=o(n)$ take $\lambda=\sqrt{(d+1)/n}$.

For example define
$$
 c=\inf\frac{b+\sum_i(1-r_i)}{n}
$$
over all nonempty weighted lists with such a partition and
all positive lengths. If $c>0$, necessarily $c\le1$ by a
singleton. Taking $\lambda=c/2$ in the preceding construction
gives for **every** physical code
$$
 \frac dn\ge\frac{c^2}{4\log7+2c}.
$$
Indeed $c(n-|I|)\le |I|\log7+n c/2$, also valid for an
empty remainder. Conversely $c=0$ implies equality by the
finite bound, using tensor repetition of each trial if needed
(b and the sum of defects add). This puts the outstanding
strictness question on one uniform inequality over real codes.

A count of all unweighted collisions cannot replace the coloring
in this necessity argument. A cross term with j adjacent sites
is discounted by $u^j$. [The path example](PATH_PARTNERS.md)
gives exponentially many collisions between two colors. The
initial audit missed this direction of the inequality.

## Independent checks and limitations

For unit weights let R count strict adjacent sites in a pair.
Under the normalized V pair law let its mean be m. Write U for
the sum of $u^R$ over ordered pairs separated at exactly one
site. Direct counting gives
$$
 T\sum_i r_i=n+(1/u-1)m+U/E .
$$
The terms count equal positions, adjacent positions and newly
admitted pairs respectively. Both mechanisms can matter.
The criterion applies also to the pentagon with its own T,u,
including nonlinear switched codes. For a theta-tight code
monotonicity makes every increment ratio one. For a general
nonnegative unit-diagonal Gram with the same support and PSD
constant domination, the argument gives the same criterion at
its certified value, replacing 7 by the alphabet size. It assumes
no equality for W32.3 or the Haemers control. It gives no
numerical improvement without bounding c or producing a
sequence with vanishing cost.

## Sharpness and the price of a partition

In fact, writing $A_n$ for the independence number,
$$
 n\log T-\log A_n=\min_{\text{weighted partitioned lists}}
 \left(b+\sum_i f(p_i)\right).
$$
The finite bound gives one direction. Take every translate of
a maximum code as a separate class with unit weights. The aggregate
multiplicity is constant, hence every $r_i=1$ by equal row sums.
The energy is $(7^n A_n)^2/T^n$ while the squared sum of class
norms is $7^{2n}A_n$. This attains the formula. Any code of
size M similarly gives $b=n\log T-\log M$. In particular a proof
claiming a uniform lower bound on activation alone fails even
for translates of a singleton. The formula cannot give a better
lower bound than its largest input class.

The linear-cost infimum c therefore satisfies, with
$g=\log(T/\Theta)$,
$$
 c\le g\le c+h_2(c)+c\log(T-1)
$$
for $c\le1/2$, by concavity and monotonicity on that interval.
For the physical graph $c\le\log(T/3)<1/2$. The sharper lower
bound $c\le g$ supersedes the erasure estimate above. The erasure
proof still matters because it gives few classes and unit weights
with all ratios simultaneously good, a property not obtained
by averaging every translation.

### Why the path construction fails this test

For lists supported on the six-letter path, each class has size
at most $3^n$ by covering with three disjoint consecutive pairs
at each site. So the cost per site is at least $\log(T/3)$,
including for the two classes left after deleting the tags and
any weighting. A representation of the whole target using only
this support cannot work even with exponentially many classes.
