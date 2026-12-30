# Exact capacity from the deepest hole of a packing

[Many orders](MANY_ORDERS.md) studies which prescribed projections
are covered. [Causal](CAUSAL.md) controls high masses. Here ask
for a lower guarantee for **every** target, allowing the damaged
positions to depend on the target. The cost is the number of
coordinate changes to the nearest occupied point. No counting
assumption on the size of the packing is required.

Let $r_n$ be the smallest Hamming covering radius of a union of
disjoint translates of $\{0,1\}^n$ in the discrete seven-torus.
Write $R=\Theta(C_7)$ and
$$
 f(a)=h_2(a)+a\log(5/2),\qquad
 0\le a\le5/7
$$
in nats. Then
$$
 \boxed{\quad r_*=\lim r_n/n=\inf r_n/n,\qquad
 R=\tfrac72\exp[-f(r_*)].\quad} \tag{1}
$$
Here distance counts coordinates changed, regardless of circular
distance. The same limit holds for the harder task where at each
position a target can specify **any two** allowed input letters.
Even a prescribed family of causal choices can be imposed as
detailed below.

Single-use output sets are $\{x,x+1\}$. Two product sets are
disjoint precisely when their starting words are separated.
For a fixed target y, the number of changes required for word x
is the number of sites with $x_i\notin\{y_i-1,y_i\}$. This
explains the link to two-letter lists.

## Volume converse

Radii are subadditive by Cartesian products. A single cube reaches
exactly
$$
 B_d(j)=\sum_{i=0}^j\binom di 2^{d-i}5^i
$$
targets within j changes. Thus $7^n\le A_n B_n(r_n)$ where
$A_n$ is the maximum packing size. For $a\le5/7$ the limiting
volume exponent at $j=\lfloor ad\rfloor$ is $\log2+f(a)$ by
binomial type bounds. In particular the volume converse gives
$r_*\ge f^{-1}(\log(7/(2R)))$. It cannot on its own prove
attainability by disjoint cubes.

## Making the volume threshold sufficient

Fix any $a$ strictly between this inverse and $5/7$. Take a
block of length d with B separated words and
$$
        \nu=B B_d(\lfloor ad\rfloor)/7^d>1. \tag{2}
$$
Such a d exists by the volume exponent and the capacity limit.
At each node of a depth-m tree use an independent uniform
translation of this same block code. Leaves are separated at
their first different block.

For one target, keep branches making at most $\lfloor ad\rfloor$
mistakes per block. The expected number of successful children
is $\nu$ and the number is at most B. This remains true for a
rule selecting two permitted letters from the **earlier candidate
letters**, even within the current block. For every prefix there
are exactly two hits and five misses at the next step, so the
number of successful block strings stays $B_d$. Each translated
child is uniform. Independence between siblings is unnecessary.

The survival probability has a positive lower bound independent
of m and the target. If $Z_l$ is the number of survivors through
level l, conditional on the past the child counts are independent
between nodes with conditional mean $\nu$ and variance at most
$B^2$. Hence $\mathbb E Z_l=\nu^l$ and
$$
 \frac{\mathbb E Z_m^2}{\nu^{2m}}\le
 1+\sum_{l=0}^{m-1}B^2\nu^{-l-2}
 \le1+\frac{B^2}{\nu(\nu-1)} .
$$
Cauchy gives survival probability at least the reciprocal p.

For a family of N targets use $\lceil(1+\log N)/p\rceil$
independent trees. The probability of any uncovered target is
at most $e^{-1}$. Append distinct tags over letters 0 and 2,
using b sites, to separate trees. Every hit costs at most
$m\lfloor ad\rfloor+b$ changes. The tag comes **last** so it
cannot steer an earlier causal choice. For arbitrary two-letter
lists $N=21^{md}$ and $b=O_d(\log(md))$. For every sufficiently
large total length n one can reserve $\lceil\sqrt n\rceil$
sites plus rounding to the block boundary and pad unused sites.
This proves (1) and the arbitrary-list claim by taking a down
to the inverse after the length limit. In particular (2) is a
finite sufficient condition even with a very small survival p.

## Which adaptive targets can be imposed?

For any family at total length n with
$\log(2+\log N_n)=o(n)$ reserve enough final sites for the
tags above, rounding the body down to a block multiple. Restrict
the rules to this body, pay for the reserved sites as misses,
and include all ordinary targets in the family. This yields
the same limit for that family. It includes arbitrary tables
depending on up to $o(n)$ specified previous sites per step,
with the sites and tables chosen after the code is known, since
all choices can be listed in the family. No claim about efficient
generation is needed.

This quantifier cannot be extended to arbitrary prefix rules.
At a node let each child's value be the worst number of future
misses a rule can force against the best leaf there, with value
infinite for absent children. The node value is the smaller of
the second largest child value and one plus the smallest:
the adversary offers the two largest, then plays separately
inside each subtree. If value is at most r, either six children
have value at most r, or one has value at most $r-1$. Induction
therefore gives at least $6^{n-r}$ leaves at a root of value r.
The theta bound forces $r/n\ge1-\log T/\log6>0.33$ under
these unrestricted rules. This is a counterexample to replacing
the family size condition by arbitrary adaptivity.

## Decision

The physical theta radius is about 0.00792621. The project lower
bound gives $r_*<0.01114032$. Therefore one exact route is
to construct disjoint cubes with maximum missed fraction at
most the theta radius plus a vanishing error. The opposing
route requires a uniformly deeper hole in **every** packing.
A universal bound on even the harder fixed-list or specified
small-family game transfers by the same limit. An average count
with no worst-target control does not suffice for the construction.
The tree conversion assumes the input rate in (2) and cannot
bootstrap it just by changing d.

The volume and tree proof also holds on the pentagon, with
three misses instead of five and $R=\sqrt5$. It gives a positive
radius even at equality. Hence demonstrating a hole or a positive
fraction of misses is insufficient. No comparison to W32.3 or the
Haemers graph is needed by this cycle argument.

## What this means for arbitrary correlated tests

The [arbitrary hits theorem](ARBITRARY_HITS.md) gives a second
derivation and a strengthening. For a prescribed family of N
nonempty subsets D of the n-torus, suppose
$\log(2+\log N)=o(n)$ and uniformly
$|D|\ge(7/R)^n e^{-o(n)}$. There is **one** separated code
in the original n sites within Hamming distance $o(n)$ of
every D. Distances here are between sets, so the closest word
may depend on D. This also allows a test selected after seeing
the code from the prescribed family.

Indeed reserve b final tag sites. The projection of D has
size at least $|D|/7^b$. Direct application of arbitrary hits
at this point could lose an exponential in b, too expensive
for b tags. Instead first fix a constant $\epsilon>0$ and
enlarge each D by $\epsilon n$ Hamming changes. If its size
is below $(7/R)^n e^{\delta n}$ with small fixed $\delta$,
the enlargement gains a fixed exponential factor. To see this
let X be uniform on D. Deleting $k=\lfloor\epsilon n\rfloor$
coordinates retains entropy at least $(1-k/n)\log|D|$ on
some projection, by averaging the chain rule. Restoring all
seven choices there proves a gain of at least
$(7^n/|D|)^{k/n}$. Thus all enlarged sets have exponential
slack. Now $b=o(n)$ tag losses are harmless. On each projected
enlargement arbitrary hits gives inverse polynomial probability.
Use polynomial times $1+\log N$ independent draws and tag them
as above, costing $o(n)$ sites. The inverse polynomial can be
chosen uniformly over body lengths in $[n/2,n]$ by that theorem.
This gives radius $\epsilon n+b$ for every fixed $\epsilon$,
hence a vanishing fraction by diagonalization.

Conversely for any $0\le h<\log(7/R)$ take all translations of
one set of size $\lceil e^{hn}\rceil$. No separated code can
come within a vanishing fraction of all of them: even after
enlargement by that amount, the number of translations reached
is at most $R^n\exp(hn+o(n))<7^n$. Thus the universal critical
set entropy is exactly $\log(7/R)$. Applying this to the
translated neighborhoods of the binary cube gives (1) again.
This identifies a limitation on using separate tests. To obtain
strictness by such a family one needs a uniformly missed test
at positive fractional distance despite size at least $(7/T)^n$.
It is not enough to find one missed point in each of many tests.

## Requiring both orientations on the same word

The [triangle rule](ORIENTED_TRIPLES.md) gives a concrete
family. At every site choose a pair $(x,x+2)$. In m freely
chosen positions require the third symbol to have positive
conditional probability for the plus sign. Elsewhere require
it for **both** signs at once. Thus the allowed letters are
a consecutive triple or just its middle shared endpoint of
the two paths (the singleton is $x+1$). Require one word of
the packing to satisfy all but $o(n)$ demands, uniformly for
every choice of the pairs and the m positions. These target
pairs are external and need not belong to the code.

The least limiting fraction $m/n$ for which this is possible is
$$
 \frac{\log(7/R)}{\log3}.
$$
Indeed the sets have size $3^m$, there are at most $14^n$
requests, and even a single fixed mask includes all translates.
The critical fraction is about 0.679629 at the theta value.
This is a worst-case shared-word requirement, unlike separately
finding two completions. It uses only support, so by itself
it does not impose the empirical triple frequencies.

Likewise allowing arbitrary two-letter lists off the m positions
and arbitrary three-letter lists on them gives critical fraction
$\log(7/(2R))/\log(3/2)$, about 0.131950 at theta.
These equivalences do not select an optimal packing. Their
use is to permit an adversarial choice of target based on the
geometry of a proposed packing without paying for that choice.
