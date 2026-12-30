# Full first-separation prices on almost every message

[Phase balance](PHASE_BALANCE.md) added rare messages that one bit could
remove. [Many orders](MANY_ORDERS.md) controlled cube occupancy up to a
fraction of the length. Here the effect holds in the message distribution
through almost the entire transmission. The premise under test is that
a **prescribed** sublinear information budget and a preselected menu of
orders suffice to reveal a positive density of cheap first separations.
As in [the binary schedule test](FULL_SCHEDULES.md), exact uniformity
from finitely many fair bits would be too strong. Approximation suffices.

## Result and quantifiers

Fix any $h_N=o(N)$ and any nonempty menu of $\exp(o(N))$ permutations
of N sites, before constructing the code. There are separated codes with
the following properties, at the true capacity rate or even at rate one
in multiplicative units. For some $w_N\to\infty$ allow arbitrary consecutive
windows of sizes 1 through $w_N$ in the selected order.

Take W uniform on the code. Give the analyst any finite randomized advice S
with $I(W;S)\le h_N$ nats. Order from the menu and window boundaries may
depend on S. At each step, conditional on S, join words with confusable
earlier prefixes and distinguishable current windows. For any unit vectors
on words orthogonal on these edges and unit handle, the cost is the mean
negative log squared handle overlap. Representations may depend on S
and the step. Then
$$
 \mathbb E_S\sum_{\rm steps} \min\mathrm{cost}
       = N\log T-o(N).
$$
In fact on all but a vanishing expected fraction of sites, the sampled
word belongs to a prefix component whose current graph contains a full
physical window with mutually confusable earlier prefixes. Hence there
its maximum price is exactly $T^k$ for window length k. The same conclusions
hold in expectation for a uniform random order independent of W, with
advice chosen after the order, using conditional information given order.

The upper cost follows from the physical tensor representation. The
corresponding code bound follows by tensoring vectors along a word,
using orthogonality at first separation and applying Bessel then the
log-sum inequality to the conditional law. Thus this particular optimized
upper bound can stay at theta even for codes of subexponential size.

## Guard bits and translations

Choose primes q tending to infinity slowly enough that
$$
 e^q(1+h_N+\log|\mathrm{menu}|)=o(N).
$$
Put $w=\lfloor q^{1/10}\rfloor$, $D=2w$, and
$B=\lfloor N/(q^3+q^2)\rfloor$. Each block has $q^2$ independent fair
guard bits indexed by points of the affine plane over the prime field,
and $q^3$ body sites indexed by graphs of polynomials of degree at most
two, including constants. A row contains q points, each point is on
$q^2$ rows, and distinct rows meet in at most two points. Encode guards
as 0 and 2. Take an arbitrary independent uniform base word X from a
separated code on the $Bq^3$ body sites. At row A add to its symbol
$$
  \left\lfloor\frac{\sum_{i\in A}G_i}{D}\right\rfloor\bmod 7 .
$$
Pad unused sites with zeros. Distinct guard strings separate, and for
equal guards the common translation preserves all separations. The
encoding is injective. Guard and padding length is $o(N)$, so optimal
base codes give the true rate and a singleton base gives root one.

## Placing the guards

For each order reserve the last $\lceil N q^{-1/3}\rceil$ sites as a tail.
The guard points there form a pool in each block. Choose one placement
of all sites so for every menu order at most $2Nq^{-1/4}$ body rows
have fewer than $q^{2/3}/2$ pool points. Indeed under a uniform placement
the count in each row is hypergeometric with mean at least $q^{2/3}$
and variance at most its mean. The expected number of bad rows is
$O(Nq^{-2/3})$. A transposition changes the count of bad rows by at most
$2q^2$. Exposing the permutation one position at a time gives martingale
increments bounded by this amount by coupling completions via a swap.
Azuma gives failure probability $\exp(-\Omega(N/q^{9/2}))$ per order,
enough for the union bound. The same estimate for a uniform order is
independent of placement. Discard windows hitting a bad row, guard,
padding or tail. They account for $o(N)$ sites even after multiplying
their counts by w.

## A conditional experiment at each retained step

Fix S and X. Reveal all guards except the following.

* In a block touched by the k current rows leave hidden the pool bits
  on these rows that belong to just one of them. Each row has at least
  $q^{2/3}/2-2(w-1)$ such private bits.
* In each untouched block with nonempty pool independently hide one
  uniform pool bit with probability t, revealing everything else.
  Draw t uniformly on $[0,1/(2w)]$.

Masks are independent of the posterior given S and X. All earlier guard
symbols are fixed. Every other body row in a touched block sees at most
$2w$ changes, and one in an untouched block at most one. Thus earlier
prefixes are pairwise confusable, even across wraparound. This is an
auxiliary experiment at each cut, with no requirement of using one
revelation across the cuts.

For independent fair private bits, conditional on the fixed bits, each
current symbol is close to uniform. For m private bits the sum modulo
$7D$ has total variation from uniform at most
$(7D-1)|\cos(\pi/(7D))|^m/2$ by Fourier inversion of the Bernoulli sum.
Adding a fixed integer and grouping into seven equal bins preserves
this bound. The joint variation is at most k times the bound by
independence. It is $o(7^{-w})$.

## Why advice such as a parity cannot destroy every experiment

Work under the posterior given $S=s,X=x$. For any revealed set R let
$L(R)=|R|\log2-H(G_R)$, with entropy in this posterior. Put
$L_*=L(\mathrm{all})$. Its expectation is $I(G;S\mid X)\le h_N$
since $W$ and $(X,G)$ determine one another. Use a reference mask that
hides one random pool bit with probability t in **every** eligible block.
For $f(t)=\mathbb E L(R)$,
$$
 -f'(t)=\sum_b \frac1{|P_b|}\sum_{i\in P_b}
 \mathbb E[\log2-H(G_i\mid G_{b\setminus i},G_{R_{-b}})].
$$
Here $P_b$ is the pool, empty pools are omitted, and the exterior
uses the reference mask. Differentiate the independent mask probabilities
one block at a time. Each term is nonnegative and the integral of
$-f'$ on the stated interval is at most $L_*$.

In the step experiment, the expected divergence of the hidden private
bits given the reveals from independent fair bits is their joint entropy
deficit. By the chain rule it is bounded by summing the displayed
single-bit deficits for these bits with all other touched blocks fully
revealed. This costs a factor at most two compared with the corresponding
reference expectations since that mask event has probability at least
$(1-t)^{w-1}\ge1/2$. A fixed bit occurs in at most $q^2$ targeted rows
over the entire order, and $|P_b|\le q^2$. Thus summed over all retained
steps the expected divergence is at most
$$
  4wq^4 L_* .
$$
This pointwise argument allows orders depending on advice. Upon averaging,
Pinsker and Cauchy yield total expected variation from the fair experiments
at most $\sqrt{2Nwq^4 h_N}$. Even multiplied by $w7^w$ this is $o(N)$.
A uniform order can be included in the conditioning with the same proof.

## From variation to the price

Within each revealed fiber all pairs with distinguishable current symbols
are edges. If its current law differs from uniform by variation e, it
dominates $(1-7^k e)_+$ times uniform. For full support take the
highest-overlap representative of each current symbol. The average
squared overlap over these representatives is at most $T^{-k}$ by convexity and translation averaging. Hence Jensen
gives mean cost at least $(1-7^k e)_+ k\log T$.
Specifically, feasible squared score vectors are convex: rescale each
unit vector to its projection of the handle onto that line, take direct
sums with square-root mixture weights on vectors and handles, then
normalize the vectors, using fresh perpendicular directions at zero.
Translation averaging therefore gives the constant mean score, bounded
by inverse theta. Missing support already implies $7^k e\ge1$.
The variation estimates prove both claims. The same price argument
applies to the entire prefix component containing a full fiber.

## What this leaves open

The order **chosen from the code** can simply read the binary guards
first. The prefix then determines the translation, restoring the base
problem on each component. Revealing all guards also costs only $o(N)$,
although more than the prescribed budget. There is no counterexample
here to the existence of some code-dependent order or some sublinear
advice sequence per family. The quantifier distinction is essential.
This construction works for the pentagon with five bins, where keyed
products already caution against local rigidity. It assumes no endpoint
identity on W32.3 or Haemers. See [checks](../checks/hidden_guards.py).

## Which comparison survives?

For the **same** singleton-base example and single-letter windows, the
[before-and-after certificate](FACTOR.md) has mean price tending to **one**
while the first-separation log cost tends to $\log T$. This holds even
for the menu and advice above. Here is a quantitative comparison proving
the first assertion independently of the order.

In FACTOR notation let $Y=x'_v/x_u$ and $g=-\mathbb E\log Y$ be the
increment of optimal prefix theta entropy. The maximizing-child argument
there gives $\mathbb E Y\le1$, hence $g\ge0$ and
$\mathbb E(1-\sqrt Y)^2\le 2(1-e^{-g/2})\le g$.
At the optimum $M_*=T(\mathbb E m)^2$, $\mathbb E m^2\le1$ and
$\mathbb E(m\sqrt Y)\le1/\sqrt T$. Thus
$$
 e^g\le M_*\le (1+\sqrt{Tg})^2.
$$
The lower bound is FACTOR (2). In each advice cell the increments telescope
to conditional word entropy, averaging at most $Bq^2\log2=o(N)$.
Cauchy gives mean $M_*=1+o(1)$. More generally on any subcollection
with mean $M_*\to T$, FACTOR forces mean g tending to $\log T$.
Thus optimizing simultaneous prefix representations remains a meaningful
test when all isolated first-separation prices look full. This does not
show an extensive loss at the true rate.

[Exact checks](../checks/hidden_guards.py) cover finite design incidences,
binning, and the entropy derivative on a parity example. The asymptotic
bounds above are written arguments.

## Carrying the signed test through the prefix comparison

For any ordered triple step and conditional law, take the optimal old
and complementary new units $a_u,b_v$ of [Transport](TRANSPORT.md).
For each physical triple i set
$$
 z_i=\sum_{v=(u,i)}\sqrt{p_v}\,a_u\otimes b_v,\qquad
 Y_{ij}=\langle z_i,z_j\rangle .
$$
The vectors in one sum are pairwise orthogonal. Between confusable
triples distinct children either have separated parents or are themselves
confusable. Thus Y has trace one, diagonal equal to the triple law,
and zero confusable off-diagonal entries. If g is the actual prefix
increment, its scalar slack satisfies
$$
 0\le\langle K-J/Q,Y\rangle\le 1-e^g/Q.
$$
Indeed the squared projection of the sum onto the two handles is at
least $e^g$ by Jensen applied to the square root of the old score divided
by the new one. This uses optimal complementary scores $p_v/x'_v$.

Let C be the compact convex hull of all trace-one PSD physical matrices
on at most 50 labels with at most two nonzero unordered confusable
off-diagonal entries, of either sign. It includes sparse diagonal
matrices. By [Phase balance](PHASE_BALANCE.md), C is disjoint from the
compact set of zero-slack matrices with trace one and zero confusable
entries. Indeed each term in a saturated mixture must saturate and
would have strictly negative signed sum. Consequently some fixed
Frobenius neighborhood of C still forces $g\le\log Q-\epsilon$ for
a uniform positive epsilon on the actual matrices. This test needs
only approximation of a 343 by 343 average. For example, one can
split the old representation into orthogonal features and sum the
resulting Gram matrices with their traces as weights after normalization.
Small total trace on pieces failing the support conditions is harmless
since a trace-one PSD matrix has Frobenius norm at most one.

This removes the path assumption for this sufficient test. It does
not prove such proximity at positive density. The guard example explains
why one should use representations of the actual nested prefixes in this
question. The first-separation graph alone misses essentially the entire
loss even for some singleton-base codes.
