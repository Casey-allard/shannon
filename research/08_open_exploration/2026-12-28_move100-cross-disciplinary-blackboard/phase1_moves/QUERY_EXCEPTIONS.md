# When the order depends on the letters

[All cuts](ALL_CUTS.md) allows the adversary to see the entire
packing before choosing the order. Here each next coordinate is
chosen from the previously read input symbols without repeats.
A default pair is indexed by time. Only changes to those pairs
cost exceptions. Coordinate choices are free in this variant.
No feedback is supplied to the physical channel.

## Cubic estimate

Let a reader tree of depth m have transcript counts $w_z$ on an
M-word code. Put $s=2a/(5(1-a))$, $b=(2+5s)/7$ with
$0<a\le 1/100$. The minimum over choices of pairs at internal
nodes of the sum over words of s raised to the number of misses
through depth m is at most
$$
 (b/49)^m\left(\sum_z w_z^{1/3}\right)^3
 = M b^m \exp[-2(mG-H_{1/3}(Z))],
$$
where $G=\log7$ and the entropy is Rényi entropy of the transcript
on a uniform word. In particular it is at most $M b^m(h/7^m)^2$
with h the number of nonempty transcripts.

For induction let $x_i$ be the sum of cube roots under child i.
Take the two smallest $x_i$. After normalizing to sum one it
suffices to show
$$
 s\sum x_i^3+(1-s)(x_1^3+x_2^3)\le b/49
$$
for increasing nonnegative x. The function is convex on this
ordered simplex. Write x as the mixture of uniform terminal
segments, giving length j weight $j(x_{8-j}-x_{7-j})$ with
$x_0=0$. On these vertices check
$(sj+(1-s)\max(0,j-5))/j^3\le b/49$.
These affine inequalities hold at both endpoints by the
[check](../checks/query_exceptions.py). In particular, a proposed
counterexample with six supported letters overlooks that the pair
can use the empty letter and just one supported letter. The leaf
bound is exact. The support bound follows by Hölder.

## Charging visited nodes

Write $r=\lfloor an\rfloor$ and assume $M<6^{n-m-r}$.
Use arbitrary exceptions for the first m queries on supported
paths at cost at most mh. At depth m the strict invariant of
[Sparse tables](SPARSE_TABLES.md) holds automatically. Continue
in any fixed remaining order per transcript, choosing one default
per time and the required overrides there. The initial sum of
potentials for the continuation is at most the cubic estimate
times $b^{n-m}s^{-r}$. Hence total exceptions are at most
$$
 mh + 6n M e^{-nD(a)}(h/7^m)^2. \tag{1}
$$
The Rényi version sharpens the second term. Low Shannon entropy
alone does not give the required bound on the Rényi entropy.

## An exponential distinction on the same code

Take $a=1/100$, $C=\log\Theta(C_7)$ and $H=C-D(a)>0$.
The [all-order codes](ALL_CUTS.md) can be chosen with static
exception exponent tending to H by taking a diagonal sequence
of fixed slacks. A reader sees the tag first. It now knows the
permutation and reads the seed and translated blocks in tree order.
For any $m/n\to u>0$ the supported transcripts number at most
$\exp(m C+o(n))$, since tags, seed and one unfinished block
cost only $o(n)$ letters. The subsequent coordinate order already
follows from the tag alone. This count also holds for the
[branch-dependent trees](BRANCH_ORDER.md) by following each
completed block to the next, using the stronger reader.

Set $u=H/(2G-C)$. Then $u<0.01$ by the theta bound and
$T<6^{1-u-a}$. The two terms in (1) give an adaptive exception
exponent at most
$$
 \frac{C}{2G-C} H < 0.446 H .
$$
This ratio is between **exponents**. In the tag construction
even the number of possible permutations is subexponential.
Uniformity over all static permutations did not imply protection
against choosing among a short menu by reading the tag.

For a pentagon control replace 7 by 5, 6 by 4, and 5 in the
definition of s by 3. The vertex tests still hold on the same
a range. The numerical transition at one percent is specific
to the heptagon. No claim is made for Haemers or W32.3 graphs.

This attack cannot bound capacity by itself. It works on
translated trees made from blocks of **any** attainable rate.
It even works on products of pentagon optimizers with their
known capacity. A rate argument through readers needs a lower
bound on adaptive resistance for high-rate codes or a converse
that uses further information beyond a small transcript tree.
