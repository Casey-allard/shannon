# How many triples must a phase rule use?

[Origin tables](ORIGIN_TABLE.md) allows arbitrary dependence across frames.
The premise tested here is that a single local rule per frame plus a cheap
schedule could retain the endpoint. Unlike the [pair puncture](SEVEN_PHASES.md)
we keep the physical coordinates and bound the price of **small support**.
The [rare report](../../2026-12-27_move99-configuration-entropy/RARE_REPORTS.md)
accounting motivates charging for the complete schedule.

**Result.** Every induced subgraph of the strong heptagon cube on at most
51 vertices has Lovász number strictly below $T^3$, where
$T=7/(1+2r)$ and $r=1/(2\cos(\pi/7))$. One local origin rule has 49 vertices.
It may even allow two extra triples. No linearity or symmetry is required.

## Saturation forces multiple fractional neighbors

Let $K=(I+rA)^{\otimes m}$ for cycle adjacency A, $Q=T^m$. Its Fourier
eigenvalues give $K-J/Q\succeq0$ by retaining the constant mode.
Suppose a real PSD Gram matrix X on the full power, trace one, zero on
edges and padded by zeros off a chosen support, attains $\langle J,X\rangle=Q$.
Then $\langle K,X\rangle=1$ gives $(K-J/Q)X=0$.
Scale its Gram vectors by $\sqrt Q$ to obtain $v_y$ and put
$b=\sum_y v_y/Q$. Then $\|b\|=1$ and
$$
  \sum_y K_{xy}v_y=b,\qquad
  p_x=\|v_x\|^2=\langle b,v_x\rangle,\qquad \sum p_x=Q.
$$
The vector equality follows by testing against every Gram vector, including
when the row index x is outside the support. The middle identity uses edge
orthogonality. Thus $0\le p_x\le1$. Count I integral positive entries
($v_x=b$) and F fractional ones, with $M=I+F$. Integral points have no
other positive neighbors.

At each fractional x, write $d_x$ for the sum of $K_{xy}$ over its fractional
neighbors excluding itself. Weighted Cauchy gives
$$
 1-p_x=\|b-v_x\|^2\le d_x\sum_{y\sim x} K_{xy}p_y=d_x(1-p_x).
$$
Hence $d_x\ge1$. Summing the scalar row equations on the fractional set gives
$F=\sum_{x\text{ fractional}}(1+d_x)p_x$, so $F\le2(M-Q)$.

Every closed neighborhood except those centered at integral points contains
at least two fractional points. Indeed, with none we would have 1 equal to a
nonnegative integer sum of positive powers of r. The cubic
$r^3=2r^2+r-1$ is irreducible by rational roots. Multiplication by r sends
coefficients of $-a+br+cr^2$ to $(c,c-a,b+2c)$, preserving $c\ge a\ge0$,
$b\ge0$ from $(0,1,0)$. Thus such a sum cannot have constant term 1.
A single fractional vector cannot cancel its component perpendicular to b.
Moreover if exactly two occur they cannot be adjacent. Otherwise they are
orthogonal and b lies in their span by the vector equation, so b is their
sum by projection. Each coefficient must then equal one minus the integral
contribution. At least one of the two points differs from the center, again
expressing 1 as a sum of positive powers.

Writing k for each center's fractional count, the total excess over two
outside the integral centers is
$$
 E=3^m F-2(7^m-I).
$$
Every fractional center has at least two neighbors since $r<1$. Thus
$E\ge F$, giving $(3^m-3)F\ge2(7^m-M)$. Already at $m=3$ this
excludes 49 points since $Q>36.5$, so $F\le24$ while $24F\ge588$.

## Cube sharpening

Each fractional x belongs to at least 16 closed neighborhoods with $k\ge3$.
Any center seeing both x and a fractional neighbor y qualifies. If some y
differs on just one axis there are 18 such centers. If y differs on two,
take the inner product of $b-v_x$ with $v_y$. The term from y contributes
only $K_{xy}p_y<p_y$, so another neighbor z contributes positively and
must be nonadjacent to y. Inside the 27 centers seeing x, those seeing y
form a box of size 12. Those seeing z form a box of size at least 8.
The offsets y and z have opposite signs on at least one axis, so at most
half the second box lies in the first. This gives at least 16.
If all neighbors are corners there must be at least six since $5r^3<1$.
The corresponding boxes cover those six corners, all six signed axes,
the center and at least three of the twelve two-coordinate offsets
(already supplied by one corner).

As $k\le3(k-2)$ for $k\ge3$, we have $16F\le3E$.
Consequently $59F\ge6(343-M)$. For $M\le51$ we have $F\le28$,
contradicting $59\cdot28<6(343-51)$. This proves the result by SDP
attainment. No claim that 52 suffices. A proposed 18-center count based on
four required corners overlooks three corners forming an L and both joining
edges. The local weight and opposite-neighbor tests alone allow that pattern.

## Consequence for arbitrary codes

Let B be the maximum theta of the finitely many induced supports of size
at most 51. Then $B<Q=T^3$. Take a uniform codeword W on $3n$ sites and
any auxiliary S. Given S, suppose $j(S)$ disjoint triples have specified
supports of size at most 51. Positions and sets may depend on S. Multiplicativity
of theta and conditional support counting give, in nats,
$$
 n\log Q-\log|C|+I(W;S)\ \ge\ \mathbb E[j(S)]\log(Q/B).
$$
In particular sublinear information cannot select local rules covering a
positive density of triples at the endpoint. This includes arbitrary
subexponential menus of products. For a fixed partition with a predictor
for each origin from its own two relative displacements, take S to be the
binary vector of prediction errors. At mean error e the right side is
$n(1-e)\log(Q/B)$ and the information cost is at most $n h(e)$ by binary
entropy concavity. Even a vanishing fraction of exceptions fails.

For a global origin table with near-endpoint label budget, take the largest
color as the code. Its origins are jointly determined by the relative
addresses, yet the best local predictors must err at positive density.
This leaves open fully coupled functions, including finite state rules
whose state paths carry linear information. There is no estimate here
placing B below the current lower construction cubed.

The pentagon has $r+r^2=1$, invalidating the arithmetic step. Its slope-two
diagonal on five pairs attains theta exactly. The argument does not assume
rigidity of nonlinear keyed pentagon products or any analogue on W32.3 or
Haemers. The [integer checks](../checks/phase_support.py) cover the constants,
local boxes and pentagon control. The SDP implication is a prose proof.

## Adaptive strengthening without paying for a public history

The rule can change exponentially many times across the tree, **without**
charging for a schedule, when two prefixes that might be confused use
compatible representations. Here is a concrete sufficient condition and
a test for arbitrary codes. Unlike the [switch argument](SWITCH.md), use
first separation and different representations inside the same cut.

Fix any order of n triples. At each cut partition the words into connected
components under confusability of their earlier prefixes (including equality).
For each component collect the next triples actually used. Call a step cheap
on a word if this component uses at most 51 triples. Let j(W) count cheap steps.
Then
$$
 \sum_{w\in C}(Q/B)^{j(w)}\le Q^n.
$$
Indeed at each step choose for each component a Lovász orthonormal
representation of its next triples with squared handle overlaps at least
$1/B$ if cheap and $1/Q$ otherwise. Use the convention of orthogonality on
distinguishable pairs. Rotate and pad all component representations to the
same unit handle at the step. Tensor the assigned vectors along each word.
At the first distinguishing triple the two earlier prefixes are confusable,
so the two vectors there use the same representation and are orthogonal.
Bessel at the product handle proves the inequality.

One can recompute the components separately conditional on any auxiliary
S. Jensen and conditional entropy now give the preceding information
inequality with $j(W,S)$ counting cheap steps adaptively, even when
the order itself depends on S. Thus attaining the endpoint requires almost
every step on an average path to use a component with at least 52 next
triples, under **every** sublinear-information conditioning. This rules out
adaptive switching determined by already distinguishable history. The
pentagon keyed construction is consistent since its local diagonal already
saturates the two-site bound.

A limitation is that a chain of confusable prefixes can join many different
rules even when distant members of the component are distinguishable.
The next test is to assign different representations within such a chain
while enforcing cross-orthogonality only on directly confusable prefixes.
A strict loss for the resulting local problem on a positive density of
steps for all near-endpoint codes would imply strictness. A saturated local
problem instead identifies which changes of origin can evade this proof.

## First overlap test

At a cut inside one component take the graph on words with edges precisely
for confusable earlier prefixes and distinguishable next triples. It suffices
for a cheap step that this graph admit a tree of bags covering all vertices
and edges, with each word present on a connected subtree, at most 51 distinct
next triples per bag and each adjacent bag intersection a clique in the graph.
There is no bound on the union of the bags.

Represent each bag by its physical triples as above. Make every handle
inner product exactly $1/\sqrt B$ by choosing signs, scaling unit vectors
down and restoring their unit lengths with private perpendicular directions.
On any intersection the vectors are orthonormal. Together with the handle
they therefore have identical Gram matrices from either side. Starting at
the root, glue each child by an isometry matching this Gram matrix, placing
new dimensions in a fresh orthogonal space. Connectedness makes the assignment
consistent. Each required orthogonality is covered in a bag. This proves
the adaptive estimate with these steps also counted as cheap. A chain of
bags joined along single words therefore cannot by itself evade the penalty.
General separators may carry incompatible Gram matrices.
