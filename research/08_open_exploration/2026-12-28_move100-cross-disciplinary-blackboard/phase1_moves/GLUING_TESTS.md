# Two compatibility tests on overlapping data

[GLn](../G259.md) uses explicit agreement on intersections when
constructing global objects. Here are two finite counterparts. All
arguments are independent of the validity of the external development.

## A global cubic decides between two sources

In [Phase trace](PHASE_TRACE.md) take the two centered nine-word
codes $U=P_0+Q_0$ and $V=P_0-Q_0$ with the original triples P and Q
centered separately. If an actual set uses on each projective line
either U's histogram or V's, **all choices agree with one source**.

Indeed $F_S(v)=\sum_{x\in S}(v\cdot x)^3$ is a homogeneous polynomial
over $\mathbb F_7$. The product $(F_S-F_U)(F_S-F_V)$ vanishes
pointwise, including at zero, and has degree at most six. Univariate
interpolation in each coordinate gives a polynomial identity. The
polynomial ring has no zero divisors, so one factor vanishes.

For $a,b,c$ the evaluations of v on $Q_0$, centering gives
$a+b+c=0$ and $F_U-F_V=6(a^3+b^3+c^3)=18abc$. If this is zero,
one evaluation vanishes and the other two are opposites. Hence the
two histograms agree on this line by convolution with the P
histogram. The global cubic choice therefore fixes every line,
and Fourier inversion fixes the set.

This extends to arbitrarily many such blocks and an arbitrary
nonempty tail B. At each frequency allow the amplitude from **any**
product of U or V in each block and B. All such products have
identical pair data. By [Pair descent](PAIR_DESCENT.md) any true
realization splits into nine-word factors and a tail. Restricting
to frequencies supported on a single block reduces to the preceding
test after dividing by the sizes of the other factors. The tail is
forced to be B by the same restriction. Consequently precisely
$2^k$ sets occur with k blocks, even with frequency-dependent
choices allowed. This concerns the specified lists, not all phases
at those magnitudes. There are 35 binary choices per block along
the single-block lines before imposing consistency.

## A separated double cover without a common transversal class

[Paired inputs](PAIRED_INPUTS.md) supplies exact transversal
bijections at capacity. Here equal marginal counts do not suffice
for recovering them inside a given support. This concerns actual
reading collisions, distinct from the separating-axis choices of B74.

On two pairs $(a,b),(c,d)$ take all 98 words
$$
 c=a+b+e,\qquad d=a-b+f,\qquad e\in\{0,1\},
$$
where $f=e$ except that $f=1-e$ at $(1,1)$. Each of the four
readings has exactly two preimages of each answer. For readings
using d the exceptional switch preserves both d values as a set.
Every reading thus gives a perfect matching. Successive triples
$(a,b,e)$ in the cycle
$$
 (0,2,1),(0,3,0),(0,4,1),(0,5,0),(0,6,1),
 (0,0,0),(0,1,1),(1,1,1),(1,2,0)
$$
share a reading, including the last with the first.

To make the support separated, color by $a+2b-3e$. For confusable
words with the same color take differences of a and b in $[-1,1]$.
Then $\Delta a+2\Delta b=3\Delta e$ over the integers by the range.
If $\Delta e=0$ the words agree. Otherwise both differences equal
$\Delta e$, making $\Delta c=3\Delta e$, impossible. Append to
each word the entire corresponding one of the seven compatible
five-pair classes of Paired inputs. The resulting seven-pair code
C is separated with every transversal fiber of size two. Fix an
appended reading and answer. This lifts all nine cycle vertices,
so a full class would have to alternate around an odd cycle.

More generally a complete class inside $C\times E$ for any paired
support E would restrict to one inside C by fixing an E reading
and answer. For any C reading the slice maps bijectively to its
answers. In particular its projection is injective. Taking E to
be an optimal union of classes on $n-7$ pairs yields examples
approaching capacity with uniform counts and **no full class**.

## A quantitative loss under repetition

Make a graph H on C, joining two different words sharing any reading.
On $C^k$ this gives exactly the strong power. By the
[Lovász representation and product theorem](https://people.orie.cornell.edu/miketodd/cornellonly/or637/lovshannon.pdf)
use unit vectors $v_x$ orthogonal on edges and unit handle h,
maximizing $\sum_x|\langle h,v_x\rangle|^2$ for $\vartheta(H)$.
Write $u_x$ for the projection of h onto $v_x$.
An edge deficit is
$\|h-u_x-u_y\|^2=1-\|u_x\|^2-\|u_y\|^2$. The alternating sum
of the nine residual vectors is $h-2u_x$ at the starting vertex,
of norm one. Thus the cycle has total deficit at least $1/9$.

Fixing the appended reading and varying its answer gives $7^5$
vertex-disjoint cycles, all covered by four perfect matchings.
The sum on each matching is $7^7-\vartheta(H)$ at optimum.
Therefore every subset of $C^k$ injective on all readings has size
at most
$$
 \vartheta(H)^k\le 7^{7k}(1-1/1764)^k.
$$
This exponential loss is for repetitions of the fixed example.
The near-capacity product with one exceptional block establishes
only the failure of exact extraction.

[Integer controls](../checks/gln_transfer.py)
