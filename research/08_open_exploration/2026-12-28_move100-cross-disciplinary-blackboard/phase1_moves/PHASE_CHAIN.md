# Overlapping rules and three signed correlations

[Phase support](PHASE_SUPPORT.md) glued clique separators by matching Gram
matrices. Here a separator may have an undetermined inner product.
We split the [common dual matrix](../G166.md#coupling-nested-cuts) and
track cancellations lost by optimizing pieces separately.

At one cut join words in H when their prefixes are confusable and their
current triples distinguishable. Its price $P=\vartheta(\overline H)$
is the best common inverse squared handle overlap for units orthogonal
on edges. Equivalently maximize $\langle J,X\rangle$ over real PSD
trace-one matrices zero on distinct nonedges. Pull back the cube kernel
K by triple labels. Then $K-J/Q\succeq0$, $\langle K,X\rangle=1$,
$P\le Q=T^3$.

Assume a path of bags covers vertices and edges, each vertex occurring
on an interval. Each bag uses at most **49 distinct triples**. In each
consecutive intersection at most one pair of distinct words has confusable
triples (equal triples count). We prove $P<Q$ for every finite path and
reduce uniform loss to a convex hull test.

## Splitting

Write X as a sum of PSD matrices supported on bags. Eliminate vertices
in order of last occurrence. Remaining co-occurring neighbors lie in the
last bag. Subtract the outer product of the pivot column divided by the
diagonal pivot (skip zero columns). The Schur complement is PSD and fill
stays in the bag. Group terms by bag.

In each summand add Gram vectors of identical label. These physical
matrices Y are PSD on at most 49 labels. Traces sum to one since distinct
equal-label entries cancel globally. Objectives sum to P. Each distinct
confusable label pair sums to zero. At each cut the partial sum on the
left has at most one nonzero such pair since only word pairs crossing
that cut can survive. Thus each Y has at most two by subtraction.

At equality all Y have zero slack $\langle K-J/Q,Y\rangle$. Delete zero
aggregates. Between consecutive remaining bags direct the cut toward the
side with positive total for the one surviving pair, arbitrarily if none.
At a sink the exterior totals on both sides are componentwise nonpositive.
Thus its nonzero Y has only nonnegative confusable entries.

## No saturated positive bag

Normalize this Gram system as in [the cube proof](PHASE_SUPPORT.md) to
unit b with $\sum_y K_{xy}v_y=b$ at every center. This is possible since
$\langle K,Y\rangle>0$. Now $p_x=\langle b,v_x\rangle\ge\|v_x\|^2$,
$\sum p_x=Q$. Count I integral positive and F fractional entries,
$M=I+F\le49$. Integral points are isolated by the scalar equation.
Let t count endpoints of positive confusable edges, so $t\le4$.
At ordinary fractional x, weighted neighbor degree is at least one by
the same Cauchy argument using squared norms at most p. Summing fractional
equations gives $F\ge2(Q-I)-t$, hence $F\le2(M-Q)+t$.

At each ordinary fractional x the boxes of its fractional neighbors cover
at least 16 centers in its closed neighborhood by the [256-union
check](../checks/phase_support.py) using degree alone. Each sees at
least three fractional points. Otherwise the two are orthogonal and b
is a linear combination of them. The coefficient on x must be one by
projection, impossible since the center would have to be x with only
one neighbor. As before no center outside the integral points can have
zero fractional points. If s centers see just one, counting excess gives
$$
25F-686+2M\ge16(F-t)/3-s.
$$

A singleton needs its fractional vector parallel to b, hence exceptional.
Such a vertex has no occupied neighbors other than its positive edges.
If it is a leaf its vector equation forces its unique neighbor parallel
as well, propagating along the possible two-edge path. On a parallel
pair both coefficients are $1/(1+r^d)$ for distance d. On a parallel
path with weights u,v the middle coefficient is
$g=(1-u-v)/(1-u^2-v^2)$ and the others $1-ug,1-vg$.
No positive coefficient p here permits
$1=h_1r+h_2r^2+h_3r^3+r^j p$ for $1\le j\le3$ by
[exact reduction](../checks/phase_chain.py). A singleton center cannot
be the exceptional point itself since it sees a positive edge. Each h
is at most five since $6r^3>1$. Thus only a middle point alone parallel
can contribute, giving $s\le27$ if $t=3$ and zero otherwise.
For $t=3$, $F\le27$ would require $59F\ge1764-48-81=1635$.
Otherwise $F\le28$ would require $59F\ge1764-64=1700$.
Both fail. This proves finite strictness.

## Exact test for uniform loss

Take all PSD Y on at most 49 distinct cube labels with trace one, zero
slack and at most two nonzero unordered off-diagonal confusable pairs.
Record the three sums of their signed entries by Hamming distances 1,2,3.
Write D for the convex hull of these vectors. Aggregation eliminated
distance zero.

If $P\to Q$ then $0\in D$. Normalize nonzero aggregates by trace and
mix with trace weights. The three means vanish and mean slack tends to
zero. The family allowing arbitrary slack is compact by finite support
patterns and trace normalization. Its convex hull in four coordinates
including slack is compact. Nonnegative slack forces every positive
weight term in a limiting zero mixture to be saturated.

Conversely if $0\in D$, choose a mixture of at most four saturated
matrices by Carathéodory. Give each two places for its nonzero confusable
pairs, using empty places as needed. Split mass equally between both
left-right orders. Repeat this mixture in L layers. At each interface
match outgoing entries with incoming entries of opposite sign and equal
distance. Absolute contribution totals agree by symmetry of orders and
zero mean. Split weighted matrices to match magnitudes exactly. To
split an existing path copy its entire history with proportional weights,
preserving previous cancellations. Empty places end or begin paths.
Each layer keeps total trace one and no branching is required.

Identify matched pairs with all other new vertices fresh. Coordinate
permutation and separate cycle reflections and translations align any
ordered confusable pair to another of the same distance. Apply this to
the new bag. Occupied places in one bag are distinct, so no pair passes
through both interfaces. Single vertices may persist. Join co-occurring
vertices with distinguishable labels. Cancel unmatched entries a at the
two outer boundaries with rank-one PSD corrections having diagonals
$|a|$ and off-diagonal $-a$ on their endpoints. Extra trace is at most
two by PSD and the layer masses. All forbidden entries cancel and the
objective is at least LQ by zero original slack and PSD corrections.
Normalization gives $P\ge LQ/(L+2)$. Disconnected paths concatenate
with empty intersections.

To realize this cut, give each non-co-occurring pair a prefix coordinate
with 0 and 2 at its endpoints and 1 elsewhere. Use the assigned current
triples and append distinct identifiers over 0 and 2, padding to whole
triples. This realizes one cut with no useful rate guarantee.

Thus uniform loss is equivalent to strict linear separation of the three
sums from zero (vacuous for an empty family). Bounded bag count already
gives uniform loss by compactness of the aggregate systems with finitely
many surviving cut patterns and the sink argument. For unbounded lengths
membership is open. A uniform loss would still need a positive density
of eligible steps on arbitrary near-endpoint codes. The same pentagon
and general-graph limitations as in the cube proof apply.
