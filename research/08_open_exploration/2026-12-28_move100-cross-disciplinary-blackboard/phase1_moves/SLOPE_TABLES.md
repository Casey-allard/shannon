# One-letter tables for the entropy slope

Use [SHORTEST](SHORTEST.md) with $0.64\le b<\beta$.
Call a probability vector y admissible when its entries are at least
0.01 and $\sum_j a_y(j)\ge2$, where
$a_y(j)=(6\sqrt{y_j y_{j+1}})^b/3$.
This is a compact convex domain since geometric mean is concave
and the power is increasing concave. It includes uniform y.

For a nonempty finite simple graph H use [FLOW_PRICE](FLOW_PRICE.md)
tables E separated in $H\boxtimes C_7\boxtimes\overline H$.
Write $M(E,y)_{ij}=\sum_{(i,x,j)\in E} a_y(x)$.
Use one common y per step across the entire table. Permit a
different table and y at every step. Let STAB denote the convex
hull of independent indicators and QSTAB the nonnegative vectors
with sum at most one on each clique.

**Theorem.** The inequality $g\le be$ at all lengths is equivalent
to existence, for each H, of a compact convex downward closed
(in the positive orthant) set
$$
 \mathrm{STAB}(H)\subseteq K_H\subseteq\mathrm{QSTAB}(H),
 \qquad M(E,y) K_H\subseteq K_H
$$
for all tables and admissible y. It suffices to handle H equal to
the disjoint union of the word graphs of lengths 0 through d, for
every d. There is no overhead in the test for failure.

**Forward proof.** Start with the column indicator of any
independent set I of H. Apply any product $M_1\cdots M_n$ to it.
Read the resulting sum on any clique Q of H. This is the total
weight of paths from Q ending in I. Two distinct such paths must
have separated letter strings. Indeed if the letters stay confusable,
distinct adjacent states must go to distinct adjacent states by
the table rule. The same holds from an equal state at the first
different transition. Hence the paths cannot end in I. Thus the
sum counts an actual separated code without multiplicity. It is at
most one by the geometric variational formula. Take the closed
downward convex hull of all reachable columns including empty
products. It lies in QSTAB, contains STAB and is invariant by
nonnegativity and continuity. This construction gives the smallest
possible such set. Any finite path sum above one gives a physical
code with $F_b\ge\log(\mathrm{sum})>0$ by normalizing path weights.
Repeating the code adds its surplus without transmission of states.

**Reverse proof.** Given a violation choose a shortest maximizing
witness. Its marginals are admissible by SHORTEST. On the indicated
disjoint union with $d=n$, use one table per level taking each
prefix to its one-letter extensions in the code and emitting the
appended letter. This is legal since confusable source prefixes
with confusable letters give confusable extensions, distinct for
different entries. Start at the empty word and end in the independent
set of full codewords. The sum equals $e^{F_b}>1$, impossible for
an invariant set. In particular, excluding very biased y from **all**
tables is valid even though individual codes can have such marginals.

**Local verification.** For a candidate body, a nonnegative linear
functional w with $\sup_{r\in K_H}w^\top r\le1$ and a column
$r\in K_H$, test
$$
 \max_y\sum_{(i,x,j)\in E} w_i r_j a_y(x)\le1 .
$$
These tests suffice by convex separation and downward closure.
For a polytope only vertex columns and upper facets are needed.
The displayed maximization is concave in y on the admissible
domain. A supporting tangent at any positive y gives an upper
certificate if its linear maximum there is at most one.

**Construction.** Even an arbitrary nonnegative product P of
these tables with spectral radius above one suffices. For an
$h$-state graph, some entry of $P^k$ is at least $\rho(P)^k/h$
by the maximum row sum bound. Both endpoints can be singletons.
Thus for a product of length d the achievable surplus per letter
approaches at least $\log\rho(P)/d$. For uniform y the weights
are constant $[3(7/6)^b]^{-1}$ so this directly yields ordinary
rate at least $3(7/6)^b\rho(P)^{1/d}$. For general y a positive
surplus gives a slope witness. Obtaining one for b arbitrarily
close to the critical exponent suffices by SHORTEST and G271.

Unlike the unweighted flow formula, averaging over states does
not allow independent choices of y on different rows. The need
for a shared output marginal is why the entire evolving column
is retained. The reachable hull is defined through unbounded
products. Constructing a uniform invariant family for one b below
the critical exponent, or violating invariance up to that exponent,
remains open.

## Exact control at the critical exponent

At $b=\beta$ the theta bodies themselves work on every H.
Use squared handle projections on unit rays orthogonal at edges.
This compact convex set contains STAB and lies in QSTAB by Bessel.
Direct sums give convexity, private extra dimensions decrease
individual projections, and Gram matrices give compactness.

By AM-GM and G271 (2), the one-site weighted theta maximum for a
is at most $6^\beta 6^{1-\beta}/6=1$. The weighted dual in G271
therefore supplies unit letter rays $u_x$ orthogonal on distinct
nonneighbors with handle projections $\sqrt{a_y(x)}$ (pad the
diagonal to one, then realize the dominating rank-one matrix by
a unit handle). Take rays $v_j$ realizing any column r of the
theta body of H. For each i use the span of
$u_x\otimes v_j$ for entries $(i,x,j)$. Within a row these
vectors are orthonormal, and spans at adjacent rows are orthogonal,
in both cases by table legality. The product handle's squared
projection on each span is precisely $(Mr)_i$. Take the normalized
projected handle as its new ray, using private dimensions for zeros.

For $b<\beta$ these very bodies fail. Take H to be a disjoint
union of one source and a seven-cycle. From the source emit x
and move to vertex x of the cycle for every x. This table is legal.
With uniform y and the uniform theta column on the cycle the
source receives $T/[3(7/6)^b]>1$. Consequently any improvement
must change the bodies. A failure with this column alone says
nothing about attainability from independent indicators.
