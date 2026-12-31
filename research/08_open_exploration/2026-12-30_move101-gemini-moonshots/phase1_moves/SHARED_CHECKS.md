# Phase checks that can actually separate two fibers

G289 suggested varying the phase checks between vertices of the
[degree 26 quotient](../../../../docs/MATHEMATICAL_ATLAS.md).
The [quotient degree test](../../2026-12-28_move100-cross-disciplinary-blackboard/G93.md)
counts neighboring labels. Here the missing assumption is that
a check available at one endpoint can exclude the other endpoint's
entire phase fiber. We allow co-designed supports and checks.

Use $v=(1,2,3)$ over $\mathbb F_7$. Every nonzero multiple has a
coordinate of cyclic magnitude three. Thus no two ternary vectors
differ by a nonzero multiple, and the 27 ternary vectors project
injectively to the quotient by the line. Choose one representative
per coset. In m triples, each pair of distinct quotient labels u,w
whose difference is in the projected ternary box has exactly one
forbidden phase difference $b_{uw}\in\mathbb F_7^m$. This follows
by subtracting the representatives from the unique ternary lift.
Within each label all distinct phases separate.

Give each occupied label u an affine phase fiber
$x_u+L_u^\perp$, where $L_u$ is a space of checks of rank $r_u$.
For any subspaces $K_u\subseteq L_u$ form a graph H on the occupied
labels. Include a quotient edge uw exactly when
$$
 \ell\cdot(x_u-x_w-b_{uw})=0\quad
 \text{for every }\ell\in K_u\cap K_w.
$$
The enlarged fibers $x_u+K_u^\perp$ conflict exactly on H, since
$K_u^\perp+K_w^\perp=(K_u\cap K_w)^\perp$.
In particular the original code is separated iff H is empty for
$K_u=L_u$. Disjoint row spaces cannot protect an edge by changing
offsets.

Let $M=\sum_u 7^{m-r_u}$, $p_u=7^{m-r_u}/M$ and
$D=\log(T^{3m}/M)$. For **every** choice of retained spaces,
$$
 \sum_u p_u\frac{7^{r_u-\dim K_u}}{1+\deg_H(u)}\le e^D.
$$
Indeed retain each vertex earlier than all its neighbors in a
uniform random ordering. These vertices are independent, so the
enlarged fibers there have total size at most $T^{3m}$.
Taking expectation proves the inequality.

For a separated input choose **any** single distinguishing shared
check per quotient edge. At each vertex keep just the span of all
chosen incident checks. H is empty. Thus if $D=o(m)$ the fraction
of word mass saving at least $\epsilon m$ checks is at most
$\exp(D-\epsilon m\log 7)$. Even allowing residual degrees
$\exp(o(m))$ on the saving vertices changes only the subexponential
factor. This tests a proposed construction before enumerating phases.
It gives no general strictness statement, since full-rank incident
spans are possible. A construction needs the simultaneous edge
conditions with $\sum_u 7^{m-r_u}=T^{3m}\exp(-o(m))$.
