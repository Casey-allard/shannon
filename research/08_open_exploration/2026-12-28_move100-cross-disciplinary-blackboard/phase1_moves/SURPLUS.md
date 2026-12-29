# Signed cycles force exponentially many mutually confusable inputs

[Forest barrier](FOREST.md) · [Question](../G59.md) · [Exact finite checks](../checks/surplus.py) · [Board conventions](RESIDUAL.md)

B121 defeats fixed board deletions. We compare many assignments on an extensive subgraph. B112 assumed pair outputs or restricted forms. Here an output may read three boards, with independent incidence signs. This is a restriction on encoders. Unrestricted bounds are unchanged.

## Statement

On $m$ input boards with closed differences $D$ as in B117 append affine letters of width at most three, with bounded board degrees and bipartite incidence girth tending to infinity.

At each of any subset of boards choose a nonzero $x_i\in D$ giving exactly **two** evaluations outside $J=\{0,\pm1\}$. Call them hard and other nonzero evaluations soft. Draw one edge per chosen board between its two hard output rows. Write $E,V$ for the edge and incident vertex counts.

**Theorem.** If $E-V\ge\delta m$ for fixed $\delta>0$, the graph of inputs still confusable after these outputs contains a clique of size $\exp(\Omega(m))$. Thus for a valid code on a subset $U$ of inputs with $r$ additional arbitrary letters,
$$
 \frac{|U|}{49^m}\le T^r\exp(-\Omega(m)).
$$
Translate the clique uniformly through the board group. All translates remain cliques by affinity. Each intersection with $U$ must be separated by the extra letters, so has size at most $T^r$. Average the intersections. Sublinear repairs and subexponential losses of input density together cannot suffice.

## Application to five layers

Give every board the forms $22,25,31,36,13$ of [B121](FOREST.md), each up to sign. Within each layer partition the boards arbitrarily into pairs and triples and sum each group. Write $k_j$ for the number of groups in layer $j$. Two choices give these absolute values.

| Difference | 22 | 25 | 31 | 36 | 13 |
|---|---:|---:|---:|---:|---:|
| $(1,2)$ | 1 | 2 | 2 | 1 | 0 |
| $(2,-1)$ | 2 | 1 | 2 | 0 | 1 |

With either choice $E=m$, and $V=k_2+k_3$ or $k_1+k_3$. For valid encoders with sublinear repairs and input density $\exp(-o(m))$, both sums are at least $m-o(m)$. Since $k_j\le m/2$, the first three layers are asymptotically all pairs. The last two have at least $m/3$ groups each. Consequently
$$
 \boxed{\sum_j k_j\ge (13/6-o(1))m.}
$$
This exceeds the target $\rho m\approx1.86777m$. It covers all rewirings within layers and sign flips preserving high girth. At $\sum k_j\le1.87m$, already $E-V\ge0.13m$ for the first choice. Arbitrary mixtures of forms in a row need separate analysis.

## Extracting a subgraph without interfering evaluations

Declare two distinct edges incompatible if their boards meet in a row and at least one contributes a soft evaluation there. At most $Cm$ incompatible pairs occur, with $C$ twice the maximum number of soft incidences per chosen board. For the layered first choice $C=2$ suffices by counting pairs in the two soft layers.

Peel vertices of degree at most one and remove isolated cycles. Neither decreases excess. Suppress degree-two paths. If a path contains more than $K$ original edges, delete it and repeat peeling and suppression. Each such deletion decreases excess by at most one and consumes more than $K$ fresh edges. Choose $K>1/\delta$. The resulting cubic graph has $n\ge2(\delta-1/K)m$ vertices, with each compressed edge representing at most $K$ original edges. Its girth tends to infinity. No incompatibility lies on one compressed edge. Two incompatible retained candidates must project to compressed edges at distance tending to infinity. Otherwise a bounded hard path and the incidences through their common row give a bounded cycle in the incidence graph. Even when the common row lies on the hard path, a soft incidence closes a cycle since it is not a hard incidence there.

Open compressed edges independently with probability $p=1/(2-q)$ for a small fixed $q>0$. Let $q_0=1$ and $q_{j+1}=p(2q_j-q_j^2)$. This is the chance of an open path of length $j+1$ starting down a specified edge on a tree. It decreases to $q$. Retain an open edge when both endpoints have another open arm of length $L$ avoiding that edge. For fixed $L\ge1$ and sufficiently large girth the retention probability is
$$s_L=p(2q_L-q_L^2)^2.$$
An incident vertex must have at least two length-$L$ arms, so its probability is at most $f_L=3q_L^2-2q_L^3$. Incompatible paths have independent retention events by distance. Delete one retained edge from each surviving incompatible pair as needed. The expected excess is at least
$$n(3s_L/2-f_L)-Cm s_L^2.$$
As $L$ increases, $s_L\to q^2(2-q)$ and $3s_L/2-f_L\to q^3/2$. The cost is order $mq^4$. First choose $q$ small, then $L$ large but fixed. Some outcome has linear excess. Expand paths back, preserving excess. For example with $\delta=0.13,C=2,K=32,q=1/100,L=2000$ the checker gives excess greater than $10^{-8}m$ once the tree and distance requirements hold.

## From excess to a clique

Peel again and discard isolated cycles. Keep the original degree-two vertices. Let $a$ be the number of degree-three vertices, twice the remaining excess. At each degree-three vertex pair two incident edges in one of three ways, leaving one loose end. At degree two pair both. The resulting trails consist of $a/2$ paths and possibly some closed trails. Each closed trail is a simple cycle because there is at most one transition per vertex. Each touches a cubic vertex, since isolated cycles were discarded. Switching the pair there to use the loose end splices the cycle into a path. No new closed trail is created.

With original hard girth $g\to\infty$ this takes at most $m/g$ switches. Hence there are at least
$$
 3^a\bigg/\sum_{j\le m/g}\binom aj2^j=3^a\exp(-o(m))
$$
pairings without closed trails, by the ball size in the space of pairings.

Give each edge a sign $\sigma_i$. At an endpoint multiply by the sign of its evaluation on $x_i$ in the representatives $\pm2,\pm3$. Require the two resulting signs at each paired transition to be opposite. Each path has two choices of starting sign and propagates uniquely. A resulting sign assignment is counted at most $2^a$ times since a cubic vertex has only two opposite pairs. Retain assignments with the same vector of majority signs at cubic vertices, losing at most another $2^a$. At least
$$
 (3\sqrt2/4)^a\exp(-o(m))
$$
distinct assignments remain. The base exceeds one.

Map positive edge signs to board input $x_i$ and negative ones to zero. All unused boards are zero. Differences lie in $D$. At a hard vertex two assignments have the same number of positive endpoint signs. Either nothing changes or exactly two opposite changes occur. Their signed magnitudes differ by at most one, so the row difference lies in $J$. A row containing an active soft evaluation has no other active nonzero contribution by construction. This proves the clique claim.

## Boundary of the argument

For arbitrary wiring of the same five forms, the table exhausts two-hard choices up to negation. Equivalently maximize over output sets $R$ the number of boards whose third row and at least one of their first two rows belong to $R$, minus $|R|$. A linear positive maximum suffices by choosing one eligible edge per board. Conversely every selection is bounded by its incident row set in this maximization.

A third form alone among first-three forms in each of its rows defeats this count. Start with $m$ triples of types $(3,4,5)$ and group ports 1 and 2 separately into triples. Replace $2p$ of the former triples by $p$ copies each of $(3,4),(3,5),(4,5)$, with $m$ a multiple of three. This gives $5m/3+p$ rows and can approach the target. Match sockets of each type to boards bijectively, using distinct boards in each row (for example arrange the 345 triples by cyclic offsets 0,1,2 and re-pair consecutive triples by matching 3 of the first with 4 of the first, 3 of the second with 5 of the second, and the leftovers). Arbitrarily high girth follows by the [finite covers](REGULAR.md#forcing-arbitrary-finite-support-tests-to-pass), applied componentwise. Every chosen edge now has a distinct leaf at its third port. This only defeats this count. Validity remains to be tested by another mechanism.

## Transfer to nonlinear rules and approximation

The argument also applies to outputs formed by summing arbitrary one-board functions modulo seven, under the following condition. For each chosen board fix a pair of distinct adjacent inputs and use the function increments between them in place of the evaluations. Two hard increments and the same excess condition give the clique on the full domain. The proof only uses the two possible inputs on each board. This version alone excludes sublinear repairs on the **full** domain.

For the density bound, it suffices that each chosen board admit a permutation of its symbols sending every symbol to a distinct adjacent symbol with the same two hard positions and fixed signs there. Magnitudes may vary. Soft positions must lie in a fixed bounded list used to declare incompatibilities. Build the graph, thin it and select the common majority family once. Sample the starting symbol uniformly and independently on each board. Apply its permutation for a positive sign and keep the starting symbol otherwise. All clique members are marginally uniform, and differences within that clique use the same increment at each board. The averaging proof follows. Translation by $x_i$ is the affine case.

Finally let an arbitrary encoder on $U$ differ from the predicted sparse outputs in at most $h$ positions per input, with $r$ unrestricted additional letters. Partition $U$ by the error vector modulo seven. For each fixed error, translation preserves confusability. Thus if the sparse prediction has $k=O(m)$ letters the density bound gains at most a factor
$$\sum_{j=0}^{h}\binom{k}{j}6^j.$$
For $h=o(m)$ this is $\exp(o(m))$, so the obstruction survives, even allowing a choice among $\exp(o(m))$ such predictions with uniform degree, girth and excess guarantees. The calculation also allows a sufficiently small positive error fraction by continuity.

## How much girth is needed?

The conclusion extends to bounded degree sequences where for each fixed length only $o(m)$ boards belong to cycles of that length. Choose a length tending to infinity sufficiently slowly so the union up to that length still uses $o(m)$ boards. Fix those boards to zero for the clique construction. Removing them from the edge choices costs at most $o(m)$ excess. The remaining incidence graph has growing girth. The averaging step may still translate or sample the discarded boards as constant inputs across the clique.

Consequently any successful five-layer sequence at the target with sublinear repairs and subexponential input loss must have a positive fraction of boards in cycles up to some fixed length. Otherwise a diagonal subsequence would satisfy the preceding hypothesis.
