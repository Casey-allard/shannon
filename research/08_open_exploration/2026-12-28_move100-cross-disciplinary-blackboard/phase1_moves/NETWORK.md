# Two outputs per board in two sparse families

[Joint encoding](MELODY.md#what-can-be-shared-between-phrases) · [Pair obstruction](MIXING.md) · [Verifier](../checks/network.py) · [Overlap and triangle test](OVERLAP.md)

Write $D=\{(a,b)\in\mathbb F_7^2: |a|\le2,\ |a|+|b|\le3\}$ with circular distance. Use all $m$ input boards. A two-input affine output is an edge with a nonzero form on each endpoint. Its difference is the sum of the two evaluations. A unary output is a terminal at one vertex. Constants can be dropped. To be valid, every nonzero assignment from $D^m$ must give some output outside the ternary set $J=\{0,\pm1\}$.

B111 excludes a positive density of repeated affine pairs at the target. Here edges may touch many different neighbors. We prove that two independent restrictions each force asymptotic cost at least **two outputs per board**, above the required $\rho=3\log7/\log T-3<1.8678$.

* At each board use at most two distinct incidence forms up to sign, with no restriction on cycles.
* Let the girth of the simple graph tend to infinity, with no restriction on the local forms.

The bounds allow $o(m)$ additional arbitrary outputs, including dense nonlinear repairs. The matching construction below satisfies both restrictions. Neither is assumed for general codes.

## Signed values at one board

Call a list locally separating if every nonzero member of $D$ is sent outside $J$ by at least one form. Use a three-symbol alphabet of signs. Sign zero requires evaluation zero, positive requires 2 or 3, negative requires $-2$ or $-3$. Opposite nonzero signs always add into $J$.

A board supplies two independent signs if its incidences can be assigned to two nonempty groups with fixed individual sign reversals, such that **all nine sign pairs** can be realized by board differences in $D$. The zero pair uses the zero difference. An incidence can also be held at zero. A board can instead supply just one sign if some nonzero difference gives all evaluations in $\{0,\pm2,\pm3\}$ and at least one nonzero. Use this difference and its negative, holding zero evaluations inactive. We may always choose no signs and fix the board to zero.

For every locally separating pair of forms the two-sign test passes. Repetitions and individual sign reversals preserve the test. The checker enumerates unordered sets of forms up to sign with exactly two projective directions. It fixes the groups by direction and tries all individual sign reversals. The following are counts of sufficient local configurations.

| Distinct forms up to sign | Locally separating on two directions | Two signs verified |
|---|---:|---:|
| 2 | 12 | 12 |
| 3 | 273 | 70 |
| 4 | 343 | 13 |

Over **all** directions, every one of the 892 locally separating triples supplies at least one sign. So do 8225 of 8367 locally separating four-element sets.

## Counting signs globally

Suppose the chosen board types supply $n$ independent signs in total. Make one vertex per sign. An output using two active incidences joins their sign vertices, a single active incidence gives a terminal, and an entirely inactive output may be ignored. Keep parallel edges. If there are $k$ affine outputs, at least $n-k$ components are trees without terminals. Indeed every other connected component costs at least as many outputs as vertices.

Choose one such tree. Starting from either sign at its root, assign signs along its edges so the evaluations are opposite after their fixed reversals. Set all signs outside the tree to zero. Even if both signs of a board lie in the tree, the local realization property provides the required difference. Every output is ternary and at least one board changes. Thus **$k\ge n$** for a valid encoder without repairs.

For $q$ arbitrary additional outputs, let $\tau$ count terminal-free trees. Join two such trees if they share a board. This graph has at most $m$ edges since each board supplies at most two signs. It has an independent set of size at least $\tau^2/(\tau+2m)$ by taking vertices earlier than all their neighbors in random order and applying Cauchy–Schwarz. Toggle each selected tree's realization independently against zero. Their boards are disjoint and each affine output sees active signs from at most one selected tree. Therefore all pairs of the resulting inputs conflict on every board and affine output. The repair letters must themselves separate the entire binary cube. Consequently
$$q\log T\ \ge\ \frac{\tau^2}{\tau+2m}\log 2$$
for $\tau>0$. For $q=o(m)$ this gives $k\ge n-o(m)$.

Only $o(m)$ boards can fail local separation when $k=O(m)$ and $q=o(m)$. Otherwise the graph induced by those boards has an independent set of linear size by the same estimate with at most $k$ edges. Toggle one locally missed difference at each of those boards to get another binary cube. Thus if all but $o(m)$ boards have at most two forms up to sign, $k\ge2m-o(m)$. More generally if $m_i$ boards supply $i$ signs under the chosen tests, a target network must satisfy
$$2m_0+m_1\ \ge\ (2-\rho)m-o(m).$$
For example, with at most three forms per board, at least $(2-\rho)m-o(m)$ boards must use triples that do not pass the two-sign test.

## A different proof on graphs without short cycles

Assume a simple graph, with $h$ edges and $a$ terminals, $k=h+a$. A retained incidence at a vertex is private if some nonzero board difference is nonternary there and ternary on all its other retained incidences. A separating list with $r$ incidences and $p$ private ones satisfies
$$r+p\ge4.$$
Only $r\le3$ needs checking. One form never separates, both members of a separating pair are private, and every separating triple has a private incidence. The verifier checks all multisets from 24 forms up to sign, including repetitions.

Initially retain all incidences. Each round send a claim along every private retained edge from its private endpoint. For the next round discard the opposite incidence. Terminals always remain. Assume girth greater than $2L+1$. For a valid encoder without repairs, through round $L$ no edge receives opposite claims, and through the start of round $L+1$ every retained list separates.

Here is the reason. To realize a claim sent at round $j$, choose its witness at the sending vertex. At an edge previously discarded there, do nothing on the far side if the witness already gives a ternary value. Otherwise realize the earlier claim from the far side, choosing the sign to cancel into $J$. Recurse with strictly decreasing claim times. This builds a solution on one side of the claimed edge to depth at most $j-1$, with that edge the only possible violation. Two opposite claims combine by the same sign choice. A locally missed difference at the start of round $j$ extends similarly with no violating edge. In either case the support lies in a tree neighborhood. For a missed difference the radius is at most $L$. For two claims the two depths are at most $L-1$ from the ends of a single edge. Any identification or extra edge would create a cycle of length at most $2L+1$. All boundary evaluations were tested against zero. Thus either event contradicts validity. Claims persist since discarding other incidences keeps a private witness valid, and an opposite claim is impossible.

Let $P_j$ count claimed edges after round $j$, $P_0=0$. In round $j$ the sum of $r$ is $2h+a-P_{j-1}$ and the sum of $p$ is at most $P_j+a$. Summing gives $4Lm\le2Lk+P_L$. At the next start every vertex still needs at least two incidences, hence $P_L\le2h+a-2m$. Together
$$\boxed{(4L+2)m\le(2L+2)k-a.}$$
In particular girth greater than 15 forces $k/m\ge30/16=1.875$. This uses the extra final test of the retained lists.

## How many cycles are necessary?

Take a maximal vertex-disjoint family of cycles of length at most $2L+1$. Fix its $s$ vertices to zero and retain crossing edges as terminals. At least $s$ edges disappear. The residual girth bound gives
$$\#\text{cycles in the family}\ \ge\
\frac{(4L+2)m-(2L+2)k}{2L(2L+1)}.$$
No bound on vertex degrees is needed.

This inequality survives up to $o(m)$ additive loss for fixed $L$ with $q=o(m)$ arbitrary repairs and $k=O(m)$. In the residual graph first fix every vertex of degree above an arbitrary constant $B$ to zero, costing at most $2k/B$ vertices. Again retain crossing terminals. For fixed $B,L$ every contradiction in the claim proof gives a nonzero deviation of bounded support in a ball of radius at most $L$ satisfying all affine outputs. Take a maximal collection of such deviations with disjoint supports and no edges between supports. Their binary toggles require at least the collection size times $\log 2/\log T$ repair letters. Thus there are $o(m)$ selected deviations. Fix their supports and all their neighbors to zero, deleting $o(m)$ vertices. If the remaining graph admitted another such deviation it would extend by zeros and contradict maximality. The count now applies. Divide by $m$, take the limit and then send $B$ to infinity. This uses only the bounded-radius contradiction, not validity of the entire residual affine encoder.

At the target, for sufficiently large $m$ we therefore need more than $0.00054m$ disjoint cycles of length at most 15, and more than $0.0024m$ of length at most 27, possibly in different packings. When starting with repeated pairs, [B111](MIXING.md#network-consequence) permits treating all their outputs as $o(m)$ repairs at the target.

## Sharpness at cost two

Choose any desired girth $g$. Start with more vertices than the maximum size of a radius-$g$ ball in a degree-four graph. Give each initial board unary outputs $p=2b$ and $q=2a+b$. Add boards one at a time. Choose two earlier boards $x,y$ at distance greater than $g$ from each other, each used fewer than twice as an earlier neighbor. Such choices remain possible because each new board consumes two slots and creates two, so the number of boards with a free slot stays at least the initial count. Maximum degree stays at most four. For new board $v$ append
$$p_v+q_x,\qquad q_v+p_y.$$
A new cycle has length greater than $g$. On the first board with a nonzero difference the earlier contributions vanish, and $p,q$ separate by the local check. This is a valid encoder with $2m$ outputs, using only the two specified forms. Let the initial count grow with $g$ and take total size much larger, so the fraction of unary outputs tends to zero. The construction reaches the cost proved necessary in both restricted families. It does not improve the known lower bound.

[G54](../phase3_audit/G54.md) adds a minimum-degree-three reduction for fully affine encoders and a test for three active spokes.

**Next issue.** A sparse affine target must combine a positive density of short cycles with vertices that cannot be reduced to the two signs. [Repeated directed triangles](OVERLAP.md) fail a further test. The two requirements need not occur on the same vertices.
