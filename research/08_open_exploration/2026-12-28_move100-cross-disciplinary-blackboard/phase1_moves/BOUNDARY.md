# The original expansion constant suffices

**B165.** Every sequence with [B131 socket types](POOLS.md#wiring-and-sizes), $k/m\to\rho$, local convergence to trees and
$$
h(U)\le(1+1/34)|U|\qquad (|U|\le\tau m)
$$
for **any fixed** $\tau>0$ has physical independence fraction $\exp(-\Omega(m))$, uniformly over the choice of signs. This covers B131 with its original expansion and growing girth. Local convergence means that for each fixed radius all but $o(m)$ roots see trees.

[B164](THINNING.md) seeded every failed board before making patches. Even a very small fixed failure probability may exceed the available expansion radius. Here a failed board is added only upon contact with a patch boundary, where adding it costs no decrease in $h(U)-|U|$. We control the density of such additions on connected sets. [Exact arithmetic](../checks/connected_failures.py).

## Small messages

Use the [tree law](FLEXIBLE.md#tree-messages) throughout this section. Call a directed depth-$d$ message small if it contains fewer than five symbols. Let $S_d$ bound its probability over all permitted trees and orientations. The integer recursion supplies $S_5\le1/50000$. A child sending at least five symbols releases its row, since every translate of the three-element set $J$ meets its signed message. Thus a restricting triple needs two small children. A single restricting pair leaves at least five possible values on every other port by the [port check](../checks/flexible.py). A small outgoing message therefore needs a restricting triple or two restricting pairs.

Given the board value, the child rows are independent, and each row tilts independent child trees by at most $T<4$. With $t$ child triples the upper recurrence is
$$
S_{d+1}\le(4t+16\binom{4-t}2)S_d^2\le100 S_d^2,\qquad
S_{13}\le 1/(100\cdot500^{256}).
$$
Only the fixed depth-five input and the port check are imported from the message calculation.

## A connected set with many failures is rare

Root the incidence tree at a board. Call a board bad if some directed depth-16 message is nonfull. Test connected sets of $v$ boards containing the root, in a tree of depth at least $v+20$. Two boards are adjacent when sharing a row. An upward message points toward the parent row in this rooted tree.

Each bad board $b$ has a restricting row. On a triple both other boards send small depth-15 messages, at least one upward, including when one is a sibling. On an outgoing pair the other board sends a small upward message as well. Smaller depth preserves smallness since the actual assignment permits extension of any shallower witness. On an incoming pair the parent board sends a small downward message toward $b$. At most one other pair is incident there by the socket table. Therefore some other row is a restricting triple, giving an upward small depth-14 message on one of its other boards.

Thus every bad board points to an upward small depth-14 sender within two steps. Multiplicity is at most six. The sender's parent row gives at most two other boards, each with at most two pair children in the indirect case.

On the distinct senders use the forest of nearest strict marked ancestors. At least half have at most one child in this forest. A sender with no marked descendant supplies its own upward depth-13 small message. A sender with exactly one nearest marked descendant has two distinct children sending small depth-13 messages by the small-message rule. Choose one whose descendant subtree contains no mark. These choices have disjoint downward subtrees, since a choice above any other marked sender avoids that sender's branch.

If at least $v/22$ boards are bad, this gives $l=\lceil v/264\rceil$ disjoint witnesses within three steps of the set. For fixed such roots the joint probability is at most $(4S_{13})^l$. Remove their distinct parent row factors at cost at most $T$ each. The remaining forest is normalized by leaf integration, and the chosen descendant subtrees are independent with the prescribed tree law. This avoids conditioning on the values of siblings.

The board graph has degree at most ten, so depth-first walks count at most $100^v$ rooted connected sets. Each offers at most $1331v$ candidate witness roots. The probability of any such dense set at this size is at most
$$100^v\binom{1331v}l(4S_{13})^l
\le100^v(3\cdot1331\cdot264\cdot4 S_{13})^l<3^{-v}.$$

## Boundary closure

Suppose a subsequence has independent density $\exp(-o(m))$. Put $\sigma=1-32/34-1/22=5/374$. Choose a fixed $\lambda>0$ smaller than both $\tau/2$ and $1/(4\cdot11^{20})$. Choose an integer $K\ge20$ so $\sum_{v\ge K}3^{-v}<\sigma\lambda/100$. Apply [B164 thinning](THINNING.md#a-local-law-after-sparse-deletion) at depth $10K+20$.

Call roots contaminated if their tree is missing or hit by a deletion. Use all contaminated roots as mandatory seeds. Call a root exceptional if contaminated or belonging to a connected set of size $K$ through $10K$ with bad fraction at least $1/22$. Badness uses the local depth-16 test on the sampled assignment. For noncontaminated roots this entire event is measurable in the intact tree. Define badness arbitrarily where the local test is undefined. Every deleted row has all its incidences seeded.

For sufficiently small fixed deletion probability and then sufficiently large $m$, some sample has
* at least $m/2$ nonzero boards,
* at most $\sigma\lambda m/[8(33+K)]$ mandatory seeds,
* at most $\sigma\lambda m/4$ exceptional roots.

Indeed the expected contaminated fraction can be made arbitrarily small, the expected exceptional fraction at most $\sigma\lambda/50$ by the connected-set bound and local convergence, and expected nonzero fraction above $0.85$ by the tree marginal. Markov on the zero count, seed count and exceptional count gives simultaneous success, taking the expected seed count below a tenth of its allowance.

Allow as many extra seeds as the mandatory seed allowance. Starting with these $s$ seeds in total, mark boards by two rules.

1. As in [B162](INTERPOLATION.md#closure), add every outside path of at most 32 boards joining distinct touched rows with untouched interior rows.
2. Add any bad outside board on a touched row.

There is no triple completion. The outside boards of a partially hit row will each supply port zero, which works with either one or two marked incidences. The path rule gives an intersection-closed family by the same splitting proof as B162. The second rule is a fixed implication once the sample is chosen. Thus least closures exist.

At every prefix $U$ each connected component contains a seed. Root a spanning tree in each and peel deepest subtrees of size at least $K$. Each peeled piece has at most $1+10(K-1)$ boards, and fewer than $Ks$ boards remain if $s>0$. Each piece with bad fraction at least $1/22$ consists entirely of exceptional roots. Thus the number of bad additions is at most
$$|U|/22+\sigma\lambda m/4+Ks.$$
Each bad addition contributes at least one repeated hit, so it never decreases $h(U)-|U|$. Each path increases that surplus by at least one. Hence while $|U|\le\tau m$, at most $s+|U|/34$ paths have been added. Consequently
$$
\sigma |U|\le (33+K)s+\sigma\lambda m/4\le \sigma\lambda m/2.
$$
No addition of at most 32 boards can first cross $\lambda m$ for large $m$. This is the needed uniform small-closure estimate.

## Original conflicts and rank

Use the [same preselected port-zero witnesses](INTERPOLATION.md#one-local-rule-for-all-patches). Every outside neighbor of a touched row is good, so it can send zero toward that row. The witness writes only within 15 steps of the outside root, reading leaves through distance 16. A write meeting another witness's read connects their touched rows through at most $15+16+1=32$ outside boards. An edge between written boards also needs at most 32. Encountering an intermediate touched row forces the same contradiction by path splitting. Shared fixed leaves are harmless. Collisions within a branch or branches of the same row are excluded by the tree neighborhoods of unseeded roots. Every deleted row now vanishes identically.

At most $11^{20}|U|<m/2$ boards change, so the resulting difference is nonzero. Each board still depends only on membership bits within radius 19, with the sample fixed. The full marked set gives zero. The extra seed allowance is linear, so [triangular interpolation and the two rank arguments](INTERPOLATION.md#interpolation-at-the-missing-point) give the contradiction.

**Scope.** Independent Codex review checked the upward witnesses, forest integration, connected partition, closure accounting and patch lengths. The exact arithmetic uses the rational tree certificate. This written result rules out the original expanding B131 route, including sublinear repairs or arbitrary physical selections at subexponential loss. It leaves wirings lacking the expansion radius and other encoder designs open. The pentagon controls have no such five-port recursion, and the argument supplies no graph functional for G27.
