# Joint assignments below the layer scale

[B166](PORT_DOMAINS.md) retained only one-board projections. Allow the full relation on each tested set and require equality of projections on all overlaps. There are [G79 cascades](../G79.md#a-cascade-with-the-exact-b131-socket-counts) that pass this stronger nonzero test up to a fixed positive fraction of a layer, for all signs. Even the expanding class excluded by B165 admits such families through linear width. These are sets of assignments. No probability distribution with the given supports or global extension is asserted.

## A different closure

On a collection of boards with pair and triple rows let $h(U)$ count repeated hits as in B165. Assume
$$h(U)\le 9|U|/8\qquad (|U|\le H).$$
Pin an arbitrary set $P$ of $p$ boards to zero, including all boards involved in repeated incidences within a row. Put $q=\lfloor H/25\rfloor-p$ and suppose $q\ge1$.

For $|S|\le q$, let $C(S)$ be the largest maximizer of
$$f(U)=h(U)-5|U|/4,\qquad S\cup P\subseteq U,\quad |U|\le H.$$
Every maximizer has size at most $10|S\cup P|$ by comparing with $S\cup P$. Each row contributes the positive part of its hit count minus one to $h$, a supermodular function by increasing increments. Thus for nested requests the intersection and union of their maximizers are again maximizers for the smaller and larger requests respectively. Indeed both fit in the budget since the sum of sizes is at most $20H/25$. This proves existence, uniqueness and monotonicity of the largest maximizers.

If $C=C(S)\subseteq C'=C(S')$ for nested requests, every feasible assignment on $C$ extends to $C'$. Here feasibility checks all rows wholly inside the set plus the pins. For any nonempty $Q\subseteq C'\setminus C$, the newly internal rows in $C\cup Q$ contribute at least half their total incidence count on $Q$ to $h(C\cup Q)-h(C)$. Rows meeting $C$ contribute their full new count, and the others have size at least two. If each board of $Q$ had at least three such incidences, we would exceed $5|Q|/4$, contrary to maximality. Remove a board of degree at most two and its newly internal incident rows, then repeat. Reinsert in reverse order. The [two-port check](../checks/port_domains.py) satisfies both constraints at arbitrary offsets. Repeated incidences only involve pins.

Let $D_S$ be the projection to $S$ of the feasible assignments on $C(S)$. Zero belongs to all these sets. By the extension just proved $D_{S'}$ projects exactly onto $D_S$ for every inclusion, so any two sets give identical projections on their intersection. Every tuple satisfies its internal rows. Consequently any sequence of exact consistency operations on at most $q$ boards at once, using joins of available relations followed by projection, preserves this family. This includes an adaptive game of forgetting boards and introducing new ones with at most $q$ simultaneously retained.

## Many choices really remain

Fix any solution on $C=C(S)$ and add a requested board $x$ outside it with $|S|<q$. At most one new row is internal in $C\cup\{x\}$ since $\Delta h<5/4$ by largest maximality. Prescribe any value satisfying that row, or any of the 27 values if there is none. The other new boards can still be peeled. Otherwise discard components not containing $x$ by the preceding argument. In a stuck component of $v\ge2$ new boards containing $x$, all others have degree at least three and $x$ at least one. Thus
$$
(3v-2)/2\le\Delta h<5v/4.
$$
This excludes $v\ge4$ and integrality excludes $v=3$. For $v=2$ the nonroot needs three distinct rows, each contributing at least one repeat, also impossible. A lone $x$ was already handled. The strict inequality follows because a larger feasible maximizer containing $C$ would contradict the choice of $C$.

At $S=\varnothing$ start with zero on $C$. At most $6|C|\le60p$ boards lie inside or have a new internal row. Every other singleton has all 27 choices. More generally, within any set $Y$ of at most $q$ boards, successively request boards with no new internal row outside the current closure. After $j$ requests at most $60(p+j)$ boards are excluded. Hence $D_Y$ has at least
$$27^{\max(0,\lceil |Y|/60-p\rceil)}$$
tuples, by extending each choice and finally requesting all of $Y$. The greedy order depends only on the incidence graph.

## The G79 wiring at layer scale

Use $l=15n^2$ and layer scale $W=n^3$ as in [G79](../G79.md#a-cascade-with-the-exact-b131-socket-counts). The total number of boards is $O(n^4)$. Work on the main chains before repairing any repeated incidences. Condition on all internal U-to-V permutations and all assignments to slot classes. Those internal rows consist of cycles with V leaves and at least $l$ U boards per cycle. All remaining nonempty matching classes have size $\Omega(W)$ since both long and short proportions stay bounded away from zero. Use the independent uniform matchings in those classes.

With probability tending to one $h(U)\le9|U|/8$ for every set of size at most $cW$, for some fixed $c>0$. It suffices to count connected sets of $s$ boards because repeated hits add across components. Form their $j$ internal components using only U-to-V rows, including isolated boards. The internal repeat count is $s-j+z$ with $z\le s/l$ complete cycles.

Encode a spanning tree on the selected boards containing a spanning tree of each internal component. Use a root and depth-first traversal with each forward step giving the port and destination slot in the row. There are at most $m C^s$ descriptions for an absolute constant $C$. For each fixed description expose matches as needed. An external tree step reveals the parent's row if unknown, then the destination slot. The latter is a fresh socket assignment landing at a new selected board or the description is invalid. Only sockets used by traversal have been exposed, all belonging to discovered boards. This gives one forced repeat per external tree edge, hence $j-1$ forced repeats. Two children in one triple are allowed. A new parent match hitting any already exposed row costs conditional probability $O(s/W)$. The same holds when exposing all remaining selected sockets at the end. These estimates use at most $5s$ exposures and no conditioning on the final set being connected or satisfying the desired count.

Apart from forced repeats, a violation needs more than $1+s/8-z$ further hits, hence at least $\max(2,1+s/9)$ for sufficiently large $l$. Sum over positions of the hits, absorbing the position count into the constant. The probability is at most
$$
\sum_{1\le s\le cW}m C_1^s(C_2s/W)^{\max(2,1+s/9)}=o(1).
$$
For example up to $\sqrt W$ use $O(m/W^2)$ for each of the first 36 fixed sizes and a geometric bound with ratio $C_1(C_2/\sqrt W)^{1/9}$ thereafter. Above $\sqrt W$ choose $c$ so the geometric ratio is below one half.

Local convergence can be imposed simultaneously. The expected number of repeated incidences on main chains is $O(m/W)$ since internal rows have distinct positions. Repair long-V downward coincidences as in G79. Pin the boards involved in any original repeats and both boards of every swap, at cost $O(n^2)=o(W)$ with high probability. On these domains the swapped contributions are zero. When a row is internal on a tested set only after a swap, extend the test tuple on its pre-swap closure, which already includes all pinned boards. Thus it satisfies the changed row as well. The argument uses pre-swap expansion only. On disconnected leftover sheets use zero throughout, losing at most $O(W)=o(m)$ boards in the singleton conclusion.

So the cascade can coexist with consistent joint relations of width $\Omega(W)=\Omega(m^{3/4})$, including arbitrary additional $o(W)$ zero pins. Pinning an entire initial layer need not fit this budget. In contrast, directly under B165 with growing girth we may take $H=\lfloor\tau m\rfloor$ and $p=o(m)$. There exponential loss is proved despite linear-width consistency. The inference from consistent local nonzero choices to a rate remains unjustified. The two-port hypothesis is specific to this encoder, with no universal claim about pentagon codes or G27. Independent review checked the closure, rooted peeling and traversal count.
