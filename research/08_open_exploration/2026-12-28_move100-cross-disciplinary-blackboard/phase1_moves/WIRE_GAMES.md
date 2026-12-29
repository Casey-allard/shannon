# Unrestricted subsets of wired messages

[Projection ranks](TRANSVERSAL.md) excluded uniformly branching encoders. Allow **any** subset of messages on a wiring with one $G$ and one $H$ occurrence per variable. Write $m$ for the number of variables and $n$ for the number of rows. This retains the wiring assumption but removes all rank conditions.

## Fixed points as a loss factor

Make each variable an edge between its rows. Orient each edge arbitrarily, and choose a binary palette whose two values are adjacent at its head slot, for instance 0 and 1 at $G$, or 0 and 2 at $H$. At each vertex let the outgoing bit vector be an arbitrary function of its incoming bits. If these simultaneous equations admit $N$ global assignments, every independent message subset $C$ satisfies
$$
 |C|\le 7^m/N.
$$
Indeed two different solutions are confusable in every row. A changed incoming bit gives strict adjacency, and no incoming change forces identical outgoing bits. The solutions therefore form a clique. So does every translate in the message group, giving the bound by averaging. This is a [guessing number](https://arxiv.org/abs/1010.2619) problem on the directed line graph. Large directed girth alone need not suppress guessing numbers in general digraphs. That literature does not supply a uniform lower bound for these particular line graphs.

Every pair of messages can be included in some product of such two-element palettes, orienting each changed edge toward its unique adjacent end. Thus testing all palette restrictions is exact for independence. On a fixed palette the forbidden pairs are exactly those simultaneously realizable as fixed points of some local functions, since equal incoming vectors must then give equal outgoing vectors. Bounding a single clique size need not recover the entire test.

## An undirected cycle costs at least four

Choose any edge-disjoint cycles, allowing shared vertices. Use a separate four-valued parameter per cycle. Traverse each cycle and use the identity on $0,1,2,3$ when the arrival slot is $G$, otherwise use the permutation $(2,0,3,1)$ in image order. The permutation sends the three edges of the induced four-vertex path to its three nonedges. Thus for a change of parameter by a path edge, strict adjacency occurs at the arrival end of every wire. For a nonedge it occurs at the departure end throughout. Every touched row sees an adjacency. Keep other wires fixed. If the arrival slots on one cycle are all the same kind, the identity with seven values works there instead.

Consequently $p$ edge-disjoint cycles give $|C|\le7^m4^{-p}$. This includes loops, with the seven-value choice. At fixed $b$ a wiring approaching $7^{bn-o(n)}$ needs $m=bn-o(n)$ and $p=o(n)$. In particular for every fixed length bound only $o(n)$ vertices can lie on cycles up to that length. Indeed a maximal edge-disjoint packing of such cycles meets every short cycle and degree is bounded by $2b$, so fixed-radius neighborhoods of the packed vertices suffice. This leaves high-girth wirings open.

The four-symbol device uses an induced path shared by the pentagon. Neither argument applies directly to general codes in strong powers or assumes theta equality on the calibration graphs.
