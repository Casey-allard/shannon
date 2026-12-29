# B170. Projection ranks obstruct parallel stripping

Write $Z_b=\overline{(G H)^b}$ for $G=C_7$, $H=\overline G$. Each of the $n$ rows of $Z_b^n$ has $b$ slots of each kind. A strict adjacency in **any** slot makes that row confusable, regardless of other entries. Rows combine by strong product.

The [forest obstruction](TRANSFER.md#two-obstructions-to-extending-the-delay) treated independent free symbols wired to two slots each. Allow arbitrary joint encoders, including nonlinear ones. Call a code almost affine if every projection onto a subset of the $2bn$ individual slots has cardinality a power of seven.

**Theorem.** For every $n,b\ge1$ the largest almost affine independent set in $Z_b^n$ has size $7^{n-1}$. Even fully correlated linear encoders have asymptotic rate seven, short of the universal stripping target $7^b$ for $b\ge2$.

Independent review supplied a stronger version. For every set of slots $S$ and fresh slot $i$, suppose either $S$ determines $i$, or **every** attainable $S$-fiber allows at least four values at $i$ for a $G$ slot and three for an $H$ slot. The same bound holds. Almost affine codes qualify since adding a slot multiplies projection size by one or seven, forcing either one option everywhere or all seven everywhere.

## Projection argument

Functional dependence defines a matroid under this condition. Closure is extensive, monotone and idempotent. If $j$ is determined by $S+i$ but undetermined by $S$, then $i$ must be determined by $S+j$. Otherwise within a fixed $S$-fiber at least three different $j$ values require at least three disjoint $i$ choices each, impossible on seven symbols. This proves exchange. A basis of rank $d$ determines the word, giving size at most $7^d$. Fixing attainable values on $S$ realizes contraction on the remaining slots since each undetermined extension still has the required options after fixing.

Suppose $d\ge n$. If a set of rows has total slot rank smaller than its row count, fix all its slots and delete those rows. The rank lost is smaller than the number of rows removed. The inequality persists and the remaining row count stays positive. Repeat until all row sets have rank at least their size.

By [Rado's independent transversal theorem](https://page.math.tu-berlin.de/~felsner/Lehre/SemMatS/Literatur/Schrijver-41%3AMatIntersection.pdf#page=3) select one slot in each remaining row with joint rank equal to the number of rows. For completeness, if a proper nonempty row set is tight, solve it recursively and contract its selected basis. The other rows still satisfy the rank inequalities by applying them to unions with the tight set. If none is tight, select a nonloop from one row and contract it. Every remaining nonempty set had slack at least one, so induction applies. A single row needs just one nonloop.

Build two words along the transversal in order. Each slot is undetermined by its predecessors. Any two sets of four symbols have a $G$ edge across them by shifting the first by one. Any two triples have an $H$ edge across them, since otherwise the second triple would have to equal the closed $G$ neighborhood of each member of the first. Choose such an edge at each step and extend both tuples to words. They are adjacent on every remaining row and equal on every deleted row, a contradiction.

For attainment take $x_0=x_n=0$ and arbitrary $x_1,\ldots,x_{n-1}$. Row $i$ uses $x_i$ in one $G$ slot and $x_{i-1}$ in one $H$ slot, with all other slots fixed. At a first difference confusability requires a difference of $\pm1$. Each successive row then requires another such difference since the previous difference is a nonedge in $H$. The final fixed value precludes this. This linear delay also covers $n=1$.

## Arbitrary subsets of structured arrays

Let an almost affine ambient array have rank at least $tn$ for a positive integer $t$. Every independent subset, without any projection assumption on that subset, has relative size at most $(3/7)^t$.

Shorten on deficient row sets as above with threshold $t$ times their size, keeping **all** fibers separately. Apply Rado to $t$ copies of each remaining row. Any subfamily of copies meets enough rank since its size is at most $t$ times the number of distinct rows present. This gives $t$ transversals jointly projecting uniformly onto the full product by the one-or-seven property. On each transversal, partition tuples into seven-cycles by simultaneous increments one on $G$ and two on $H$. Consecutive tuples cannot both occur in the subset since they give strict adjacencies throughout. At most three tuples occur per cycle. Multiply the projection fractions using uniformity of the ambient joint projection and average over fibers.

For fixed $b$ this density bound alone gives no exponential loss in $n$. A union of independent pieces satisfying the theorem and attaining $7^{bn-o(n)}$ would require at least $7^{(b-1)n+1-o(n)}$ pieces.

## Controls and scope

The almost affine argument works for any common alphabet size with a strict edge in every slot graph, using full projection onto each independent set of slots. The matching delay uses complementary graphs. In particular the pentagon has the analogous delay, while nonlinear keyed codes in ordinary strong powers are outside the parallel disjunctive claim. No assumption on W32.3 or theta equality on Haemers graphs enters. A one-row unrestricted control already gives $6^b$ independent words by taking triples in $G$ slots and pairs in $H$ slots. Hence the fiber condition cannot be dropped from the sharp bound.
