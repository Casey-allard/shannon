# One list bound for every channel report and a dual test for adaptive transcripts

[FIBERS](FIBERS.md) shows how an exponentially small **average over reports at every word** can coexist with an exponential cost to restore separation. We now impose global separation before testing any projections. [COUNTING](../../2026-12-27_move99-configuration-entropy/COUNTING.md) encodes near-optimal sets using a sparse set of pivots. Small total size of its final set does not control the worst report. A second deletion pass gives such control, which in turn lets us replace a nonconvex code selection question by a convex one up to sublinear loss in log size.

## A family specified by few words

Let $M=T^n e^{-\Delta}$ be an integer, $0\le\Delta=o(n)$. There is a deterministic family of candidate sets $U$ with the following properties.

* Every separated $M$-code is contained in some $U$ described by a subset of at most $M/n^3$ of its own words, in addition to $n,M$.
* Each $U$ has size at most $M e^{o(n)}$ and **maximum closed confusable degree** $e^{o(n)}$. These bounds apply to the family defined by the algorithm even when no such code exists.
* Thus every report of one incident edge per site admits at most $e^{o(n)}$ candidates, since they form a clique. One coloring of $U$ into $e^{o(n)}$ separated sets works for every report. This coloring and all candidate lists are fixed before knowing which code in the family was used.
* The log number of sets is $O(M/n^2)$. No efficient enumeration is claimed.

For clarity, the first pass uses the distance split from COUNTING. Put $u=1/(2\cos(\pi/7))$, $b=-\log u$, $r=\lceil(\Delta+6\log n)/b\rceil$ and $H=nh(r/n)+r\log2=o(n)$ with $h$ binary entropy. Eventually $r<n/2$. For any current set $V$, the average row sum of $(I+uA)^{\otimes n}$ within it is at least $|V|/T^n$ by the constant mode. The part at distance at most $r$ contributes at most $e^H$ per row by the binomial volume bound. While $|V|>2T^n e^H$, some vertex has at least
$$
 \frac{|V|}{2T^n u^r}
$$
confusable neighbors, since each longer pair contributes at most $u^r$.

Start with all $7^n$ words, using a deterministic maximum-degree pivot in the current confusability graph. If it is in the target code record it and remove its closed neighborhood. Otherwise remove only it. Until the size threshold above is met, each record removes at least the fraction $1/(2T^n u^r)$ of the remaining set. Thus this pass records $O(nT^n u^r)=O(M/n^5)$ words.

Continue the same procedure while any closed degree exceeds $D=n^5 e^{\Delta+H}$. At most $2T^n e^H/D=2M/n^5$ further records are needed. Every recorded vertex is isolated from the final set and the other recorded vertices. Return the recorded words together with the residual set. The maximum closed degree is at most $D=e^{o(n)}$. Replaying the fixed rule with the unordered record as membership oracle recovers this set. To generate the family without a code, try all records within the stated budget and discard those not exactly reproduced or whose output violates the bounds. A greedy coloring proves the list assertion. This argument also works for the pentagon with its own $T,u$ and the same short-volume bound.

## Optimizing one weighted observer for all possible completions

Fix such a $U$ of size at least $M$. A query rule $a$ is any deterministic tree as in [TRANSCRIPT](TRANSCRIPT.md) with depth $0\le k_a\le .03n$, and $a(x)$ is its transcript. Use the same $\gamma=\frac14\log(A_0/w)$, where $A_0=K(0)^{10}$. Define
$$
 B(p)=\max_a e^{4\gamma k_a/5}\|a_*p\|_5,\qquad
 V(U,M)=\min_{\substack{p\ \mathrm{on}\ U\\\max p\le1/M}} B(p).
$$
Here $a_*p$ is the transcript distribution. Including the empty tree ensures $B\ge1$. For a uniform code law, $5\log B$ is exactly the largest right side of TRANSCRIPT (1) before the error term.

Allow scores $g\ge0$ on leaves with $\sum_y g(y)^{5/4}\le1$. Mix the functions
$$
 x\mapsto e^{4\gamma k_a/5}g(a(x))
$$
by a probability distribution, writing $f$ for any resulting convex combination. If $f_{(i)}$ are its values on $U$ sorted increasingly then
$$
 \boxed{V(U,M)=\max_f\frac1M\sum_{i=1}^M f_{(i)}.} \tag{1}
$$
Indeed for given $p$ the maximum of $p\cdot f$ is $B(p)$ by Hölder with equality using a multiple of the fourth power of the transcript probabilities. Both convex sets are compact in finite dimension. The bilinear minimax theorem interchanges minimum and maximum. For fixed $f$, fill the cheapest $M$ entries to the cap. Thus the mixture can be selected from the sparse description alone. On any particular completion at least one constituent tree achieves the guaranteed expectation.

## Why a fractional solution has content here

For any feasible $p$ take $S=\{x:p(x)\ge1/(2|U|)\}$. It has mass at least $1/2$ and size at least $M/2$. A largest color class inside $S$ gives a separated code $C'$ with
$$
 |C'|\ge M/(2\lceil D\rceil),\qquad
 \mathrm{Unif}(C')\le \frac{4\lceil D\rceil |U|}{M}\,p .
$$
One domination factor $e^{o(n)}$ works simultaneously for every transcript of every tree. Consequently $B(\mathrm{Unif}(C'))\le e^{o(n)} B(p)$. This is the step that fails in the high-entropy relaxation of FIBERS.

It follows that a sequence of theta-rate codes with no positive linear gain from any transcript in this test exists **if and only if** there is a sequence of these candidates with $\log V(U,M)=o(n)$ for some $M=T^{n-o(n)}$. Forward, take the code's own uniform law. Backward, round as above. This equivalence is at limiting rate. Rounding need not preserve a strict record, exact cardinality or the full weighted count. Conversely a positive linear lower bound on $\log V$ for every candidate of a given size forces a count excess on every code of that size. It does not by itself imply a capacity bound.

## Keeping the record condition in the dual

There is a one-way strengthening for the strict-record question. For every proper nonempty cut $J$, form $H_J$ on $U$ as in FIBERS. Impose
$$
 p(I)\le b_J:=A_{n-|J|}/M\quad\text{for every independent set }I\text{ of }H_J .
$$
An actual uniform $M$-code satisfies all these constraints, since any two of its words in $I$ separate outside $J$. If only the strict record property is known, use $b_J=R_n^{-|J|}$ with $R_n=M^{1/n}$, noting that every actual inequality is then strict. Use either convention consistently. Omitting some constraints remains sound in this direction. In particular this does not require the fibers themselves to be records.

For nonnegative prices $z_{JI}$ define
$$
 g_z(x)=\sum_{J,I} z_{JI}(\mathbf1_I(x)-b_J).
$$
For every observer mixture $f$ from (1), the mean of the cheapest $M$ entries of $f+g_z$ is a lower bound for $B$ on any feasible law, since $\mathbb E g_z\le0$. In fact the supremum over $f,z$ equals the constrained minimum when feasible. First exchange the mixture and constrained law by compact bilinear minimax. For fixed $f$ apply finite linear programming duality to the extra inequalities, keeping the probability cap in the inner minimization. This gives precisely the sorted sum formula.

There is also a direct test independent of count saturation. If the cheapest $M$ entries of $g_z$ alone have positive sum, the candidate is impossible. With the strict-record convention even zero suffices when some price is positive. Conversely if the weak system is infeasible, the compact convex set of vectors $(p(I)-b_J)_{JI}$ from capped laws is strictly separable from the nonpositive orthant, yielding such nonnegative prices. For strict inequalities separate from the open negative orthant instead. This is a criterion for the relaxation, with no claim of integral sufficiency.

Using the larger graph joining **all** pairs confusable outside $J$ would make the exact inequalities vacuous. Every independent set of that graph already has at most $A_{n-|J|}$ vertices, so the cap suffices. The narrower graph allows one inequality to collect competing candidates that cannot simultaneously belong to the same code. Checking these prices on a universe chosen before imposing the true-code condition is precisely where FIBERS gives an obstruction. A useful test would combine several cuts inside the same bounded-degree candidate, or require additional integrality constraints.
