# Uniform incoming and outgoing counts suffice

[Flow price](FLOW_PRICE.md) optimizes nonuniform state prices. [G190](../G190.md#adjudication) asks if one vertex-transitive state graph suffices. That remains open here. Instead require the **allowed transitions** to be regular and permit different state orbits. This gives an exact unweighted fractional coloring problem, and the [seven paths](SEVEN_PATHS.md) obstruction applies to each coloring before running it.

## Exact formula

Let G be a finite nonempty vertex-transitive channel graph of order q. Use strong products throughout. Take any finite nonempty state graph H, and any simple directed relation R on its vertices, loops permitted, with exactly d incoming and d outgoing arcs per vertex, $d>0$. Define
$$
 X=(H\boxtimes\overline H)[R].
$$
Thus two distinct arcs conflict if their starts are equal or adjacent and their destinations are equal or nonadjacent in H. Write $\chi_f$ for fractional chromatic number. Then
$$
 \boxed{\Theta(G)=\sup_{H,R}\frac{qd}{\chi_f(G\boxtimes X)}.} \tag{1}
$$
Even restricting R to complete transitions from each of several equally large phases to the next, cyclically, suffices. H can be taken disjoint across the phases, vertex-transitive within each phase.

**Coding direction.** A table is an independent set in $G\boxtimes X$. It consists of triples (start,letter,destination). By scaling a fractional coloring to a probability distribution and discarding excess occurrences independently one can have every triple included with exactly probability $1/\chi_f$. Conversely equal inclusion at probability p gives a coloring of cost $1/p$. Thus the expected one-step count matrix has all row and column sums $r=qd/\chi_f$. The relation R itself, not each table, has degree d.

Draw a fresh table independently at every time, common to all paths. The expected number of k-step paths is $|H|r^k$. Two distinct paths from the same start with confusable outputs must go to distinct adjacent states upon first divergence, then stay in that relation. Keeping the best realization and a common pair of endpoints gives at least $r^k/|H|$ separated words. This proves the lower bound without a stationarity assumption on a particular table.

**Converse construction.** Begin with any separated code of size M and length n. At phase i, $0\le i<n$, take the transitive graph $G^i$, including the singleton at zero. A table going to the next phase appends the emitted letter to the prefix. At the last phase take exactly the code completions returning to the singleton. Legality follows by inspection of confusable prefixes. The table sizes divided by the respective numbers of sources are
$$
 r_i=q\quad(i<n-1),\qquad r_{n-1}=M/q^{n-1}.
$$
Choose positive integers $k_i$ with $r_i k_{i+1}/k_i$ simultaneously as close to $M^{1/n}$ as desired, indices cyclically. Solve the equalities over positive reals by recurrence and round after common scaling.

Replace each phase by $a_i$ disjoint copies of $G^i$ with each vertex replaced by a clique of size $k_i$ and complete adjacency across adjacent base vertices. Pick a common multiple d of all $q^i k_i$, and put $a_i=d/(q^i k_i)$. Now H is their disjoint union. Take all arcs from phase i to the next. Within one start phase, use the old table in every source copy, at one designated source clone per vertex. Use one designated destination copy, replicating every transition over all $k_{i+1}$ destination clones. These clones are mutually adjacent in H so replication is legal. Different source copies have no edges between them. The resulting number of triples there is $d r_i k_{i+1}/k_i$.

Within that phase act independently by automorphisms of the start graph, destination graph and G. Each of its $qd^2$ triples now has probability $r_i k_{i+1}/(qd k_i)$. Even with one phase the two actions need not agree because the table graph has separate factors. Combine the tables across phases and thin to the smallest probability. This proves (1) by taking the supremum over codes. It avoids inferring an exact regular simple relation just from a fractional flow.

## A necessary condition entirely on a single coloring

Let $G=C_7$. Inside any table join triples when they have the same arc or their arcs are adjacent in X. Distinct joined triples necessarily emit separated letters. Choose the best of the fourteen orders in [seven paths](SEVEN_PATHS.md) to minimize the maximum number $P(E)$ of vertex-disjoint first-to-last paths on this graph for table E, and fix a corresponding minimum cut. For any distribution of tables with exact uniform occurrence probability $1/\chi_f$, put
$$
 z=\mathbb E P(E)/\mathbb E |E|.
$$
For both positive penalty pairs from the certificate,
$$
 \boxed{r\le t(1+l/t)^z.} \tag{2}
$$
Thus for $r\ge3.25885$ one needs $z>0.0255$ and as $r\to T$ one needs $\liminf z>0.599/7$. Both are size-weighted constraints, even when using the cheapest decomposition of the fractional coloring.

**Proof.** Give each included triple weight $1/(t+l)$ if cut and $1/t$ otherwise. For any fixed table sequence, the sum of products of weights on paths with fixed endpoints is at most one. Indeed two such paths must have some time with distinct joined triples, or else distinct adjacent states would persist after first divergence. Use the orthogonal vectors from the certificate at that time and Bessel on tensor products. Summing over endpoints gives at most $|H|^2$.

Let B be the mean weighted transition matrix and P the unweighted mean divided by r. P is doubly stochastic, uniform on each outgoing neighborhood. The expected total weighted path count is $\mathbf1^\top B^k\mathbf1$. This equals $|H|$ times the expectation of the product of $B_{ij}/P_{ij}$ along the stationary uniform walk. By Jensen this is at least
$$
 |H|\exp\{k(\log r-\log t-z\log(1+l/t))\}.
$$
Indeed on each arc apply log concavity to the conditional mean triple weight, using the table law biased by inclusion, and then average over uniform arcs. Compare with the preceding bound and take k to infinity.

## A direct finite target

For any proposed rate b, a regular relation with a fractional coloring of cost below $7d/b$ constructs rates above b. A universal lower bound $7d/b$ on such costs proves the opposite inequality. Only the same graph H on both ends and the regularity of R connect these finite coloring problems to arbitrarily long usage. The bound (2) restricts which colorings can work. It does not force a contradiction on its own. In particular assigning over all prefixes as in the converse preserves a large supply of paths at intermediate phases.

For the nonlinear keyed pentagon with 25 words in four sites the same construction uses $r_i=5,5,5,1/5$ and the ratios $k_i\propto5^{-i/2}$. The limiting rate is $\sqrt5$, without assuming linearity. The exact formula also applies to any vertex-transitive calibration graph, with no use of theta equality. Only the second part uses heptagon constants.
