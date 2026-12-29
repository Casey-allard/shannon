# Seven weights through arbitrarily many generations

[One substitution](PHASE_ROWS.md) bounds the average when the leaves have equal weight. This does not justify multiplying averages when outputs of one rule become inputs to another. [Ordered trees](ORDERED_TREE.md) impose first-difference separation. Here different branches can witness separation for different pairs, and each child keeps seven weights.

## The model and the bounds

Use any finite ordered tree with one to three children per internal node. A leaf copies one note. At a node with $k$ children, each phase $a$ chooses a set $F_a$ of **full** $k$-note strings. Use the [phase rule](../G94.md#adjudication) at every node. Thus a set is internally separated, and sets at separated phases are completely separated. Different nodes may use different rules. Each child subtree is shared across the choices at its parent. The leaf positions of different children are disjoint. At the root choose a separated set of initial phases.

Write $r$ for the unique root above three of $r^3=7r+12$, so $3.26697<r<3.266975$. Every resulting code on $n$ leaves has size at most $r^n$. The entire root family also has total size across all phases at most $7r^{n-1}$.

There is a sharper necessary condition for beating $t=3.25855$. Some ternary node must have exactly **73** labelled strings and exactly **33** among three mutually separated phases. This does not assert feasibility or amplification of such a node. The bounds allow unbounded depth, unequal child lengths and arbitrary phase dependence within the stated rules. They do not include partial words at internal nodes, common leaves, or rules that depend on other branches beyond the phase passed to them.

## A convex set preserved by the rules

For $3<s<3.5$ use the downward closed convex hull $P_s$ in the nonnegative orthant of the constant vector $U=\mathbf1/s$ and the seven indicators of adjacent pairs. For $z\ge0$, membership is equivalent to $w\cdot z\le1$ for every
$$
 w\ge0,\qquad w_i+w_{i+1}\le1,\qquad \sum_iw_i\le s.
$$
Indeed a separating linear functional may have its negative entries clipped to zero by downward closure, and can be normalized on the generators.

Before imposing the total cap the vertices are independent-set indicators and the all-half vector. Any fractional run not wrapping the cycle permits opposite small alternating perturbations along a connected component of tight fractional edges. No tight edge joins a fractional coordinate to an integral one. If the tight edges wrap, the odd cycle forces all halves. Only this last vertex is cut off. The seven active edge equations there are independent by oddness. Drop one equation and the remaining path alternates two values summing to one. Thus the new vertices are
$$
 w=(s-3)\mathbf1+(7-2s)\mathbf1_I,
$$
where $I$ ranges over independent triples. This lists all cases since a new vertex on a single cutting hyperplane lies on an old edge.

At an $n$-leaf subtree let $z_a$ count its outputs at phase $a$ divided by $s^n$. The leaf vector is $U$. At a parent,
$$
 z_a=\sum_{v\in F_a}\prod_j z^{(j)}_{v_j}.
$$
The phase rule proves the disjointness and separation needed for the count by induction. By monotonicity and separate linearity we need only test child generators. Where an edge indicator occurs retain just those tuples using its two letters, then erase that coordinate. No required separation can have been supplied there. In particular there are no duplicates within a phase after erasure. With $k$ remaining uniform inputs we get a full $k$-note rule divided by $s^k$.

Let $M$ count all its labelled tuples and $L$ the maximum across independent triples. Such a triple gives an ordinary separated code. The bounds are

| Remaining notes | $M$ at most | $L$ at most |
|---|---:|---:|
| 0 | 2 | 1 |
| 1 | 7 | 3 |
| 2 | 21 | 10 |
| 3 | 73 | 33 |

The first three rows and the last total follow from [the row argument](PHASE_ROWS.md). The ordinary cube value 33 is [Baumert et al., A Combinatorial Packing Problem, Theorem 4](https://math.mit.edu/~rstan/pubs/pubfiles/17.pdf#page=6). Every nonempty independent set extends to a triple on the seven-cycle.

For $k=0$ the output is dominated by an edge. For $k=1,2,3$ the independent-set tests require $L\le s^k$, and the cut vertices require
$$
 (s-3)M+(7-2s)L\le s^k.
$$
The three left sides are bounded by $s,s+7,7s+12$ respectively. Thus $P_r$ is preserved. At $s=t$ the ternary bound still passes if $M\le72$ or $L\le32$, since $6t+15<t^3$ and $9t+5<t^3$. A remaining ternary rule must be the original node because all nodes have arity at most three. This proves the necessary condition. At the root the independent-set inequalities bound the output code and $\sum z_i\le7/s$ follows on each generator.

This argument uses the heptagon and the specified labelled substitution, so no analogous bound on arbitrary codes is assumed for the keyed pentagon, W32.3 or the Haemers graph. To escape the tree ceiling one can test genuinely shared phase choices across branches with all outputs charged, or allow a larger joint substitution. For the present tree the first unresolved compatibility is whether a 33-word cube extends to the exceptional 73 labelled triples.

## Why one tight slice is insufficient

If $M=73,L=33$ then on any axis the seven adjacent slices sum to 146 labelled words and 66 from the same independent triple. Thus six slices have size 21 and at least three have ten in the triple, giving at least two simultaneous hits. A **single** hit is feasible. The following rows give two-digit board coordinates at each phase.

| Phase | Points |
|---|---|
| 0 | 00 |
| 1 | 10 |
| 2 | 20 |
| 3 | 02 15 23 31 36 44 52 64 |
| 4 | 02 14 22 34 41 46 53 65 |
| 5 | 50 |
| 6 | 60 |

The [checker](../checks/phase_rows.py) verifies every pair and the triple $0,2,4$. To eliminate the exception via slicing would require compatibility across slices.

## Closing the exception without deciding its existence

**Improved theorem.** The same full trees have rate at most $t=3.2584$, even allowing the hypothetical 73/33 count pair. This is below the [audited lower bound](EXTERNAL.md). The earlier argument forced every node back into the original hull. Instead retain the excess in one new type of generator, tracking how much of it is concentrated on a neighboring pair. No classification of optimal cubes is needed.

Put $U=\mathbf1/t$, let $E$ range over the seven edge indicators, and add
$$
 V_E=aU+bE,\qquad a=7/t^2,\quad b=12/t^3.
$$
Use the downward convex hull of all three types. Although $a+b>1$, these weights are linked. A child carrying the excess also puts weight $b$ on an edge, which reduces the number of active notes in part of the parent's calculation.

To test membership take any nonzero nonnegative functional $w$ scaled to maximum edge sum one. Write $c=\sum w_i$, so $c\le7/2$. The required support is
$$
 H(c)=\max(1,c/t,ac/t+b).
$$
If $c<3$, the capped edge polytope with cap three is integral by the vertex argument above. Thus it suffices there to test independent triples, all at $c=3$, by nonnegativity. For $3\le c\le7/2$ the same argument with cap $c$ bounds a pure output with $k$ uniform inputs and any number of edge inputs by
$$
 f_k(c)=\frac{(c-3)M_k+(7-2c)L_k}{t^k}.
$$
Indeed the integral tests cost at most $L_k/t^k$, covered since $M_k\ge2L_k$ for the **table bounds** above. At the endpoints use continuity or the integral and half-vector tests directly. In order these functions are $1,c/t,(c+7)/t^2,ac/t+b$.

By positivity and multilinearity it suffices to check generator inputs. Erase the edge inputs as before. If $i$ of the remaining $k$ inputs are of type $V$, expanding their two terms gives the upper bound
$$
 \sum_{j=0}^i {i\choose j} a^{i-j}b^j f_{k-j}(c).
$$
It is affine in $c$. Compare with $H$ at three, $(t^3-12)/7$, $12/(t^2-7)$ and $7/2$, the endpoints and the two changes of slope. The [rational checker](../checks/phase_hull.py) verifies all 40 comparisons. This proves preservation. At three the support is one, and at $7/2$ it is $7/(2t)$, giving both root bounds as before.

This closes the full tree route at the audited rate. Blanks evaluated as one at an internal node would change the expansion because $a+b\ne1$. Joint rules that consult several incoming phases also fall outside the argument.
