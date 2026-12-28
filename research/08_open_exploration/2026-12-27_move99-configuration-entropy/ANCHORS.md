# Rigidity before the first move

[The earlier argument](SWITCHING.md) located a rigid state after a short evolution. Here we work directly at time zero under the uniform law on all codes of a given size. B58 ruled out counting independent moves as if they could coexist. Instead, give each word a private random corner and condition on the **set** of all corners. This keeps the actual code law. No independence assumption between blockers is needed.

[M99.13](SPARSE.md#strict-improvement-and-limits) sharpens the contact probabilities below using a stronger count at the audited rate.

## A finite inequality

Let $\mathcal C$ be the nonempty family of all $M$-word independent codes in $C_7^{\boxtimes n}$. Choose $C$ uniformly from $\mathcal C$, $x$ uniformly from $C$, and $i$ uniformly among the coordinates. Let $R_i^+(x)$ consist of the words reachable from $x$ in the current [directed contact graph](SWITCHING.md#one-axis-rule), including $x$. Use $R_i^-$ for reverse paths. For either sign and every integer $K\ge1$,
$$
\Pr(|R_i^\pm(x)|\le K)
\ \le\ \frac{K 2^K}{\log 2}\,\frac{\log|\mathcal C|}{nM}.
$$

**Proof.** Independently tag each word with a uniform point of $x+\{0,1\}^n$. These boxes are disjoint, so the unordered set $Z$ of tags has size $M$. Given $Z$, order its members lexicographically. Encode the code by the columns $X_i$ of its words indexed by these tags. Each compatible code has exactly one such assignment since each tag can belong to only one word's box. Its probability of producing $Z$ is $2^{-nM}$. Consequently, conditional on $Z$ all compatible codes are equally likely, and
$$
\sum_i H(X_i\mid Z,X_{-i})\le H((X_i)_i\mid Z)=H(C\mid Z)\le\log|\mathcal C|.
$$
The inequality follows by conditioning each term in the chain rule on the additional columns. Each term on the left is the expected log of the number of compatible completions of one column. There is no cost of labeling $M$ words.

For fixed $C,i$ consider the vertices with $|R_i^+|\le K$. For a strongly connected component of $s$ such vertices with common cone size $r$, assign the component to the integer levels $r-s+1,\ldots,r$. Comparable distinct components have disjoint intervals, since an earlier forward cone contains the entire earlier component and the later cone. Every level therefore gives an antichain. The sum of level sizes over $1,\ldots,K$ counts exactly the small-cone vertices. Take a level containing at least this number divided by $K$ and choose one representative per component before sampling tags.

For each representative, with probability at least $2^{-K}$ **every** tag in its forward cone uses the upper endpoint in column $i$. Call it available. Any union of available forward cones is an upward closed mask and sliding it forward remains compatible with all tags. Different subsets produce different masks by incomparability. Tag indexing makes the resulting codes distinct. Thus the conditional log count is at least $\log 2$ times the number available. Take expectations and sum. For the reverse graph use lower endpoints and negative moves. This proves the inequality.

## Consequences and constants

* At $M=T^{n+o(n)}$ the [counting theorem](COUNTING.md) forces both cone sizes to diverge in probability, for each fixed $K$. This applies to a uniform maximum code under Lovász equality. It does not assert that every individual optimizer has the property. The same proof works in any nonempty family closed under the indicated single-axis moves in both directions, using its own size.
* For $K=1$ the event means no outgoing arc (or no incoming arc). Even without assuming equality, a uniform maximum code has an outgoing arc on **more than 53%** of word-axis pairs in expectation eventually. The statement for incoming arcs is identical. The union bound gives both on more than 6%. These constants refer to the uniform code law. For the construction below one can choose a deterministic base with at most the mean total fraction of missing signs.

Here is the estimate for the second assertion. Use the project's [lower checkpoint](../../../memory/WORKING_STATE.md) only through $M\ge 3.25884^n$ eventually. In the weighted encoding argument take $\delta=0.031$, $\eta=0.142$. Keep $u^j$ in the short-row estimate, giving the exponent $h(\delta)+\delta\log(2u)<0.142$ (by the binomial bound on each shell and monotonicity up to $\delta$, allowing a polynomial factor). Since
$$
\log(T/3.25884)<0.018<-\delta\log u,
$$
the record bound for exact independence $O(nT^n u^{\delta n})$ remains exponentially smaller than $M$. Thus $\log|\mathcal C|/(nM)\le0.160+o(1)$ and $2(0.160)/\log2<0.47$. The [arithmetic check](checks/activation.py) uses rational comparisons. All logarithms except explicit binary logarithms are natural.

## Limits

A large forward cone may be a long chain fed by a single outgoing arc. The estimate alone gives neither large direct degrees nor a large strongly connected component. The [guard construction](ACTIVATION.md) has no initial data arcs at all and can have the same limiting rate. This highlights the difference between existence and typicality in the uniform code law. On the pentagon the same entropy argument applies with its own parameters. An optimal product of diagonal squares has cones of size five, so the conclusion is emphatically about the sampling law. Individual examples need not be typical. No assertion is made about a spectral point, the complement window or $G_{27}$.
