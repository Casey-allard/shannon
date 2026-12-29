# How many alternatives must remain unresolved?

[Wrap23](WRAP23.md) permitted only rings and points. The [catalyst dimension test](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/CATALYST_DIMENSION.md) allows a complementary heptagon to be embedded using extra coordinates. Here we grant **any** confusability graph with at most two mutually distinguishable vertices, with no restriction on its size or how it is embedded. This includes the complementary heptagon and groups with arbitrarily high chromatic number in the distinguishability graph.

## Theorem

Use $H=C_7$, $P=K_1$. A cut consists of a disjoint union of groups, each $H$ or any nonempty graph $R$ with $\alpha(R)\le2$. At each step the new union maps to the previous union times $H$ preserving distinguishability. The numbers and types of groups can change arbitrarily. Starting with one point, the sharp asymptotic rate of final independent sets is $\sqrt{10}$. In particular a rate above the existing lower bound needs more general simultaneous ambiguity at some cuts. For example, a scheme with seven resolved options and 23 after expansion cannot renew at that ratio inside this class.

Call the complement graph the distinction graph. A coloring partitions a group into classes of mutually confusable alternatives. In the argument below one may **relax** a group with $a$ colors into $a$ points for its next expansion, since the coloring preserves every distinction. One cannot use this observation to lower bound the achievable rate.

### Square fact

Fix $10-k$ positions from any maximum packing of the wrapped square. Consider **all** positions separated from every fixed one. For $1\le k\le5$ their distinction graph is $k$-colorable. For $k=1$ this follows by maximal size. The [exhaustive verifier](../checks/free23.py) translates a member of the maximum packing to zero, lists all 200 ten-sets through zero by recursive common-neighbor intersection, then takes every required subset. It tests 1521, 6364, 12642 and 13734 distinct remaining sets for $k=2,3,4,5$. Color recursion tries every compatible class, skipping only equivalent empty classes.

The assertion fails at six. Fix $\{0,2\}^2$. Six more positions fit but seven colors are necessary. This example alone is weak: the free region is the union of the two full strips with first or second coordinate in $\{4,5\}$. Project one strip onto $H$, leaving a five-row strip that can be covered by three cliques. This gives an upper relaxation by $H+3P$. A general decomposition by straight paired rows or columns and clique covers fails already for the four fixed indices $2,11,38,47$ in row-major order. See the checker.

### Prices

Assign a point value one, a ring $t=\sqrt{10}$, and a group with $\alpha=2$ and nonbipartite distinction graph $b=7/t$. All other groups get their independence number. The total dominates the terminal message count. We prove it grows by at most $t$ per step.

For expansion of the old groups first replace all colorable-at-independence groups by points. Each input container is now $H$, $H^2$ or $RH$ with $\alpha(R)=2$. Split each new group according to which container receives each vertex. Splitting cannot reduce the total price: independence is subadditive over pieces, and if the total independence is unchanged for a nonbipartite two-choice group, a genuine split into two one-choice pieces would give a bipartition. Proper induced parts of a ring are unions of paths, colorable in the distinction graph with their independence number of colors by pairing consecutive vertices of each path. A split ring therefore costs at least four since a ring needs four colors. This also covers groups mapping noninjectively.

In each container choose maximum independent sets from its pieces. Their images are all distinct and mutually separated. Write $m$ for their total size. Each piece contributes at most $b/2$ per selected point since $t/3<b/2$.

* In $H$, $m\le3$. If $m=3$, a nonbipartite two-choice piece would need to avoid a third position, leaving a four-vertex path, impossible. Thus the price is at most $t$. For $m\le2$ it is at most $b$.
* In $H^2$, $m\le10$. If $m=10$, each piece of independence $k\le3$ maps into the free region after fixing the other $10-k$ images. By the square fact its distinction graph is $k$-colorable. Thus the total is ten. For $m\le9$ use $9b/2<10$.
* In $RH$, adjacent rows together carry at most two selected positions by projection to $R$. Hence $m\le7$. For $m\le6$ use $3b<7$. At seven, every adjacent sum is two and each row contains one selected point. For a given piece let $S$ be its selected rows. In each adjacent pair of rows its independence there is at most the number of members of $S$ in the pair, because the other pieces already occupy all remaining places. The preimage of every adjacent pair in a ring piece is proper since its independence is three. Each subset is colorable at independence. Its size is at most twice its independence, by the clique size of the ring. Summing gives $14\le4|S|=12$, impossible. For a two-choice piece with nonconsecutive selected rows, every adjacent pair has independence at most one. Any other row carrying the piece must have both neighbors in $S$, so at most one extra row is possible. It can share a color with a neighboring selected row. With consecutive selected rows no other row is possible and each selected row alone has independence one by looking outward. Both cases give two colors. Thus the total is seven.

These bounds are $t,t^2,bt$ respectively. Equality in asymptotic rate follows by alternating whole rings and ten-point extraction. In the W32.3 control the seven diagonal words of $H\overline H$ consume exactly $bt=7$. The argument uses the odd seven-row equations and square enumeration. It supplies no invariant on arbitrary graphs, and does not apply to Haemers' graph or change the pentagon value. In particular the square fact is false for the pentagon with its own maximum size if the entire square is released.

## Quantitative consequence for unrestricted codes

The preceding theorem can be turned around. It forces a positive density of cuts with more complex ambiguity in **every** order of a code, even if the encoder chooses a different residual representation at each cut.

Use arbitrary disjoint groups at each step with the same one-letter rule and first state $P$. The following prices apply also to pieces.

1. A group whose distinction graph is colorable with $a=\alpha$ colors has price $a$.
2. Otherwise if $a=2$, its price is $b$.
3. Otherwise if $a=3$ and it admits maps preserving distinctions **both ways** with $H$, its price is $t$.
4. All remaining groups have price $a$ and are called exceptional here.

These prices are subadditive under splitting a group. For cases 1 and 4 use independence. For case 2 use the bipartition argument. In case 3 a genuine split of total independence three must either allow three colors or cost at least $1+b>t$. For the upper bound on expansion one may relax case 1 into points and case 3 into $H$. When counting the **output** price in any container, substitute $a$ separated representatives for any piece charged only $a$. For a case 3 piece inside a container, precompose with the reverse map from $H$. This retains the price and the three separated representatives. The expansion and output arguments require opposite directions. A one-way map to $H$ alone would not justify the output argument, since it need not supply seven cyclically arranged alternatives.

Write $V_i$ for total price before use $i+1$ and $f_i$ for the fraction of that price in exceptional groups. In a container $GH$ with $G$ exceptional, at most $7\alpha(G)/2$ mutually separated representatives are possible by adding the adjacent row inequalities. No piece costs more than $b/2$ per representative. Thus
$$
 V_{i+1}\le t V_i(1+9f_i/40),\qquad
 M^{1/n}\le t\left(1+\frac{9}{40n}\sum_{i=0}^{n-1} f_i\right)
$$
for $M$ finally distinguishable messages, by the arithmetic-geometric mean. This applies without an encoding assumption: for any order take the actual prefix words with their confusability graph, grouped by connected components. Truncation together with the last symbol gives the required map. The stronger statement also permits arbitrary intermediate encodings satisfying that map condition.

For a sustained $23/7$, the average fraction must exceed $0.1734$ in the limit inferior. At least $\log((23/7)/t)/\log(49/40)>0.1886$ of cuts must have a positive fraction, by bounding every nontrivial factor by $49/40$. At theta the respective requirements exceed $0.2183$ and $0.2363$. These are fractions of price and of cuts, not probabilities under the message law. There is no converse: a connected prefix graph can make the exceptional fraction one even when the code is poor.
