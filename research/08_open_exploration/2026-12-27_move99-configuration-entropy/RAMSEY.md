# Short odd cycles inside complete families of choices

[B74](PRODUCT_COVER.md) rules out a cheap coloring of all codes. Here we ask how **long** the shortest unavoidable odd cycle can be. [BALLS](BALLS.md) gives a boundary constraint for arbitrary codes. For products, simultaneous changes in [ternary cells](TRIANGLES.md) give something stronger. We can control length in terms of the **loss relative to the product**, even if there are very many copies. At the end we identify an obstruction to applying the same argument to arbitrary exterior contacts.

## Complete families

Call a set of words a complete family for selected triples on $j$ axes if **every** pair is assigned at one of those axes and both letters belong to the specified triple there. Then if those $j$ graphs have no odd cycle of length at most $2L+1$,
$$
 |F|\le (2j^{1/L})^j,\qquad L\ge1,\quad j\ge1. \tag{1}
$$
This is the short-cycle case of [Axenovich, Cames van Batenburg, Janzer, Michel and Rundström, Lemma 2.1 and Theorem 1.2](https://people.maths.ox.ac.uk/michel/Papers/multicolour-ramsey-number-odd-cycles.pdf#page=3). Here is a derivation for clarity. Within the complete graph at any step weight each vertex by $(2j^{1/L})^{-d}$ with $d$ its number of incident colors. At a fixed vertex one color has closed first ball of weight greater than $1/j$ of the total for $j>1$ (for $j=1$ it has all the weight). Some radius $1\le t\le L$ has next-ball ratio at most $j^{1/L}$, or growth through radius $L+1$ would exceed total weight. The ball of radius $t$ is bipartite in that color. Keep its heavier side and everything outside the next ball. Each kept vertex of the ball loses the chosen color and multiplies its weight by at least $2j^{1/L}$. Total weight does not decrease. Continue to one vertex of weight one, proving (1). When $j=0$ a complete family has at most one word.

## Product loss versus cycle length

Let $C\subseteq B^q$ where $B$ has size $N$, length $d$, and let $M=|C|$. Assign one separating position to each pair, except for $E$ omitted pairs. Define
$$
 D=\log(N^q/M)+\log(1+2E/M).
$$
Suppose every base site and triple admits a packing of at least $h>0$ disjoint triples of words whose letters there are exactly that triple and whose three pairs are separated only at that site. Put
$$
 c=-\log(1-h/(2N)),\quad j_*=\lfloor D/c\rfloor+1,\quad
 L_*=\max(1,\lceil\log j_*/\log(5/4)\rceil).
$$
Then at most $d\lfloor D/c\rfloor$ sites have **any** letter triple without an assigned odd cycle of length at most $2L_*+1$.

Take an independent set in the exception graph of size at least $N^q e^{-D}$ by random priorities and restrict the assignment. If the conclusion fails choose one bad site and one offending triple in each of $j_*$ distinct copies. In each chosen copy partition the base into $h$ forced triples and $N-3h$ singletons. Freeze the other copies. Each cell with $\ell$ active triples is a complete family on its $\ell$ varying axes. Indeed **all** separations of two members are at sites where their chosen triples differ in letter. Hence at most $(5/2)^\ell$ words are retained in it by (1). Summing the cell bounds gives
$$
 N^{q-j_*}(N-3h+(5/2)h)^{j_*}
   =N^q e^{-c j_*}< N^q e^{-D},
$$
a contradiction. No preferred ordering of separating positions is needed.

For the [367-word code](checks/allocation.py) use $h=39,d=5$. Whenever $D=o(k)$, among any $k$ chosen sites only $o(k)$ can fail any of the seven tests at length $O(1+\log(1+D))$. With no thinning or exceptions one obtains triangles. The loss is relative to $367^q$, so this is a control, not a conclusion about all codes of rate approaching $T$.

The same proof applies wherever a physical code is partitioned into complete families with known upper bounds on their multiplicities. The exponential gain comes from the sum over cells, not just finding one triangle.

## Why actual tails make a difference

Under an exterior-first assignment any complete family for the prefix lies in one exterior product of edges. Its exterior words are pairwise confusable, and every clique in a cycle of length at least four lies in an edge. Under the hypothesis of theta sharpness the [translated suffix construction](SUFFIX.md) can force **every** such box to contain at most 13 labels while preserving log deficit $o(k)$. For $j\ge4$, the right side of (1) is already at least 16. Thus no complete family there can violate the Ramsey size bound at that scale. In particular, trying to force the requisite large complete families from the rate alone fails. A general proof would have to retain constraints linking different families or force a much smaller configuration.

This use of odd girth is distinct from [Stage 28](../../05_exact_theta_stages/stage28_direct_c7_attack/cycle3/S28_C3_3_ATLAS_CAP_AND_NL13.md#L109), where vertices are dense slices and a short cycle gives a large mixed-power code. The local representation and triple packing arguments require three mutually separated letters. Neither pentagon control has such a triple. No claim about sharpness for the Haemers graph or a new multiplicative bound is used.
