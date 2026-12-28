# Reusing the private sites

[EXCLUSIVE](EXCLUSIVE.md) found an escape through incomparable supports. Its control uses private sites that fail even the one-site test. Here we allow each private site to participate in the same construction as the original one. This tests the missing assumption that [single-site expansion](RECORD.md#selective-erasure-gives-a-local-constraint) also pays for words discarded by several erasures.

## A partial counterexample on 29 words

Index the words $x$ and sites $j$ by $\mathbb F_{29}$. Write letter $i\in\mathbb Z_7$ at site $j$ of word $x$ if $x-j=7^i$, and a blank otherwise. The subgroup $H=\langle7\rangle$ has order seven. The signed differences for common letters at Lee distance $d$ run through $(7^d-1)(\pm H)$ exactly once as the first exponent and sign vary. Here $\pm H$ is the group of nonzero squares. The factors for $d=1,2,3$ are $6,19,23$ modulo 29, respectively square, nonsquare, square. Thus each pair has precisely distances one and three, or just a two, on its common sites. There are 203 pairs of each kind. No mixed pair occurs.

At every site all seven labels occur once, and every separation there is exclusive. The graph on occupied words is $\overline{C_7}$, with closed-neighborhood sizes five and seven for independent sets of size one and two. All the strict one-site inequalities hold even at $T$. But erase site zero on words $1,7$ and site one on words $2,8$. Each selected pair retains a separator. The two closed neighborhoods intersect at words $24,25$. Their union has size 12, below the replacement weight $4r$ in original word units for every $r>3$. This answers the **partial** version of [G40](../G40.md). The total weight $29/r^7$ is far below one, consistent with [the avoidance theorem](OBSERVER.md).

## A small component cannot hide every one

Use a [word-minimal witness](REASSEMBLY.md) at $3.31\le r<T$ with the subsequent incidences and length tie breaks. For any site $i$, let $C$ be a component of the exclusive separation graph on occupied words. **If $|C|\le9$, some two words of $C$ form a genuine mixed pair.** The two need not be exclusive at $i$.

Normalize weights temporarily by the weight of $C$. An independent set in its graph weighs less than $1/r$. Each letter slice has mass strictly between $1-3/r$ and $4/r-1$. Indeed six other letters are covered by three adjacent pairs, and each slice together with a neighbor is independent. In particular every letter occurs. All singleton slices have the same word weight $w$, since the ratio of the bounds is below $r$ and word weights differ by powers of $r$. Use $w$ as unit below and denote the total in these units by $W$.

Split $i$ into copies for its exclusive components, leaving all other sites unchanged. This preserves separation. For another site $j$ let $U$ be the words of $C$ touching $j$. By the [merger comparison](REASSEMBLY.md#components-that-meet-cannot-be-identified-cheaply) any alignment of $i$ and $j$ by a cycle symmetry matches weight less than $w(U)/r$ when $U$ is nonempty, now measuring $w(U)$ in the same units. This follows directly by merging the copy for $C$ with $j$ and dropping conflicting words. In particular any one word may be aligned, and any two whose distances agree may be aligned together.

### Seven representatives of weight one

Suppose there is one unit representative at each letter and the remaining weight $E$ is below $r-3$. Assume no mixed pair inside $C$. Any two representatives at distance two on $i$ must be exclusive there. Otherwise the two and the intervening representative would be independent of weight $3>W/r$. On every other site they both touch they must therefore agree, since a one would create a mixed pair.

Consider a site $j$ supplying a three to two representatives adjacent at $i$. Such a site must exist by separation and the assumption of no mixed pairs. In step-two circular order on $i$, mark the representatives touching $j$. There are at least four, since $3+E<r$. Within each run their $j$-labels coincide. Six or more marks give one run. With four or five marks, if there are distinct runs then **every pair of runs** borders a single missing vertex on at least one side. For two runs there are at most three missing vertices in total, for three runs all gaps are single. Across a single gap the boundary representatives have distance three at $i$. If the two runs have labels at distance three at $j$, a common symmetry matches both, impossible since $5+E<2r$. This excludes the required site $j$.

### Checking the possible multiplicities

With seven words the result follows directly. With six singleton labels and one repeated label of mass $s$, independent adjacent pairs give
$$
 2(r-3)<s<(6-r)/(r-1).
$$
For a double this forces a unit word, since $2/r<2(r-3)$, and the remainder is less than $r-3$. For two double labels and five singletons, call the repeated masses $s,t$. Some of the five singletons are adjacent, so $5+s+t>2r$. The lower slice bound implies $s,t>2(r-3)$. Each double has a singleton neighbor. Hence $(r-1)s<5+t-r$ and conversely, giving $s,t<(5-r)/(r-2)<1+1/r$. Thus each contains a unit word and the two excess weights sum to at most $2/r^2<r-3$.

It remains to handle one triple with no unit word. Now $s\le3/r$ and at least two of its words have weight $1/r$ since $1/r+2/r^2<2(r-3)$. All six unit representatives still agree along jointly occupied step-two edges off $i$. This includes an edge straddling the triple in ordinary cyclic order, since the two endpoints and the **whole intervening slice** would otherwise be independent of weight $2+s>W/r$ (use $(r-1)s>6-2r$, which follows already from $r>3$). For an edge from a unit representative to any triple word of weight $1/r$, the intervening singleton gives the same proof using $2+1/r>(6+3/r)/r$.

Choose adjacent unit representatives and a site $j$ supplying a three. At most two unit marks are impossible since $2+3/r<r$. Four or more unit marks give the same run argument as before, using $5+3/r<2r$ for separated runs. With three unit marks the merger inequality forces more than $r-3>1/r$ of the triple at $j$. Add one such mark of weight $1/r$ (the lighter words alone cannot suffice). Now use the four-mark argument. Boundary alignment matches at least $1+1/r$, impossible since $r+1>3+3/r$. This exhausts the cases.

[Replay](../checks/observer.py) checks the differences, actual erasures, run geometry and numerical margins. The result leaves large components and quantitative overlap across different sites unresolved.
