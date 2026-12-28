# Odd cycles forced in each of seven triples

[B74](PRODUCT_COVER.md) defeats a universal attempt to lower all matching costs. Here we keep the **same** matrix on three letter pairs. The earlier [mask example](MASKS.md) concerns changing words inside boxes. We keep the actual words and choose which separating axis certifies each pair. A triple of letters is distinct from a triangle of words.

## Vertex deletions

In the setting of [FLOWS](FLOWS.md), suppose $\Delta=o(k)$ and $k\to\infty$. Assign any one separation per pair, and allow arbitrary removal of $Mk e^{o(k)}$ assigned edges in total across the chosen axes. For all but $o(k)$ of those axes and **each** of the seven triples $A=\{a,a+2,a+4\}$, the induced assigned graph on words with that letter in $A$ requires deletion of at least
$$
 (1/21-o(1))M
$$
vertices to make it bipartite. The exceptional axes may depend on the assignment and deletions.

Indeed on all but $o(k)$ axes there is a feasible $X$ on the remaining edges with total row error $o(M)$. Write $r=R_{02}=2\cos(\pi/7)-1$ and $s=R_{03}=1-r^2$ by the cubic identity in [the checks](checks/allocation.py). By symmetry the sizes of two slices at distance two differ by $o(M)$, since the matrix sum between them equals $r$ times either size up to $o(M)$. This relation connects all letters, so each size is $m+o(M)$ with $m=M/7$.

An independent reviewer improved the initial $0.041$ coefficient with these weights,
$$
 R_A=\begin{pmatrix}1&r&s\\r&1&r\\s&r&1\end{pmatrix},\quad
 v=(1,r,1)^\top,\quad h=(1,3r/2,1)^\top,\quad R_A v=2h.
$$
Restrict $X$ to the three slices and lift $v,h$ to functions constant on each slice. Let $g$ equal $h$ on the retained vertices of a bipartite induced subgraph and zero elsewhere. The row bounds give
$$
 v^\top Xv=2m(2+3r^2/2)+o(M),\qquad g^\top Xv=2\|g\|^2+o(M).
$$
Test $X$ also on $g$ multiplied by the signs of a bipartition. Its quadratic form plus $g^\top Xg$ equals $2\|g\|^2$ by cancellation on every retained edge. Therefore
$$
 0\le (g-v)^\top X(g-v)\le 2m(2+3r^2/2)-2\|g\|^2+o(M).
$$
For deletions $t_1,t_2,t_3$ on the slices this gives
$$
 t_1+(9r^2/4)t_2+t_3\ge(3r^2/4)m-o(M).
$$
Since $9r^2/4>1$, the total is at least $m/3-o(M)$. A **common** deletion set making all seven induced graphs bipartite must have size at least $(3r^2/4)M/(2+9r^2/4)-o(M)$ by summation. The seven colorings may differ.

Individual matchings cannot see this obstruction. Give each letter two copies. Between each pair of separated letters match opposite copies, and take no other assigned edges at this axis. All slices have equal size, all fourteen matchings are perfect, and every component for each letter pair balances. But the graph is bipartite. This really is an assignment on a finite code. Use those letters in the first position and for every other unordered pair add a private coordinate giving its endpoints 0 and 2 and everyone else 1. Only that pair separates there. This example isolates the logical distinction and makes no rate claim.

## Equivalent challenge for prescribed triples

Choose one triple per selected axis. On each such axis color words in the three slices with two colors after setting aside a subset of them. A pair can be assigned freely at any exterior separation or at any separation outside the chosen triple on its axis. At a separation inside the triple it can be assigned if either endpoint was set aside there or their colors differ. Thus a simultaneous assignment leaving those graphs bipartite after the specified vertex deletions exists exactly when each pair passes at least one of these rules. Exceptions are unassigned pairs.

A contradiction would follow if at a rate approaching $T$ we could always achieve mean deletion cost strictly below $1/21$ by a fixed margin per word per selected axis on some linear block, with at most the allowed exceptions. There is no such result.

## A robust product obstruction

Fix a base $B$ of size $N$ and length $d$. At site $i$ and triple $A$ let $h(i,A)$ be the size of **any packing of disjoint triples of base words** whose letters there are exactly $A$ and whose three pairs are separated solely at $i$. No optimality is needed. For $C\subseteq B^q$, $M=|C|$ and $\log(N^q/M)=o(k)$, every simultaneous choice as above costs on average at least
$$
 \sum_{j\text{ selected}}h(i_j,A_j)/N-o(k)
$$
set-aside incidences per word, where $i_j$ is the within-copy site. This includes the allowed sparse exceptions.

First assume complete coverage. Group the selected sites by their index inside the copy, so that a group uses at most one site per copy. In a group, partition those copies into their chosen triples of base words and remaining singletons. Freeze other copies. Each resulting cell is ternary in its $\ell$ active copies. Within it all separations of two words are at changed ternary sites, inside the prescribed triples. Thus at least one changed site either has a set-aside endpoint or has different colors.

At each active site use five orthogonal unit basis vectors, three private letters and two colors. Take the unit handle with coordinates $\sqrt{(1-\epsilon)/3}$ on the letters and $\sqrt{\epsilon/2}$ on the colors for $0<\epsilon<1$. A set-aside occurrence uses its letter vector. Otherwise use the normalized projection of the handle onto the span of its letter and its color. At the separation just described the vectors are orthogonal. The local squared overlaps relative to $1/3$ are $1-\epsilon$ for set-aside occurrences and $1+\epsilon/2$ otherwise.

For a cell with $m$ retained words and average $b$ active occurrences set aside per retained word, Bessel and Jensen give
$$
 (\ell-b)\log(1+\epsilon/2)+b\log(1-\epsilon)\le\log(3^\ell/m).
$$
Average over cells weighted by retained size. As in [PRODUCT_COVER](PRODUCT_COVER.md) the mean right side is $o(k)$ and the mean dimension equals $\sum_{j\text{ in group}}3h(i_j,A_j)/N+o(k)$. For fixed $\epsilon$ solve for mean $b$ and then send $\epsilon$ to zero after the limit in $k$. The ratio $\log(1+\epsilon/2)/\log((1+\epsilon/2)/(1-\epsilon))$ tends to $1/3$. Summing over the fixed number of groups proves the bound. With exceptions, use the same low-cost subset and random priority argument as PRODUCT_COVER. Vertex deletions and colors restrict to the subset, and every pair retained there has an allowed assignment.

[Greedy disjoint packing](checks/allocation.py) finds at least 39 such triples for **every** choice of site and letter triple in the 367-word code. Hence its powers force at least $39/367>0.106$ on average per selected site. This exceeds the necessary $1/21$ threshold even though the base rate is strictly below the project's lower checkpoint. A proof using only a universal cheap coloring of product codes therefore fails. The vertex theorem itself remains valid. No length bound on an odd cycle follows from the proof, and the pentagon has no independent three-letter set to which the argument applies.
