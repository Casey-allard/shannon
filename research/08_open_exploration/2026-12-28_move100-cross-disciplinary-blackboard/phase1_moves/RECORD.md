# Which codes should a contradiction test?

[Move 99](../../2026-12-27_move99-configuration-entropy/LABELS.md) used extra product factors to defeat short cycle tests. [PRESSURE](PRESSURE.md) prices a low-moment witness. We first test the hidden assumption that a cheap witness should exist on any prescribed cut at theta rate. Then we change the quantifier to **strict rate records**. This imposes simultaneous classical constraints on the actual edges, beyond [assigning a separation](../../2026-12-27_move99-configuration-entropy/FLOWS.md) per pair.

## A control with all terminal labels present

Assume $\Theta(C_7)=T$. Write $A_j=\alpha(C_7^{\boxtimes j})$, $d_j=j\log T-\log A_j=o(j)$. For every sufficiently large $k$ one can encode all $7^k$ terminal labels as a separated code $(e(y),y)$ with
$$
 m/k\to\log 7/\log T-1,\qquad D_E+L=o(k),
$$
yet **every** exterior-supported full $7^k\times7^k$ matrix on these labels with normalized sum $\sigma=|\mathbf1^\top W\mathbf1|/7^k>0$ satisfies
$$
 \operatorname{tr}|W|^p\ge \sigma^p(7/T)^k\qquad (p\ge1).
$$
This is a conditional construction. It gives no evidence for equality by itself.

Indeed greedy translates of a maximum terminal code cover all labels using at most
$\lceil (1+k\log7)7^k/A_k\rceil$ translates. Averaging covers at least the fraction $A_k/7^k$ of the remainder each time. Assign each label to its first covering translate. Choose $m$ minimal with $A_m$ at least this ceiling. Since $\log A_m/m\to\log T$, this gives the stated ratio. Give each occupied class its own word of a separated $m$-code. Different classes separate on the exterior and each class separates on the terminal letters.

The confusable exterior graph is a disjoint union of cliques of sizes $s_j\le T^k$. Thus $W$ is block diagonal. If $z_j$ is the absolute pairing with the unit constant vector on a block, then
$\sigma\le\sum_j(s_j/7^k) z_j$. Jensen gives $\sigma^p\le (T/7)^k\sum_j z_j^p$ and each $z_j^p$ is bounded by that block's Schatten power sum. The optimal exterior Gram divided by $T^k$ has all-ones blocks divided by $T^k$, with trace $(7/T)^k$ and norm at most one. Its normalized sum is $e^{-o(k)}$ or greater by Cauchy–Schwarz and the bound on the number of classes. Thus the exponent is sharp for this control.

Consequently a low-moment theorem on **every** prescribed cut, even for systematic encodings with all labels present, would need to defeat this control under its own equality hypothesis. The terminal loss here need only be sublinear. Exact zero loss is a separate question.

## Strict record lengths

Under the same hypothesis there are unbounded lengths $n$ with $R=A_n^{1/n}>A_j^{1/j}$ for every $1\le j<n$, tending to $T$. No finite power of $T$ is an integer. For example the conjugate obtained by replacing $\cos(\pi/7)$ by $\cos(3\pi/7)$ in $7q/(1+q)$ is positive and smaller. Hence no record can be final under equality.

Take a maximum code of such length, $M=R^n$. On its words put an edge whenever the exteriors of length $n-k$ are confusable, for **any** $0<k<n$. For this graph $H$,
$$
 \alpha(H)\le A_{n-k}<M/R^k,\qquad \omega(H)\le A_k.
$$
The first projection of an independent set and the second projection of a clique are separated and injective. Every subset partitionable into $A_k$ independent sets consequently misses more than $M(1-A_k/R^k)$ words. This includes every induced perfect subgraph. In particular no cut of a record has the disjoint-clique form above. For $k=1$ more than $(1-3/R)M$ vertices must be discarded to reach a three-colorable graph, approaching a fraction $0.095750\ldots$.

## Exclusive pairs in every coordinate

For $k=1$ the edges are precisely the pairs separated **only** at the chosen site. Let $h_{ab}$ be the maximum matching between letter slices $a,b$ on these edges and $M_a$ their slice sizes. For cyclic distance $j$ put $h_j=\sum_a h_{a,a+j}$. At every site simultaneously,
$$
 h_2\ge 3M-7A_{n-1},\qquad 2h_3\ge 3M-7A_{n-1}.
$$
Indeed the slices $a,a+1,a+2$ have possible edges only between the outer two. Remove a minimum vertex cover of this bipartite graph, of size $h_{a,a+2}$ by matching duality. At most $A_{n-1}$ vertices remain. Sum over $a$. For $a,a+1,a+4$ take the union of the two distance-three covers and sum. Thus the two matching sums per word exceed $3-7/R$ and $(3-7/R)/2$ respectively, tending in lower bound to $0.89008\ldots$ and $0.44504\ldots$. These are sums over different letter pairs, with possible reuse of vertices. They address the singleton terms in [PRODUCT_COVER](../../2026-12-27_move99-configuration-entropy/PRODUCT_COVER.md) for arbitrary record codes. They do not survive arbitrary sparse edge deletions.

The argument also gives a precise sufficient target. In any putative sequence of strict records tending to $T$, exhibit **one** site and an independent family of at least $M/R$ words in its exclusive graph. Puncturing that site contradicts the earlier record. Taking the best adjacent pair always gives $2M/7$, leaving only $(1/T-2/7)M\approx0.01570M$ at the limit. The required improvement is real. The matching inequalities show why adding leftover vertices from one other slice may fail. A proof must exploit compatibility between sites or other structure of those graphs. The record condition rules out exact product padding, but has no known uniform margin on linear cuts.

**Finite control.** The ten-word square with rows $(02,4,02,4,16,3,5)$ (listing the second letters in order of the first) is separated. After deleting either site the largest separated subfamily has size three. Products of these squares therefore have punctured independence fraction exactly $3/10<1/T$ at every site, since different untouched blocks separate and each fixed choice admits three. The control's rate is only $\sqrt{10}$. Any argument getting the extra fraction from exclusivity alone must explain the rate hypothesis or the strict record condition.

## Selective erasure gives a local constraint

The preceding full-code test changes the length for everyone. [Partial words](EXTERNAL.md#why-the-verification-works) let us erase letters for a chosen set only. This strengthens the necessary condition to one on **every component** without requiring a uniform finite-length gap.

Fix $3<r<T$. If $\Theta(C_7)>r$, some full code has $\sum_x r^{-d(x)}>1$, where $d$ counts fixed positions. Among separated partial codes with this strict inequality take minimum length, then fewest words, then fewest fixed incidences. The converse is the filling recursion in EXTERNAL. Write $w_x=r^{-d(x)}$ and use $w$ for total weight on sets.

For any site $i$ take the graph $H_i$ on words fixed there, with edges between words separated only there. Every nonempty independent set $S$ satisfies
$$
 \boxed{ w(N_{H_i}(S))>(r-1)w(S). } \tag{1}
$$
Indeed erase $i$ on $S$, discard the open neighborhood and leave all other entries alone. Separation persists. A word already free there could never lose its separating position. The weight changes by $(r-1)w(S)-w(N(S))$, which must be strictly negative by minimality.

Consequences for **every** component of every occupied site, with weights normalized within the component:

* Every independent set has mass below $1/r$. In particular each pair of adjacent slices has mass below $1/r$, so each letter has mass above $1-3/r$ by partitioning the other six into adjacent pairs. Every component needs all seven letters. Discarding at least $1-3/r$ of the mass is necessary for three-colorability.
* The two matching bounds hold inside the component with $A_{n-1}/M$ replaced by $1/r$ and fractional matchings with vertex capacities the normalized weights. The proof uses weighted bipartite cover duality, or max flow with the capacities on the two sides and unlimited capacity on the middle edges.
* At a globally shortest word every occupied site needs at least three distinct exclusive neighbors, since none weighs more. These neighbors are disjoint across sites.

More generally select words $S$ and nonempty sets $D_x$ of their fixed letters. For each pair within $S$ require at least one separation outside $D_x\cup D_y$. Let $\partial S$ consist of the unselected words losing every separation from **some** selected word when deleting $D_x$. The same comparison gives
$$
 \boxed{w(\partial S)>\sum_{x\in S}(r^{|D_x|}-1)w_x.} \tag{2}
$$
The charge is a union, so one discarded word pays only once even if many selected words use it. A single-site calculation cannot see this saving. Unlike [B53](../../2026-12-27_move97-localized-extraction/SUBCODES.md), the surviving words gain weight and the retained set need not avoid all mixed pairs on the block. The selected pairs need their own untouched separator.

**Target.** At theta rate $r\uparrow T$, try to violate (2) by correlating choices on distinct sites around common discarded words while checking every two-site conflict. A family that only proves separate inequalities (1) cannot justify summing their right sides against one union. The ten-word square is a negative control for (1) alone. The [pentagon](../checks/supports.py) must also survive at its own threshold. These are necessary conditions, with no proof yet of the required violation.

[Exact checks](../checks/pressure.py) give minimum closed neighborhoods $4,7,10$ at independent sizes $1,2,3$ for both punctures of the ten-word square. Thus it passes (1) even at $r=T$. The pentagon diagonal has minima $3,5$ at sizes $1,2$. In contrast, (2) with one globally shortest word and any two of its fixed positions requires at least **12** words including itself with no separation outside those two positions once $r>\sqrt{11}$. Indeed each weighs at most the selected word, and the total must exceed $r^2$ times that weight. The square product fails this test inside each factor.
