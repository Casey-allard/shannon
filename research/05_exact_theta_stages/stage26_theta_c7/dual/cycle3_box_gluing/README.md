# Cyclic gluing by disjoint boxes

The blackboard asked how much freedom remains when adjoining coordinates to an **arbitrary** independent code. The one-coordinate answer involves lengths of odd runs on a cycle. Several new coordinates admit a joint description by disjoint side-two boxes. This gives a finite variational identity, a construction algorithm, and an explicit target for an asymptotic upper proof. The target remains open.

## Exact identity

Let $H$ be any nonempty finite graph, let $m\ge1$, and let $P=\mathbb Z_7^m$. Confusability in a graph includes equality. For $s\in P$, the prefix clique $Q_s=s+\{0,1\}^m$ contains $2^m$ mutually confusable prefix words. Independently choose an inclusion-maximal independent set $Y_s$ of $H$ at each $s$. For $x\in V(H)$ write $J_x=\{s:x\in Y_s\}$. Let $\nu_m(J)$ be the maximum number of disjoint translates of $\{0,-1\}^m$ contained in $J\subseteq P$. Set $d_m(J)=|J|-2^m\nu_m(J)$. Then

$$
\alpha(C_7^{\boxtimes m}\boxtimes H)
 =\max_Y\sum_x\nu_m(J_x)
 = 2^{-m}\max_Y\left(\sum_s|Y_s|-\sum_x d_m(J_x)\right).
$$

To obtain the upper inequality, start with any physical independent code of pairs $(r,x)$. The union of the suffix sets over all $r\in Q_s$ is independent in $H$, as all those prefixes are confusable. Extend it to $Y_s$. Each occurrence of suffix $x$ at prefix $r$ uses the indices $r-\{0,1\}^m\subseteq J_x$. Two occurrences of this same suffix must have nonconfusable prefixes. Equivalently, their boxes of used indices are disjoint.

Conversely, for each $x$ choose any disjoint packing of its boxes in $J_x$ and include $(r,x)$ at the corresponding centers. Pairs with the same $x$ are separated by the disjointness condition. Pairs with different suffixes and confusable prefixes use a common index $s$, and their suffixes belong to the same independent set $Y_s$. This proves independence of the whole code, for any simultaneous choice of the per-suffix packings. The final equality follows by counting all incidences $x\in Y_s$. The independent-set intersections entering this identity must be realized on one common graph $H$. The archive illustrates why the completions are inclusion-maximal. Of the 81,095 independent nine-sets in the heptagon square, 73,157 cannot extend to a maximum ten-set. In the cube the archive gives explicit maximal 32-sets below the maximum of 33. Requiring all completions to have maximum cardinality would omit feasible physical codes. [Stage 21 holonomy and transfer analysis](../../../../02_discovery_stages/stage21/cycle1/wedge_c_c1.md)

For $m=1$, the boxes are dominoes on the seven-cycle. Each odd connected component of $J$, including $J=P$, leaves one uncovered site. Thus $d_1(J)$ is exactly the number of odd components. For $m=2$, each allowed box is a $2\times2$ square. The row-wise sum of odd component counts and the corresponding column-wise sum each lower-bound $d_2(J)$. They can both be strict. The full $7\times7$ grid has seven odd rows and columns but has room for exactly ten squares, so its deficit is nine. [Formal proof of the square independence number](../../../../../ShannonC7/SmallPowers.lean)

## Rate target and finite falsifier

Write $A_n=\alpha(C_7^{\boxtimes n})$ and $A_0=1$. For $m=2$, the minimum over realizable completions of the following normalized loss is exactly $D_n=49-4A_{n+2}/A_n$,

$$
\frac{1}{A_n}\left[\sum_s(A_n-|Y_s|)+\sum_x d_2(J_x)\right].
$$

A pointwise lower bound $D_n\ge5$ would imply $A_{n+2}\le11A_n$. It fails at $n=3$. The exact cube number is 33, and the archived independent code in five coordinates has 367 words. Consequently $D_3\le149/33<5$. A first test of any proposed local penalty is whether it accounts for these 367 words. [Exact cube number](../../../../../ShannonC7/AlphaC7Cube.lean) · [Five-coordinate physical seed](../../../../02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt)

An **amortized** hypothesis survives this falsifier. If $\liminf_{t\to\infty}t^{-1}\sum_{j=0}^{t-1}D_{2j}\ge5$, the arithmetic–geometric mean inequality applied to $A_{2j+2}/A_{2j}$ gives $\Theta(C_7)^2=\lim_t(A_{2t}/A_0)^{1/t}\le11$. This would improve the Lovász upper bound. More generally any lower bound for this limiting average strictly above $49-4\vartheta(C_7)^2$ suffices. Independent-set realizability in adjacent powers would have to supply a bound on this average. Single-grid odd counts and the finite identity by themselves do not do so.

The existing upper bound already implies a weaker average loss. Put $r_j=A_{2j+2}/A_{2j}$, $l=10$ and $u=49/4$. Taking a product with the optimal square proves $r_j\ge l$, and the gluing identity gives $r_j\le u$. The chord bound for the exponential on $[\log l,\log u]$ yields $r_j\le l+(u-l)\log(r_j/l)/\log(u/l)$. The average of $\log r_j$ telescopes to $2\log\Theta(C_7)$ in the limit. Substituting Lovász gives a rigorous lower bound for the limiting inferior of the average $D_{2j}$ of
$$49-4\left[l+(u-l)\frac{\log(\vartheta(C_7)^2/l)}{\log(u/l)}\right]\simeq4.745321.$$
The threshold for a strict improvement by the mean-loss test is $49-4\vartheta(C_7)^2\simeq4.972337$. This separates the contribution already present in Lovász's theorem from the additional geometric estimate the gluing program needs.

## Why the underlying suffix graph matters

If $H$ is the complement of the prefix graph $P=C_7^{\boxtimes m}$, take $Y_s=Q_s$. These are maximum independent sets in $H$, since a clique in $P$ uses at most two adjacent symbols in each coordinate. Each signature $J_x=x-\{0,1\}^m$ is exactly a single box. Both the unused bag volume and the packing deficit vanish. The diagonal code realizes all $7^m$ words, and the identity gives the matching upper bound. This is the finite-power analogue of the archive's complement-product theorem. It rules out a graph-independent loss argument even if *every* chosen suffix set has maximum cardinality. Any positive loss for the heptagon must distinguish an actual strong power of $C_7$ from its prefix complement. [Archived complement-product theorem](../../../../../ShannonC7/ContinuousTorusAndCatalytic.lean)

In fact, for any physical code, before extending the suffix sets, each raw $J_x$ is already a disjoint union of exactly the boxes assigned to its occurrences. Hence its raw packing deficit is zero. Maximal completion makes further occurrences possible and can create uncovered cells. The sum of unused maximum-set volumes and irreducible uncovered cells is the quantity the variational identity controls.

## Physical test

The checker takes the archived 108-word and 367-word codes and tries each pair of prefix coordinates. For each square it extends the inherited suffix set to a maximal independent set with a seeded order. It then solves every allowed prefix packing by exact include/exclude recursion. Finally it reconstructs physical words and compares every distinct pair. All six projections of the 108-word code reproduce 108 words. All ten projections of the 367-word code reproduce 367. The measured uncovered volume ranges from 9 to 51 for the first seed and from 22 to 43 for the second. Different completions can change the seed-size and uncovered terms while leaving their difference constant. Optimization jointly over completions, or after altering the inherited seed, remains a construction problem. [Integer checker](replay.py) · [Per-projection results](result.json)

Run `python3 research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/replay.py` from the repository root and compare its JSON to the committed result.

## Promoting a family of suffixes to complete cycles

A coupled substitution on the 367-word seed chooses an independent set $T$ of four-coordinate suffixes. Remove every incumbent word with a suffix confusable with some $t\in T$. Let $N(T)$ be the number removed. Over each $t$, make all seven one-coordinate prefixes available. These new fibers induce disjoint heptagons, and every retained seed word is physically separated from them. Writing $x=\Theta(C_7)$, tensoring the resulting pieces gives

$$x^5\ge367-N(T)+|T|x.$$

For example, in $r$ copies of the pieces, sequences using a cycle piece $k$ times admit $A_k$ independent choices for those positions. The remaining positions each choose a retained seed word. Summing over all type sequences and taking roots proves the inequality, using $A_k\ge c_\varepsilon(x-\varepsilon)^k$ for all $k\ge0$ and letting $\varepsilon$ decrease to zero. At the current lower endpoint $L$, a new lower bound from this certificate would require $367-N(T)+|T|L>L^5$.

We tested arbitrary subsets of every translate of the archived 108-word four-coordinate code, for each of the five choices of the prefix axis. For each fixed candidate family, send 3,260 units of integer flow from each candidate through the incumbent words it would remove. An incumbent accepts at most 1,000 units. Every one of the 12,005 networks admits the full flow, giving $N(T)\ge3.260|T|$ for **every** subset of each tested family. Since $L<3.260$ and $367<L^5$, these promotions cannot advance the current certified lower endpoint. The flow checker verifies capacity, antisymmetry, conservation and the value at both terminals using integers. Other center packings or changes to retained seed words escape this experiment. [Reproducible flow check](check_fiber_substitutions.py) · [Four-dimensional donor](../../../../02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt)

## Which suffix sections can realize zero loss?

Let $a=\alpha(H)$ and take a physical code with suffix section $C_r\subseteq V(H)$ at prefix $r$. Put $c_r=|C_r|$. Write $e_s=a-\sum_{r\in Q_s}c_r\ge0$ for the unused space in its raw clique bag. Distinct sections over a common prefix clique are disjoint and have independent union. The total raw slack is $E=7^m a-2^m|I|=\sum_s e_s$.

The clique-sum operator on the odd prefix torus is $B=\prod_j(1+S_j)$, with $S_j$ the shift by one along coordinate $j$. Since $S_j^7=1$, $(1+S_j)^{-1}=(1-S_j+S_j^2-\cdots+S_j^6)/2$. Inverting $Bc=a-e$ gives $|2^m c_r-a|\le E$ for every section, since every component of $2^mB^{-1}e$ is a signed sum of all $e_s$. At zero loss all sections therefore have size $a/2^m$. In particular $2^m\mid a$. Equal bag sizes alone would leave out this arithmetic and the simultaneous compatibility required of the sections.

For $m=1$ this gives an exact finite realizability test. If $a$ is even, form a graph on independent $a/2$-subsets of $H$. Join two sets when they are disjoint and their union is an independent $a$-set. Zero loss occurs precisely when this graph admits a closed walk of length seven. In one direction take the physical sections around the prefix cycle. In the other, any such walk gives a physical code by placing its seven sections in order. If $a$ is odd, zero loss is impossible. Neither this divisibility test nor the closed-walk reformulation currently controls a positive fraction of the available mass as the suffix dimension grows.

The description of strong-product independence through independent-set-valued maps with disjoint, compatible fibers already appears in work on the relative fractional independence number. Alipour, Gohari and Taziki optimize a ratio over arbitrary auxiliary graphs. Hales proved the corresponding fractional independence formula with a single-vertex reference graph. The box identity above recasts fiber compatibility using packings inside signatures for one prescribed suffix graph. Its proposed asymptotic loss concerns only suffixes that are physical heptagon powers. The archive also treats consistency of equality-case matchings around a cycle. [Alipour, Gohari and Taziki, definitions 3–4 and theorem 1](https://arxiv.org/abs/2307.06155) · [Hales, *Numerical invariants and the strong product of graphs*](https://doi.org/10.1016/0095-8956(73)90014-2) · [Stage 21 equality case](../../../../02_discovery_stages/stage21/cycle1/wedge_c_c1.md)
