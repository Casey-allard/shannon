# Simultaneous labels and two maximum formulas

[B177](ARBITRARY_HITS.md) selected representatives for one balanced partition. A distinct label in one partition need not survive selection for another. We control many overlapping constraints at once, even after earlier color classes have been removed.

Let $G$ be any fixed nonempty finite simple graph, $G^n$ its strong power. On its words take any family of sets of maximum size $D=D_n$, each word in at most $L=L_n=\exp(o(n))$ sets. Include all singletons, increasing the load by at most one. Form $J_n$ by adding all edges within each set to $G^n$. For either
$$
 p(X)=\chi(X)\qquad\text{or}\qquad p(X)=\vartheta(\overline X)
$$
we have
$$
 \boxed{p(J_n)=\exp(o(n))\max\{p(G^n),D\}.} \tag{1}
$$
The lower bound with factor one follows from inclusion and the largest added clique. All upper errors below are uniform in the family for a given load bound. The result concerns whole-word constraints that can change with $n$. For the chromatic formulation of zero-error source coding see [Piovesan, Chapter 8](https://eprints.illc.uva.nl/id/eprint/2139/1/DS-2016-09.text.pdf#page=138). We use multiplicative bases rather than their logarithms.

## One coordinate order for many incidences

For any nonempty subset $W$ of words, some coordinate order and at least half the words $x\in W$ satisfy the following simultaneously. For every incident set $F$ and every prefix of $k$ ordered positions,
$$
 |\{y\in W\cap F:y\text{ agrees with }x\text{ on the prefix}\}|
 \le e^{o(n)}D^{1-k/n}. \tag{2}
$$

Choose a uniform incidence $(U,F)$ with $U\in W\cap F$. Given $F$, $U$ is uniform there. In the original order let $p_i$ be the conditional probability of the realized letter given $F$ and preceding letters, and $w_i=-\log p_i$. Their sum is $\log |W\cap F|$. For any fixed subset $S$, writing $P_S$ for the marginal given $F$,
$$
 \mathbb E[P_S(U_S)/\prod_{i\in S}p_i\mid F]\le1.
$$
Replace the conditional letter laws on $S$ by the laws given only earlier selected letters and $F$, keeping the other laws unchanged. The ratio is the likelihood ratio of this sequential distribution to the original on its support, which proves the inequality even with zeros. Conditional laws on unreachable histories may be defined arbitrarily.

For an error scale let $a=\log(2nL)/n$, $B=a^{-1/8}$ and $\delta=a^{1/8}$. Truncating $w_i$ at $B$ loses in total at most $\delta n$ except with probability at most
$$
 e^{-\delta n}(1+|V(G)|e^{-B})^n .
$$
Indeed the conditional exponential moment of $(w_i-B)_+$ is the sum of $\max(p,e^{-B})$ over positive letter probabilities. For an independent uniform order, [Hoeffding's inequality without replacement](https://arxiv.org/pdf/1309.4029) bounds the probability that a given nonempty prefix captures less than its proportional share of the truncated weights minus $\delta n$ by $\exp(-2\delta^2 n/B^2)$. Markov bounds the probability of a subset likelihood ratio above $e^{\delta n}$ by $e^{-\delta n}$ for each random prefix. The sum over prefixes and the truncation error is $o(1/L)$, since $\delta^2/B^2=\sqrt a$.

Consequently all prefix marginal masses are at most $e^{3\delta n}|W\cap F|^{-k/n}$ except on a fraction $o(1/L)$ of incidences in expectation over orders. Multiplication by the fiber size gives (2). There are at most $L|W|$ incidences. Discarding every word with any bad incidence leaves at least half for some order.

## Chromatic number

Put $R=\lim_b\chi(G^b)^{1/b}$, which exists by submultiplicativity. Use blocks of length $b=\lceil\sqrt n\rceil$ and a final shorter block if needed. At each parent independently choose a uniform color class of an optimal coloring of the next block power as the children, in the order of (2). The tree gives an independent set in $G^n$ by the first differing block. Every word enters with the same probability $q=R^{-n}e^{o(n)}$. Every suffix starting at a block boundary of length $\ell$ likewise has inclusion probability $R^{-\ell}e^{o(n)}$ uniformly. This follows by summing block log costs, since the last block costs $O(b)$.

Keep only good words in $W$. Conditional on such an $x$ entering, a word diverging in the block after $k$ letters enters with probability at most $R^{-(n-k)}e^{o(n)}$ by independence below the divergence, absorbing the missing block. By (2), summing over divergence blocks and the at most $L$ incident sets gives conditional expected added degree at most
$$
 e^{o(n)}\max_k (D/R^n)^{1-k/n}\le e^{o(n)}\max(1,D/R^n).
$$
Give the surviving vertices independent continuous priorities and keep local minima. Jensen on the reciprocal of one plus degree gives
$$
 \alpha(J_n[W])\ge e^{-o(n)} |W|/\max(R^n,D).
$$
Greedy removal colors the whole graph with at most an additional logarithmic factor in its order. This proves (1) for $\chi$. Independent review supplied the arbitrary-graph coloring tree and incidence extension.

## Complementary theta

Write $r=\vartheta(\overline G)$. Use the standard theta dual in the form $K\succeq r^{-1}\mathbf1\mathbf1^\top$, with diagonal one and zeros on edges of $G$. Indeed for a symmetric matrix $B$ equal to one on the diagonal and edges, $\lambda_{\max}(B)\le r$ is equivalent to this condition on $K=(rI-B+\mathbf1\mathbf1^\top)/r$. We write $J$ for the all-ones matrix below.

In the order of (2) build $K_0=[1]$ and
$$
 K_\ell=I\otimes(K_{\ell-1}-r^{-(\ell-1)}J)+K\otimes r^{-(\ell-1)}J .
$$
Thus $K_\ell\succeq r^{-\ell}J$, with diagonal one. It vanishes on strong edges because the first differing position is an edge. A pair first differing after $k$ letters has entry of magnitude at most $r^{-(n-k-1)}$ since $|K_{ij}|\le1$.

Restrict to the good part of $W$. Let $E$ retain just the off-diagonal entries on pairs in common added sets. By (2) its absolute row sums are at most $H=e^{o(n)}\max(1,D/r^n)$, taken uniformly over all stages. Hence $HI-E\succeq0$. Replacing the restricted matrix by
$$
 (K_n-E+HI)/(1+H)
$$
gives a certificate at cost $(1+H)r^n$ for this part. Remove the good half and repeat. At most $O(1+n\log |V(G)|)$ parts suffice. Take the block diagonal certificates, which vanish also across parts. Their costs add by Cauchy–Schwarz on the part sums. Since $\vartheta(\overline{G^n})=r^n$, this proves (1).

## Consequences at the heptagon

Let $c=\Theta(C_7)$, $T=\vartheta(C_7)$, $N=7^n$. By translating a maximum independent set, the chromatic number of the power lies between $N/A_n$ and $(1+\log N)N/A_n+1$ where $A_n$ is its independence number (greedily cover the average fraction of remaining vertices). Thus $R=7/c$. If the added sets include a partition into equal classes of size $D$, the formulas imply
$$
 \alpha(J_n)=e^{o(n)}\min(c^n,N/D),\qquad
 \vartheta(J_n)=e^{o(n)}\min(T^n,N/D).
$$
Indeed the coloring supplies the first lower bound and $\vartheta(J_n)\vartheta(\overline{J_n})\ge N$ the second. Restriction to the original graph and the clique cover give the upper bounds. For $D\le(7/T)^n e^{o(n)}$ both conclusions hold without a partition.

* For any $e^{o(n)}$ maps with at most $(7/T)^n e^{o(n)}$ words in each fiber, a **single** independent set of size $c^{n-o(n)}$ is injective under every map. All words can even be partitioned into $(7/c)^{n+o(n)}$ independent sets injective under every map. Each class can have near-capacity size by the argument below. One can replace $T$ by $c$ for the code conclusions.
* In particular all cyclic windows of length $\lceil n\log_7 T\rceil$ can be made simultaneously injective. Under equality the density of the projected code is $e^{-o(n)}$ in every such window. This does not give surjectivity.
* For [Move 98](../../2026-12-27_move98-quotient-fibers/FIBERS.md) on $n=3m$ letters impose injectivity on the quotient $\pi^m$ with $\pi(a,b,c)=(b-2a,c-3a)$. Its fibers have size $7^m<(7/T)^{3m}$. Hence the maximum domain of a **single-valued** lift has size $c^{3m-o(m)}$. Equivalently one may use only labels $t(x)\in\mathbb F_7^m$ subject to $t(y)-t(x)\ne\nu(y-x)$ on every distinct confusable quotient pair. This follows from uniqueness of a ternary displacement above such a pair. The same code can satisfy the window conditions and any prescribed subexponential family of further full-rank linear projections of the quotient onto $\lceil 3m\log_7 T\rceil$ symbols, since $T^3<49$. No dense-fiber premise survives as a necessary condition for capacity.
* A strict upper route is to choose arbitrary additions in this range and prove that over one field $h(\overline{J_n})^{1/n}$ stays strictly above $7/T$ along an unbounded sequence. Indeed $h(\overline{J_n})\le\chi(J_n)$ by the matrix equal to one within each color class and zero elsewhere, and (1) transfers the resulting gap back to $c$. Here $h$ is fractional Haemers. Applying complementary theta in place of $h$ provably cannot supply that improvement. The missing inequality concerns oblique fits of the augmented graph. There is no presumption that they obey a maximum formula.

The same two maximum formulas hold for the pentagon, where ordinary and nonlinear keyed powers remain consistent with its known rate. They do not assume Haemers and theta coincide or select a complementary spectral price in W32.3. No new numerical bound on $c$ follows.

## Balancing all color classes

An independent reviewer supplied this strengthening for $D\le(7/c)^n e^{o(n)}$. Refine a coloring from (1) by first letter into $K=(7/c)^{n+o(n)}$ classes. Set
$$
 m=\left\lfloor\frac{N}{n(K+LD)}\right\rfloor=c^{n-o(n)}.
$$
Fill each class smaller than $m$ up to $m$ once. If its original first letter is $a$, take the needed words from a single untouched or previously depleted donor class of original first letter $a+2$, still of size at least $2m$ before this transfer. The total available on that letter is at least $N/7-3Km$, since transfers move at most $Km$ words and small or already filled classes account for at most $2Km$ untransferred words there. Original strong edges are impossible across those first letters. At most $mLD$ candidates share an added set with the receiving class. Since $Km+mLD=o(N)$, some donor supplies at least $m$ compatible candidates. No donor becomes small and all classes stay independent. Finally split into groups of sizes between $m$ and $2m$. Thus the guarantee holds simultaneously on **every** member of a partition into near-capacity codes.
