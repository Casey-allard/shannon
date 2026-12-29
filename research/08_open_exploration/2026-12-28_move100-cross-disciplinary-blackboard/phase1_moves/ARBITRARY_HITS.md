# One distribution of codes hits arbitrary sets at the counting rate

[Many orders](MANY_ORDERS.md) controlled binary cylinders. B176 lost compatibility on some planes. Here we use genuine codes and remove the product assumption on the test by rotating conditional probabilities.

Let $G=C_7$, $A_b=\alpha(G^b)$, $c=\Theta(G)$, $N=7^n$. For each large $n$ there is a translation-invariant finite distribution of independent codes $C$ of common size $M=c^{n-o(n)}$ such that for **every** $D\subseteq\mathbb Z_7^n$
$$
 \frac{\min(1,M|D|/N)}{\operatorname{poly}(n)}
 \le \Pr(C\cap D\ne\varnothing)\le\min(1,M|D|/N).
 \tag{1}
$$
The polynomial is uniform. The same lower estimate holds for finding at least $\max(1,M|D|/(4n))$ words in $D$. The upper bound uses the mean. Simultaneity is for one distribution, not one draw.

## Cyclic conditional probabilities

First take $n=bt$ and $M=A_b^t$. For nonempty $D$, draw $X$ uniformly in $D$ and write $p_i$ for the probability of its realized block $X_i$ conditional on its preceding blocks. Their product is $1/|D|$. For every cyclic interval $I$ of the $t$ blocks, with $P_I$ the marginal law,
$$
 \mathbb E[P_I(X_I)/\prod_{i\in I}p_i]\le1 .
$$
For an ordinary interval, conditional on the past the denominator is the conditional mass, so cancellation sums the marginal over a subset of its support. For a wrapping interval cancel the mass of the initial prefix. The remaining ratio is the probability of the final suffix given that prefix divided by its probability given everything before the suffix. The same argument works.

By Markov and a union bound at least half the words satisfy all interval inequalities with ratio at most $2t^2$. For each such word rotate just after a maximum partial sum of $\log p_i+(\log |D|)/t$. Then its first $j$ blocks in this order agree with at most $2t^2 |D|^{1-j/t}$ words of $D$, simultaneously for all $j$. Fix one good rotation per such word. It may depend on the word.

## A tree independent of the test

Choose a uniform cyclic rotation, then independently at each parent use a uniform translate of one maximum block code as the children. First differing blocks separate. Write $q=A_b/7^b$, $\mu=|D|q^t$, $Z=|C\cap D|$. Given any fixed order each word belongs with probability $q^t$. Condition on a good word $x$ belonging and on its chosen order. A word first differing after $j$ identical blocks belongs with probability at most $q^{t-j-1}$ since its subsequent subtree is independent. Hence
$$
 \mathbb E[Z\mid x\in C,\text{ chosen order for }x]
 \le 1+2t^2 q^{-1}\sum_{j=0}^{t-1}\mu^{1-j/t}
 \le K\max(1,\mu),\qquad K=1+2t^3/q.
$$

Count only good words present with their chosen rotation, calling their number $Y$. Then $\mathbb EY\ge\mu/(2t)$ and $\mathbb EY^2\le\mathbb E[YZ]\le K\max(1,\mu)\mathbb EY$. Paley–Zygmund gives
$$
 \Pr(Z\ge\max(1,\mu/(4t)))\ge \min(1,\mu)/(8tK).
$$
This avoids conditioning the order on the test when generating the code.

For general $n$ use $b=\lceil\log n\rceil$, $t=\lfloor n/b\rfloor$ and fix the remaining fewer than $b$ letters uniformly at random, the same for all words. With probability at least $7^{-b}$ we choose a slice of density at least $|D|/N$. This proves (1) since $7^b$ is polynomial and $\log M=n\log c+o(n)$. A final independent uniform translation preserves all estimates.

## Rainbow codes and subspace tests

For any partition into cells $D_i$, some independent code takes distinct labels on at least
$$
 \operatorname{poly}(n)^{-1}\sum_i\min(1,M|D_i|/N)
$$
words, by linearity and taking one representative per hit. In particular a balanced labeling with $M$ labels admits a rainbow independent set of size at least $M/\operatorname{poly}(n)$. The upper estimate in (1) is an ensemble estimate. It need not bound the best code for an unbalanced labeling.

In the diagonal representation with coordinates indexed by draws (repeat in proportion to their rational probabilities), each vertex idempotent has normalized rank $M/N$. The span of images for **any** subset $D$ has normalized dimension at least its trivial counting upper bound divided by a polynomial. Even choosing one subset adaptively after inspecting this representation cannot force exponential loss in that comparison. The single-set proof works on every vertex-transitive alphabet using uniform automorphisms, including the pentagon and the Haemers control. It assumes no linear structure on codes or complementary spectral price. The size uses unknown maximum block codes and gives no numerical improvement.

## Simultaneous hits above the cross-confusability threshold

Fix $\epsilon>0$. A single distribution of common size $M=c^{n-o(n)}$ satisfies, for every $1\le h\le n$ and arbitrary nonempty $D_1,\ldots,D_h$ with
$$
 |D_i||D_j|\ge (4+\epsilon)^n\quad(i\ne j),
$$
the joint bound
$$
 \Pr(\text{distinct witnesses }x_i\in C\cap D_i\text{ for all }i)
 \ge n^{-O_\epsilon(h)}\prod_{i=1}^h\min(1,M|D_i|/N).
 \tag{2}
$$
The distribution can also satisfy (1) with its own $M$ at the level of hits. In particular if every $|D_i|\ge N/M$, the normalized dimension of the intersection of all $h$ surviving spans is at least $\exp(-o(n))$ for $h=o(n/\log n)$. Indeed $7/c\ge7/T>2$, so choose any fixed $0<\epsilon<(7/T)^2-4$ in advance. A single diagonal coordinate counts as a hit in the intersection even when different words witness different sets. The stronger distinctness in (2) is useful here.

### Why two large sets separate robustly

For independent uniform words on $D_i,D_j$ the probability of separating in fewer than $\eta n$ positions is at most $e^{-\eta n}$ for some $\eta>0$ depending only on $\epsilon$. To prove this suppose the event has probability greater than $e^{-\eta n}$ and let $(U,V)$ be uniform on the exceptional pairs. Then
$$
 H(U,V)> n\log(4+\epsilon)-\eta n,\qquad I(U;V)<\eta n
$$
in nats by counting and bounding the marginal entropies. Condition each single-letter pair on the joint past. The sum of conditional mutual informations is at most $I(U;V)$ by the chain rule and conditioning on more past in the two marginal terms. The mean conditional separation probability over sites and histories is at most $\eta$.

For a one-letter law with zero mutual information and zero separation probability, the support is a rectangle of cross-confusable symbols of area at most four. Indeed one fixed symbol allows three partners, two distinct symbols allow at most two common partners and three allow at most one. Hence entropy is at most $\log4$. By compactness and continuity, when mutual information plus separation probability is at most $\sqrt\eta$ the entropy is at most $\log4+o_{\eta\downarrow0}(1)$. The other histories and sites have total weight at most $2\sqrt\eta$ and entropy at most $\log49$. Averaging and applying the chain rule contradicts the joint entropy lower bound for sufficiently small $\eta$.

### Separating the branches

Choose a uniform seed of $s=\lceil K_\epsilon\log n\rceil$ positions. On it choose $n$ uniform independent words conditioned on pairwise separation. This conditioning has positive probability by the union bound $n^2(3/7)^s$ for failure before conditioning. For each of these $n$ branches independently append the tree in (1) on the remaining positions, of size $M_0$. Thus $M=nM_0$. The distribution is translation invariant.

For the analysis only, draw independent uniform representatives from the $D_i$. With probability at least $3/4$ over representatives and seed for all sufficiently large $n$, their seed projections separate pairwise and each projection has a fiber in its own set of size at least $|D_i|/(8n7^s)$. Indeed the failure per pair is at most $e^{-\eta n}+(1-\eta)^s$, and small fibers contain at most a fraction $1/(8n)$ per set. Choose $K_\epsilon$ sufficiently large. Thus at least half the seeds admit a fixed such list of projections.

Before conditioning, guessing that list on the first $h$ branches costs $7^{-sh}$. The remaining random seed words respect all separations with conditional probability at least $1-n^2(3/7)^s\ge1/2$, so conditioning on separation preserves a lower bound $7^{-sh}/2$ for the list. Each branch now has expected hits in its designated fiber at least
$$
 M_0 |D_i|/(8nN)=M|D_i|/(8n^2N).
$$
Apply (1) independently to these fibers and multiply. This proves (2). All probabilities are rational. In the diagonal model this is simultaneous over every eligible list of sets, including adaptively chosen lists.

Thus even joint span tests with these sizes cannot force an exponential deficiency below the product in (2) at sublinear orders $h=o(n/\log n)$. Smaller sets need not admit distinct witnesses, as identical singletons show. The result leaves signed combinations, conditional ratios and constraints that force **the same** witness across several tests open. The rectangle threshold here uses the heptagon. For the pentagon the same rectangle count works with its own rate. No general rectangle threshold for Haemers graphs is assumed.
