# Optimal rounding by retaining coordinates

[G80](../G80.md) proposes extracting a genuine code from a high mixed-kernel value. Unlike [G47](PRODUCT_PRICES.md#g47-audit-and-generalization) the starting object here is pair energy on an arbitrary probability law. Allow arbitrary correlations, arbitrary filters and a different subset of retained letters in each term. **B168** determines the exact loss of this conversion at a fixed price. It does not bound all conversions.

Write $Q=I+A(C_7)$, $L=I+uA(C_7)$ with $u=1/(2\cos(\pi/7))$ and $T=7/(1+2u)$. Let $\Psi(k,m)$ be the reciprocal minimum energy on probability vectors for $Q^{\otimes k}\otimes L^{\otimes m}$. Call the last $m$ letters soft. Fix $3\le r\le7/2$.

For any $R\subseteq[m]$ let $Q_R(x,y)$ indicate confusability of the retained soft letters $x_R,y_R$. Choose finitely many pairs $(R,g)$ with $g$ any nonnegative function on the soft words, allowing repeated sets. Require entrywise
$$
 \sum_{R,g} g(x)g(y)Q_R(x,y)\le L^{\otimes m}(x,y).
$$
Then the maximum of
$$
 \sum_{R,g} r^{-|R|}\left(7^{-m}\sum_x g(x)\right)^2
$$
is exactly $c(r)^m$, where
$$
 c(r)=(2-2u)\frac27+(2u-1)\frac1r.
$$

### Meaning of the price

Filter a joint law by $g$ and project to the first $k$ letters and the retained soft letters. For mass $z$ the resulting ordinary confusability energy is at least $z^2/A_{k+|R|}$ by Motzkin–Straus, with $A_j=\alpha(C_7^{\boxtimes j})$. Equivalently, merging two confusable positive entries onto one endpoint can only decrease energy for at least one choice, eventually leaving an independent support. If $A_j\le r^j$ this gives $r^{-k-|R|}z^2$. Translate the entire family uniformly on the soft coordinates and average. Mean mass is the uniform mean of $g$, so Jensen gives
$$
 \Psi(k,m)\le r^k c(r)^{-m}
$$
using an optimal family. Conversely a strict violation gives an actual code exceeding $r^j$ at some $k\le j\le k+m$ by the same merging argument. For the uniform soft marginal Jensen is exact, so no family can guarantee a larger normalized sum of squared masses for all laws. The dual below bounds that sum even before averaging in this uniform case. It does not require that the uniform marginal occur at a mixed optimum.

### Matching bounds

Use $L=(2u-1)Q+(2-2u)(I+A/2)$. Keep the first term and use $I+A/2=\frac12\sum_e 1_e1_e^\top$ over edges for the second, retaining no letter there. Absorb coefficients by square roots in $g$. Tensoring gives the stated price.

For the converse choose $a+b=2$, $a+2b=7/r$ and set $D=aI+bA$. Thus $0\le b\le1/3$ and $D$ is a sum of nonnegative rank-one matrices on edges and singletons, using coefficient $b$ on edges and $a-2b$ on singletons. Its tensor power on $R$ has minimum probability energy $r^{-|R|}$ by positive semidefiniteness and constant row sums. On any product of edges its restriction has minimum energy one, since the two-letter block is positive semidefinite with row sum two.

For each nonzero term of the packing, two support words confusable on $R$ must be confusable everywhere by entrywise domination. Expand $D^{\otimes R}$ in the edge and singleton decomposition. In a rank-one term $vv^\top$, all words with $g(x)v(x_R)>0$ are confusable on $R$, hence their remaining coordinates lie in a product of edges. The remaining $D$ factors then give energy at least the squared mass of these reweighted words. Summing over $v$ and applying the full minimum on $R$ gives
$$
 \sum_{x,y} D^{\otimes m}(x,y)g(x)g(y)Q_R(x,y)
 \ge r^{-|R|}\left(\sum_x g(x)\right)^2.
$$
Here $Q_R=1$ whenever the retained $D$ factors are nonzero. Summing and dividing by $7^{2m}$ gives at most $((a+2ub)/7)^m=c(r)^m$ as claimed.

### Consequence for the proposed search

For $r$ from the audited lower bound through $T$ one has $T^2c(r)<r$. Indeed $T<3.318$, $2u-1<0.11$ and $r>3.25$ give $c(r)<2/7+0.11(1/3.25-2/7)$. Thus even $\Psi(m,m)=T^{2m}$ would miss the sufficient threshold. Ordinary projection rounding based solely on that value cannot justify G80's proposed balanced search. A specific law might still have unusually large filtered masses or a better conversion.

At $r=\Theta(C_7)$ this also gives
$$
 \frac{\Psi(k,m)}{T^m}\le \Theta(C_7)^k\,[T c(\Theta(C_7))]^{-m}.
$$
Along $m=o(k)$ the normalized $k$th root therefore converges to capacity by the product lower bound. At positive soft fraction there is a real loss in the estimate, with $Tc(T)\approx0.95363$. On $C_5$ the same construction at $r=\sqrt5$ uses $a+b=2$, $a+2b=\sqrt5$ and valid nonnegative factors. Its conversion also loses even though square codes attain theta. The loss diagnoses the method only.

### Changing the labels

Allow a new string $h(x)$ of length $j$ in place of $x_R$, priced at $r^{-j}$. Confusable new labels on the support must still imply confusable inputs. The independent reviewer supplied the following extensions, checked here.

* The dual still holds if some $j$ input positions $R$ satisfy $d_H(x_R,y_R)\le d_H(h(x),h(y))$ on supported pairs with confusable new labels. Indeed on those pairs the retained $D$ factors dominate the product of $D$ on the new labels since $a>b$. Expand that latter product on edges and singletons and use the same remaining-clique argument.
* A single violation of
$$
 \sum_{x,y} g(x)g(y)D^{\otimes m}(x,y)Q^{\otimes j}(h(x),h(y))
 \ge r^{-j}\left(\sum_x g(x)\right)^2
$$
strictly improves the optimum for the enlarged family. Average the violating term over independent input dihedral symmetries and coordinate permutations. On confusable pairs the invariant kernels have dimension $m+1$ by distance, and everything vanishes off them. Symmetrized products of $Q$ and $I+A/2$ with each possible count form a basis by taking the symmetric power of an invertible two-dimensional basis change. All coefficients of the original expansion are positive, so subtract a small multiple of the average from the budget, fill the remainder exactly in that basis, then add back the averaged terms. Each basis packing attained its dual price. The new terms earn strictly more. Conversely the inequality for all terms suffices by summation.
* For $r<7/2$ validity for all lengths and all new labels implies $\Theta(C_7)\le r$. Take an independent code of size $N$ on $j$ letters. On a binary edge cube of $qd$ soft positions use $q$ disjoint blocks of length $d$, with $2^q\ge N$. Use $N$ distinct block-parity strings, giving their classes equal mass, uniform within each, and assign a distinct codeword to each class. Only within-class pairs contribute. Each block with prescribed parity has energy $1+(a-1)^d$, since the binary block matrix has eigenvalues $2$ and $2(a-1)$ and the conditional density is one plus or minus the parity character. Hence the left side is $(1+(a-1)^d)^q/N$. Send $d$ to infinity for fixed $q$. This forces $N\le r^j$.

Thus a general extension below theta would give an unrestricted upper bound. The converse remains open. For support inside a single edge cube the inequality follows from $A_j\le r^j$ by expanding the entire $D$ product into nonnegative rank-one terms, applying Motzkin–Straus to the reweighted label law in each, then using minimum cube energy one. A counterexample at $T$ must use more than a clique.

### A complete test for full label range

Here is a further reduction. Suppose $A_t\le r^t$ through $t=j$, automatic at $T$. If every label occurs on the support, the dual inequality holds. It also holds for **any** range when $j=1$. More generally the following argument works whenever the sets of possible input words over the used labels can be extended to nonempty sets over every label while keeping the confusability implication.

Over each label take all the associated input words, using an extension if necessary. On the graph of these occurrences join any two with confusable labels, including within a label. In each input coordinate an oriented edge has a unique increment in $\{-1,0,1\}$ representing the change modulo seven. These increments sum to zero around triangles and squares since the total is divisible by seven and has absolute value at most four.

Choose one representative per label. If some axis cycle of seven steps winds in this input coordinate, every step has the same sign. Any representative over a transversely neighboring point at position $i$ must be adjacent or equal to all three consecutive values around $i$. Its only choice is the middle one. Iteration across the transverse torus, also allowing alternative representatives on the line itself, shows this coordinate is a fixed rotation or reflection of that one label coordinate.

Otherwise the increments integrate to an integer potential. Indeed split diagonal steps into axis steps through triangles, commute steps by squares and cancel reversed steps. A closed path then reduces to full axis turns, each of sum zero. Alternative representatives attach by their within-label increment, with triangle identities ensuring agreement on all edges. Taking parity gives a binary coordinate preserving equality and inequality on every edge. This step uses the full range to fill the squares.

Suppose $s$ distinct label coordinates were copied with multiplicities $l_1,\ldots,l_s$. On confusable pairs the remaining folded factors form a binary cube matrix with minimum energy one and a nonnegative rank-one decomposition. Each copied label coordinate contributes the matrix with diagonal $a^{l_i}$ and adjacent entries $b^{l_i}$, zero otherwise. This too has an edge and singleton decomposition. Its minimum energy is $(a^{l_i}+2b^{l_i})/7\ge1/r$ since $a^2\ge a+2b$ for the stated range and $a>1$. Expand all these factors. The only remaining test is confusability on the other $j-s$ label positions, costing energy at least $1/A_{j-s}$ in each term after mass normalization. Summing the squared masses costs at least $r^{-s}$ by the constant row sums and positive semidefiniteness of the combined folded and copied factors. This proves the bound.

If $j=1$ and some label is absent, each adjacent pair of labels covers at most one input edge per coordinate. To see the fold even when a single missing label leaves two end sets, take the path of six remaining positions. Its five consecutive pairs cover every occurrence, including within a label, by at most five input edges in each coordinate (an empty pair needs none). A proper subgraph of a seven-cycle is bipartite. Fold it to binary and apply the same argument with $s=0$.

Thus any violating term at theta requires a partial range in at least two letters with no such extension. The actual obstruction to folding is a closed walk with odd winding in an input coordinate that is not a copied label.
