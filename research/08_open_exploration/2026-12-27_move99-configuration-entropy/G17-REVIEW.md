# G17 review of binary auxiliary labels

[Gemini's brief](G17.md) returned via agy. No construction or obstruction settled the fixed linear dimension question. The universal trace argument and list bound were already in [BINARY](BINARY.md). The following conclusions survive review.

## Independent labels fail even for a preselected physical family

Let $p=|S|/2^d$ for a nonbipartite binary translation graph of shortest odd cycle length $g>L\ge3$. A vertex has at most two neighbors on such a cycle. The cycle is chordless, and for an outside vertex with at least three neighbors some consecutive arc between neighbors has odd length. The other arcs have length at least two since triangles are forbidden. Closing the odd arc through the vertex gives a shorter odd cycle. Counting incidences and using regularity gives $p\le2/g$.

Fix any ternary word family of size $M$ in length $k$. Give each word independent uniform labels in each position. A pair at Hamming distance $j$ is left uncovered with probability $(1-p)^j$. The one-coordinate matrix with diagonal one and other entries $1-p$ is PSD with constant eigenvalue $3-2p$. Its tensor gives expected mean uncovered degree at least
$$
 M(1-2p/3)^k-1.
$$
For $M=3^ke^{-o(k)}$ this is exponential. The failure indicators on distinct pairs are pairwise independent, even sharing a word, by conditioning on that word's labels and translation invariance. Thus the variance of the count is at most its mean. With probability tending to one the count exceeds half its expected value. This last concentration step goes beyond the expectation calculation. It rules out the small mean-degree repair for typical independent labels. It says nothing against the correlated [palette construction](PALETTE.md).

## Size and information

For $l$ the largest odd integer at most $L$, ternary rate three with a **fixed** binary target requires $2^d>2^l$ by the trace bound and projection to the target. For a slice of $N$ words obtained by fixing all but $j$ underlying letters, only $N$ labels per remaining site are needed, so $N\le(1+(N-1)^{1/l})^j$. At $j\le l/2$ this implies $N\le((1+\sqrt5)/2)^{2j}$ by solving the quadratic in $N^{1/(2j)}$ for $j>0$. This controls short slices. It does not certify an exact lower bound on a block length for a rate merely **approaching** three. The [product Ramsey test](RAMSEY.md) already gives another restriction.

A uniformly random revealing order and the entropy chain rule can only bound **averages** over the revealed subsets. G17's conclusion about every subset does not follow. The label vector is injective for ternary codes. This need not hold when an ordinary exterior is available.

## Corrections

* The unrestricted multicolor Ramsey growth cited as missing in G17 is proved in [Steiner's Theorem 1.1](https://arxiv.org/html/2608.02537v1#S1). [B77](PALETTE.md) keeps the physical coordinate requirement too. The remaining issue is obtaining the limiting rate at a fixed target size.
* The least adjacency eigenvalue of a uniform step set gives a **sufficient** test in B76. It need not be necessary. Start with the successful [binary example](BINARY.md) with complementary theta at least three. Append $D$ new independent directions as unit steps on a disjoint group of bits. This preserves the odd-sum exclusion and the old induced subgraph. Both single-letter optima therefore persist (the ternary version follows by assigning the same normalized target matrix to all three off-diagonal blocks after scaling its off-diagonal part by $1/(t-1)$ for target value $t\ge3$, as in [G16](G16-REVIEW.md)). Yet the character flipping every new bit has eigenvalue $|S|-D$ for original step set $S$, so the magnitude of the least eigenvalue divided by degree approaches one. Translation invariance does not force equal step weights.
* The asserted graph entropy formula for every input law fails when the label is constant and the three letters are uniform. The separation graph on that support has no edges. Its graph entropy is zero.
* The exact threshold on the full split graph uses the target alone as in [G16](G16-REVIEW.md). A bound with an extra factor three in the label count cannot simply drop that factor at the endpoint. Nor does a fixed strict gap for each finite size give a uniform gap as the threshold is approached.
