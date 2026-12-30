# A sharp false positive for simultaneous operator tests

[Signed sums](FOLD_TEST.md) reveal the failure of a single approximate equation. Could one demand the right size and pass **all** the signed sums, even [matrix tests](MATRIX_FACE.md), and then extract a near-optimal code? The hidden assumption is that a set of words of the right exponential size passing those tests has few actual conflicts. Here its words can be partitioned into exponentially fewer cliques.

Write $a=\cos(3\pi/7)$ and $Q=7/(2+2a)=2.86293666\ldots$. Given any preassigned matrix library of dimension $N$ as in Matrix Face, there exist sets $S$ satisfying
$$
 |S|=T^{n+o(n)},\qquad
 \left\||S|^{-1}\sum_{x\in S}G(x)-I\right\|=O(1/n),\qquad
 \alpha(S)\le Q^{n+o(n)}.
$$
Here $\alpha$ refers to the induced confusability graph. Include the diagonal endpoint block. Include also every disjoint signed sum map followed by every normalized endpoint row on its outputs. Each output uses a nonempty group with coefficients $\pm1$ and no input is reused. Hence the outputs are uniform on uniform input and each pulled-back frequency just copies signed entries of $B$ or is zero. The number of tests is only $\exp(O(n\log n))$. The construction works for any prescribed smaller error $e^{-o(n)}$ by increasing subexponential factors.

## Pair price

On any nonnegative line with zero third Fourier coefficient, two adjacent entries have combined mass at most $1/(1+a)$ of the total. Project the vanishing sum onto the bisector of their two third-harmonic phases. Each contributes with coefficient $a$, while all other coefficients are at least $-1$. Equality holds with entries $1,1,2a$ on $0,1,4$ respectively, since site 4 has phase opposite the bisector. Applied to each quadratic form and iterated, the mean of $G$ over any product of adjacent pairs is at most $Q^n I$.

This price is sharp for covering the sample by cliques. Include the diagonal list of all translated products of the extremal line, normalized to mean one. Each is $Q^n$ on the corresponding binary box. Therefore an approximately passing sample puts at most $(1+o(1))Q^{-n}$ mass on any one clique, since every clique lies in such a box.

## Even after arbitrary linear mixing of product tests

The same sample can satisfy all scalar tests $\prod_i f_i((Ax)_i)$ where $A$ is any invertible matrix over $\mathbb F_7$ and each nonnegative $f_i$ has mean one, maximum $a_i\le T$ and second largest value $b_i$ with $a_i+b_i\le2Q$. This includes all nonnegative mean-one lines missing the third harmonic. The bisector argument holds for any pair since no two seventh roots have angular separation greater than $6\pi/7$. These extra products may lose the original frequency restriction, so we check the bounds directly.

On a uniform translated binary box, the chance of hitting prescribed symbols on any $s$ specified outputs is at most $2^{-s}$. Choose $s$ independent pivot columns and fix all other input bits. There is at most one solution for the pivot bits. Bound each factor by $b_i+(a_i-b_i)1_{\text{one chosen maximizer}}$ and expand. The box average is at most $\prod_i(a_i+b_i)/2^n\le Q^n$. The point bound is $T^n$ and uniform mean is one. Append all products of vertices of the fixed line polytope in all bases as scalar blocks before sampling. This adds only $\exp(O(n^2))$ dimensions, and multilinearity recovers all mixtures. The second-value condition matters. A line with value $T$ on both letters of an edge and remaining mass $7-2T$ on a third letter is admissible for the broader [causal tests](CAUSAL.md). Taking products tailored to the most occupied box gives average at least $T^n/L$, exponentially large for the sample below.

## Construction

Use $b=n^4(1+\log(2N))=e^{o(n)}$ and $L=\lceil bQ^n\rceil$ independent uniform translates of the binary box. Each box average has expectation $I$. By [matrix Chernoff, Corollary 5.2](https://arxiv.org/pdf/1004.4389#page=20), the average of these averages lies between $(1\pm1/n)I$ with probability tending to one. Indeed the failure probability is at most $2N\exp(-L/(3n^2Q^n))$. The maximum multiplicity of any word in the boxes is bounded by a constant with high probability. For integer $j$ the chance of some multiplicity at least $j$ is bounded by $7^n(L(2/7)^n)^j$. Choose $j$ so $7(2Q/7)^j<1$.

Fix such boxes and let $p$ be the mixture of their uniform laws. For $M=bT^n$, independently include each word with probability $Mp_x$. This is legal for large $n$ since $\max p_x\le j/(2^n L)$ and $T<2Q$. The expectation of the sum of $G$ lies between $M(1\pm1/n)I$, and each summand has norm at most $T^n$ by the single-site bound. The same concentration inequality gives error $O(M/n)$ with high probability. Include a constant scalar block to control the cardinality as well. All words lie in the union of $L$ cliques. Assign each word to the first containing clique.

## Even tiny off-diagonal row sums do not suffice

For $x\in S$ the endpoint block gives $\sum_{y\in S}P^{\otimes n}(x,y)\le 2b$ for large $n$. Thin independently at rate $1/(bn^3)$. Conditional on retaining $x$, its expected off-diagonal sum is at most $2/n^3$. Delete retained words with off-diagonal sum above $1/n$. In expectation at least $(1-2/n^2)|S|/(bn^3)$ survive, so some subset still has root size tending to $T$, pairwise weighted row sums off the diagonal at most $1/n$, and separated root size at most $Q+o(1)$. We make no two-sided sampling claim for the thinned subset.

This separates two different questions. Applying the operator estimates to **actual codes** remains valid. Replacing separation by near orthogonality or by the measured averages can hide exponentially many far confusable pairs. For the pentagon the same construction has pair price $5/(2+2\cos(2\pi/5))<\sqrt5$ and coexists with exact keyed codes. No graph-independent upper bound is used.
