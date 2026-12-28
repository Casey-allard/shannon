# A rate test on the induced support graph

The [all-length construction](PRODUCT.md) rules out detecting persistent bias by PSD diagonal feasibility. B56 also excludes extraction through small trellises. Instead of coloring an arbitrary support, ask how large a **positive semidefinite matrix supported on its edges and diagonal** can be. This retains the actual words. Unlike B38, this argument uses the ordinary theta function on an induced graph and introduces no competing multiplicative invariant.

Let $S\subseteq Q^n$ be nonempty, $G=Q^{\boxtimes n}[S]$, $t=\vartheta(Q)$ and $p_i$ the letter marginals of a uniform word from $S$. Write $b=\vartheta(\overline G)$ with the usual loopless complement. The [weighted estimate](FACE.md#a-rate-consequence-for-actual-independent-sets) extends to
$$
\sum_i\|p_i-U\|_1^2\le C\big(n\log t-\log|S|+\log b\big).
$$
If $k$ positions omit a letter, then
$$
|S|\le b(729/140)^k t^{n-k}.
$$

**Proof.** Replace the independence step of the weighted proof. For any PSD matrix $M$ supported on the diagonal and edges of $G$, with diagonal one, the largest eigenvalue is at most $b$. Indeed a unit vector $z$ gives the feasible primal $\operatorname{Diag}(z)M\operatorname{Diag}(z)$ on $\overline G$ of objective $z^TMz$. For any local weighted dual bounds $D_i\succeq v_i v_i^T$ with constant positive diagonal $t_i$, the tensor of $D_i/t_i$ restricted to $S$ is such an $M$. It dominates the rank-one matrix of the restricted product vector divided by $\prod_i t_i$. Hence
$$
\sum_{x\in S}\prod_i v_i(x_i)^2\le b\prod_i t_i.
$$
Jensen and the same sign tilts give the first inequality with the same constant. Using the deletion dual on affected letters gives the second. The argument needs no parity yet.

**Threshold.** If an actual one-check support has $|S|^{1/n}\to t$ and persistent average bias along a subsequence, then $b$ grows exponentially there. With $k$ omissions the explicit requirement is $\log b\ge k\log(140t/729)-(n\log t-\log|S|)$. In contrast the particular unweighted matrix $F^{\otimes n}[S]$ has norm at most seven by the [shift contractions](BALANCE.md#what-actual-support-matrices-give). Bounding that one matrix cannot replace control of all the weighted tests.

## A narrower question than full extraction

For one-check supports, is $\log b=o(n)$ uniformly? By the [representation theorem](EXTRACTION.md#exact-reformulation-for-unrestricted-supports) failure is equivalent to a family of graphs on $N\to\infty$ vertices with a cover of nonedges by $O(\log N)$ bicliques, an alternating matrix over $\mathbb F_7$ of rank $O(\log N)$ nonzero on every edge, and $\vartheta(\overline G)\ge N^\epsilon$ for a fixed $\epsilon>0$. Indeed $b\le N\le49^n$ and the representation costs linear length in the two graph parameters.

An exponential example here would actually refute uniform extraction on some induced subfamily. Let $R$ be the largest ratio $|U|/\alpha(G[U])$ over nonempty induced subsets. Greedily removing maximum independent sets gives $\chi(G)\le1+R\log N$ since at most a fraction $1-1/R$ survives each step. Every coloring gives $b\le\chi(G)$ by grouping the Gram vectors of an optimal complement primal by color and applying Cauchy–Schwarz to the color sums. Inside each color the vectors are mutually orthogonal. Thus $R\ge(b-1)/\log N$ for $N>1$. An induced subfamily is still admissible. This implication need not reverse.

A complementary way to attack the upper estimate is to take an arbitrary trace-one PSD matrix $X$ supported on $G$ and its diagonal. For an alternating edge label $m$ as above define $X_t(x,y)=\omega^{t m(x,y)}X(x,y)$. Orthogonality of characters gives
$$
\sum_{t\ne0}\mathbf 1^* X_t\mathbf 1=7-\mathbf 1^*X\mathbf 1.
$$
Each $X_t$ is Hermitian. A large objective forces a large negative sum for at least one twist. The [canonical contraction](BALANCE.md#what-actual-support-matrices-give) exploits positivity for the specific kernel $F$. Positivity for arbitrary $X$ is false. For a triangle with nonzero shift sum take $X=J/3$. A rank-one correlation matrix of unit-modulus entries would require product one around the triangle, which fails for every nontrivial twist. Any proof must allow this loss, while controlling its growth with length.

**Scope and controls.** Independent sets give $b=1$. A bipartite support gives $b\le2$ regardless of exponential degrees, covering the [G01 example](BOUNDARIES.md). The counting argument makes no equality assumption for the Haemers graph or the W32.3 complement, and allows dependencies such as the keyed pentagon. Even a uniform subexponential estimate only forces uniformity for near-endpoint supports. Conversely an exponential example from the generic representation still has the [low absolute rate](BOUNDARIES.md) of that encoding.
