# Repeated addresses and the counted mass

The [matching estimate](MATCHING_LIFT.md) has a bounded load hypothesis. Here there is **no** bound on the total use of an address. We count its mass only up to one. A site with a fixed interior letter appended to a putative escape would cost only $\log s$ and could otherwise be counted once per row.

Use the same notation. Let $b_{ij}(U)\ge0$ vanish on inactive rows with $\sum_j b_{ij}^2\le1$. Sample the incident path edge labels $L$ on all of $J$ as in [EXPONENT](EXPONENT.md#why-a-gain-in-the-coefficient-suffices). On $K$ let $O_i$ indicate that $F_i=1$ and the edge is 12 or 56. Define
$$
 b_j=\sqrt{\min(1,\sum_{i:O_i=1} b_{ij}^2)},\quad
 t_j=\sqrt{\min(1,\sum_{i:C_i=1} b_{ij}^2)},\quad
 a_j=\mathbf1_{\{j\in I(X)\}}\mathbb E[t_j\mid X].
$$
We have $0\le t_j\le b_j$ since an active endpoint always gives an outer edge. Put $B=\mathbb E\sum_j b_j^2$. Then
$$
 \boxed{\mathbb E\sum_j(t_j-a_j)^2\ge(q-\tau) B-o(k),\quad
 q=1/(2u),\quad q-\tau>0.038.} \tag{1}
$$
Thus if $B=\Omega(k)$, the class 1 selection must put linear mass outside interiors or have linear conditional variance on interiors. This includes arbitrary overlap and unbounded address entropy.

## Proof

**Conditional mass.** Given $U$ and the corrected classes $C^*$, the indicators $O_i$ use a product channel with probabilities $(1,u,0)$ on active rows and zero otherwise. The endpoint correction occurs only on inactive rows. The two exterior edges of the six-letter path have symmetric probabilities by [CLIQUE_COST](CLIQUE_COST.md), so no sign is needed. Append this channel to both sides of the conditional product comparison in [PRODUCT_FLAGS](PRODUCT_FLAGS.md). The divergence remains $o(k)$. Conditioning on $U,O$ and taking marginal divergences then gives
$$
 \mathbb E\sum_{i:O_i=1}|\Pr(C_i=1\mid U,O)-q|=o(k)
$$
by Pinsker and Cauchy–Schwarz. Here $q=1/(1+u\pi_2)$ by Bayes. Conditioning on the full signed labels in this inference would need a separate justification.

Split $b_j^2$ among rows with $O_i=1$, giving each at most $b_{ij}^2$ in a fixed order. These shares depend only on $U,O$. Their sum on class 1 rows is at most $t_j^2$. The total share of any one row is at most one. Hence $\mathbb E\sum_j t_j^2\ge q B-o(k)$.

**Projection.** Given the full $L$, outside words form a code and determine the original words since all path letters in each position of $J$ belong to a common clique. Their mean changed-law slack $G_L$ is $o(k)$ by the identity behind [EXPONENT (3)](EXPONENT.md). Explicitly the mean is $b_U-H(X\mid U)+I(X;L\mid U)+I(U;L\mid X)$, where $b_U$ is the outside budget there. The first difference cancels the overlap cost up to $o(k)$ and the two divergence rebates have nonnegative sign when subtracted.

Apply the direct sum proof of MATCHING_LIFT to these outside codes. Use singleton edges $j$ with two interior cliques and **no** path factor. The comparison with the original overlaps uses the general Jensen bound of [JOINT_TILT](JOINT_TILT.md) for the conditional law. All subsets of singletons are allowed. The gain factor is $d=\sqrt{s/2}$. The error is $O(t^2 k)$ on average for perturbation parameter $t$, since the amplitudes are bounded by one and their total expected squares by $2k$. Thus
$$
 2d\,\mathbb E\sum_j a_j (b_j/d)
 \le \mathbb E\sum_j a_j^2+B/d^2+o(k).
$$
The left side is at least twice $\mathbb E\sum_j a_j^2$ by $b_j\ge t_j$ and conditional expectation. Since $\mathbb E\sum_j(t_j-a_j)^2=\mathbb E\sum_j(t_j^2-a_j^2)$ this proves (1).

One sufficient way to violate (1) is linear $B$ and sublinear total rowwise squared error in predicting class 1 amplitudes from the word on interiors, with zero predictions elsewhere. Indeed taking the row norm at each site and clipping to one is nonexpansive. The conditional mean on interiors minimizes squared error. With $B=o(k)$ the estimate gives no contradiction.
