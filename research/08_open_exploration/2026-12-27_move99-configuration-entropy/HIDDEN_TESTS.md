# Which projection tests miss B86?

Use [the exact construction](HIDDEN_ENDPOINT.md). Test silent positions **only on the body**. The appended guards would fail such a test immediately. The assertions concern the designated rows, with their outside reports and arbitrary extra independent rows. No assumption of small physical loss enters.

## Silence on any prescribed set

Let $H$ contain $r\ge1$ distinct body positions. For every real $f(U)$ supported on silence throughout $H$, and every $t\ge0$, with $B_H$ the number of endpoint letters in $H$,
$$
 \mathbb E\left[v^{tB_H}\mathbb E(f\mid X)^2\right]
 \le \left[1.01\,\frac{2+v^{2+t}}{3-u}\right]^r \mathbb E f^2 . \tag{1}
$$
One can replace $1.01$ by any fixed factor above one for sufficiently large width. In particular the unweighted bound is $0.901^r$ and the interior-only bound is $0.82^r$, choosing the factor sufficiently close to one. The bounds hold conditional on path classes and any independent class mask as in [CLASS_MASK](CLASS_MASK.md).

To prove this condition also on group types, locations of exceptional endpoints and all outer input choices, keeping the free draws random. This is pre-channel information encoded by the input labels. A forced group cannot meet $H$ on the support. A touched exceptional group permits only the one exceptional site, with bound $v^{1+t}$ by conditional Cauchy–Schwarz. Untouched groups have norm at most one. It suffices to bound the positive semidefinite quadratic form on each free group since the operators for the conditioned groups tensorize.

Take $r$ sites within a free group for now and use the unrounded law. Write
$$
 d_t=\frac{2+v^{2+t}}{3-u},\qquad e=\frac{1+2u^2}{1+2u}<1.
$$
On reports with some further silence off $H$, the conditional input on $H$ is exactly the uniform product conditioned on its silences. Indeed the signed term vanishes after summing at the further silence. At a silent uniform site the interior probability is $2/(3-u)$ and the endpoint probability is $v/(3-u)$. Thus the weighted probability that a fresh report stays silent throughout $H$ is $d_t^r$. This bounds the principal operator norm there by the row sum bound for a reversible nonnegative kernel.

The remaining report is one atom, with exactly $H$ silent. Its posterior density relative to the uniform-input posterior is at most two by the signed subtraction and the exact report law. The weighted probability of return to that same atom is at most $2d_t^r e^{m-r}$ since each original report returns with probability $e$ under the uniform-input posterior. The full norm is at most the sum of the two principal norms by PSD Cauchy–Schwarz on the cross term. Hence it is at most $d_t^r(1+2e^{m-r})$. For $r\le m/2$ the excess factor tends to one uniformly, and for $r>m/2$ its $r$th root is at most $3^{2/m}$. Rounding multiplies the quotient on each touched group by at most $(1+e^{-10m})/(1-e^{-10m})$, where the exponential here uses the natural base. The numerator is linear in the group input prior for fixed $f$, as is the denominator. This proves (1) on taking products and averaging. The interior-only inequality follows by sending $t$ to infinity.

Since $1.01s<3-u$ and $2u>1$, (1) is stronger than the weighted estimate used in [ACTIVE_WALK](ACTIVE_WALK.md) on each such set. It even holds without incident load restrictions. In particular the interrupted visits and diffuse-set conclusions on the body coexist with exact persistence of the decision in class 1. A pointwise posterior statement would fail here. A unique silence in an ordinary free group forces an interior there, but returning to that precise pattern is unlikely.

## Predetermined disjoint changes

As in [B85](G25-REVIEW.md), let a predetermined group of $l\le m/5$ queried sites lie in the path and body. Compare its letter law $P$ to $Q$ with uniform path letters and independent fair group types, using $\Pi^{\otimes m}$ on free groups and all zeros on forced groups. Each queried configuration has $Q$-mass at least $14^{-l}$.

Every proper subset of a parity mask is fair product. Conditional on the outer choices and exceptional group indices, the queried ordinary groups therefore have independent fair types since $l<n-1$. The chance of touching any exceptional group is at most $l/n$. On $j$ queried sites in a free group the correction to the product density in total variation is $O(p^{m-j})$ by summing the other $m-j$ signed factors, including the negligible rounding cost. Thus
$$
 D(P\Vert Q)\le O\left(14^l l^2[p^{2m-2l}+1/n^2]\right).
$$
Summing over even $O(khnm)$ disjoint queries gives $o(k)$ since $14<T^3$. Conditional on its zero pattern $Q$ has independent uniform nonzeros. The Gram and entropy argument of B85 applies verbatim. All such predetermined nonnegative projection replacements together have at most $o(k)$ expected log gain. This does not cover whole groups, auxiliary labels, observed guard sites or general changes of the report law.
