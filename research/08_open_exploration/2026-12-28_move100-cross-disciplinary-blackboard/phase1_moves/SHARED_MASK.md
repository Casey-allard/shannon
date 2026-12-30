# Independent message pairs with the same random mask

[Guard score](GUARD_SCORE.md) defeats hard scores normalized by exterior contact mass. [G175](../G175.md) proposes one law tested against mixed kernels. We require equality outside a mask and full confusability inside. One average gives the usual soft energy. Reusing the mask measures intersections between the changed positions of independent pairs, without a prescribed type as in [three energies](THREE_ENERGIES.md).

## Limit and exact penalty

Let $u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$, $L=\log(1/u)$ and $K_t=I+tA(C_7)$. Sample S by independent inclusion with probability u. For a word law P and integer $q\ge1$ define
$$
 B_S=\bigotimes_i K_{\mathbf1[i\in S]},\quad
 Z_S=P^\top B_S P,\quad b_{q,n}=\min_P\|Z\|_{L^q(S)},\qquad U_q=\lim_n b_{q,n}^{-1/n}.
$$
Product laws give submultiplicativity of b, so the limit exists and equals the supremum of inverse roots. The full mask event and uniform laws on maximum codes give
$$
 u^{n/q}/A_n\le b_{q,n}\le 1/A_n .
$$
Indeed the minimum hard energy is reciprocal independence number. Merge positive conflicting atoms onto one endpoint without increasing energy by affinity along that transfer. The first moment $e=\mathbb E Z_S=P^\top K_u^{\otimes n}P\ge T^{-n}$ by PSD and the constant Fourier mode, with equality at uniform P. Hence
$$
 c=\Theta(C_7)\le U_q\le\min(T,c\,u^{-1/q}),\qquad U_1=T,\qquad U_q\downarrow c .
$$
Strictness is equivalent to $U_q<T$ for **one finite q**, requiring a uniform exponential improvement. One finite length cannot certify that. Saturation for every finite q proves equality. A single saturated q gives no such inference from these inequalities.

Draw confusable pairs including equality with law $Y(x,y)=P_xP_y u^{|D|}/e$, where D is the set of differing sites. For q independent draws,
$$
 \mathbb E Z_S^q/e^q=\mathbb E\exp L\left(\sum_j |D_j|-\left|\bigcup_j D_j\right|\right).
$$
All differences must lie in the same mask. For two draws the exponent is $L|D_1\cap D_2|$. Independent masks would erase the penalty.

Let $e_{\ge\delta}$ be the portion of e with at least $\delta n$ changes, $0<\delta\le1$. Then
$$
 e_{\ge\delta}\le\|Z\|_q\exp[-nL(\delta-(1-(1-\delta)^q)/q)] .
$$
For positive tail mass restrict every draw to this tail. Let $p_i$ be the conditional probability of changing site i. The expected repeated count is $\sum_i(qp_i-1+(1-p_i)^q)$, at least $n(q\delta-1+(1-\delta)^q)$ by convexity and monotonicity. Apply Jensen. The exponent for q=2 is $L\delta^2/2$ per site.

## Flatness without stationarity

Suppose $\|Z\|_2\le T^{-n}e^{o(n)}$ along a sequence (exponential notation uses the natural base). For every fixed $a>0$, all except exponentially small P-mass lies on atoms between $T^{-n}e^{-an}$ and $T^{-n}e^{an}$. The upper tail follows from $\sum P_x^2\le\mathbb E Z$. For the lower tail of mass h, its internal u-energy is at least $h^2 T^{-n}$ by the constant mode. At distances below $\delta n$, $0<\delta<1/2$, the contribution is at most
$$
 h T^{-n}\exp[n(-a+H_2(\delta)+\delta\log2)]
$$
by counting changed positions and signs and bounding the second atom by the threshold. Here $H_2$ is binary entropy in nats. The rest contributes at most $T^{-n}\exp[-nL\delta^2/2+o(n)]$. Take $H_2(\delta)+\delta\log2<a/2$. The quadratic inequality forces h exponentially small. The first moment alone accepts the full uniform law.

For every fixed $q\ge2$, $U_q=T$ iff there exist sets W of cardinality $T^n e^{o(n)}$ along unbounded lengths satisfying
$$
 \sum_{(x_j,y_j)_{j=1}^q\in(W\times W)^q\ :\ x_j,y_j\text{ confusable for all j}}
 u^{|\cup_j D_j|}\le |W|^q e^{o(n)} .
$$
Indeed minimizers satisfy the two-moment assumption. Let a decrease slowly to zero. The typical set has the stated size and its uniform law is pointwise at most $e^{o(n)}P$. Use nonnegativity in one direction and expand the uniform moment for the converse. The diagonal alone gives $|W|^q$. Can it be matched to exponential order already at q=2?

## The fixed-marginal limitation

For a coupling $\nu$ supported on allowed pairs with both marginals P, put $a_i=\Pr_\nu(i\in D)$. Changing measure from Y to $\nu$ for all q draws and using Jensen gives
$$
 \log(\|Z\|_q/e)\ge L\sum_i(a_i-(1-(1-a_i)^q)/q)-D_{\rm KL}(\nu\Vert Y).
$$
Under saturation for P at fixed $q\ge2$, flatness implies $H(P)=n\log T+o(n)$ by bounding the tail entropy on at most $7^n$ atoms. Expand the divergence as $H(P)-H_\nu(Y_2\mid Y_1)+L\sum_i a_i+\log e$, with $Y_1,Y_2$ here denoting the two coordinates under $\nu$. Thus
$$
 H_\nu(Y_2\mid Y_1)\le (L/q)\sum_i[1-(1-a_i)^q]+o(n).
$$
The remaining linear allowance explains why the [full overlap test](FIXED_MARGINAL.md) does not follow just from the two-draw estimate.

## Rare interactions

Changing mask probability to t and applying Cauchy–Schwarz to the likelihood ratio gives
$$
 P^\top K_t^{\otimes n}P\le \|Z\|_2\left(1+(t-u)^2/(u(1-u))\right)^{n/2}.
$$
The [rare spectrum](RARE_SPECTRUM.md) endpoint construction can be made to violate saturation. Before pruning, for one fixed t slightly above u every word has weighted sum over selected neighbors $(1+o(1))(R(1+2t)/7)^n$ simultaneously. The mean grows exponentially, and multiplicative concentration for independent summands bounded by one beats the union over words. Impose this condition in that construction. Deleting a vanishing fraction removes only a vanishing fraction of the total by the uniform row bound. Remaining weights are uniformly $1+o(1)$, so the normalized t-energy is $(1+o(1))((1+2t)/7)^n$. Its excess log rate over the endpoint grows linearly to first order in $t-u$. The likelihood correction is quadratic, forcing exponential excess in the second moment for a sufficiently small fixed increment.

## Testing repetition of a minimizer

For fixed $q\ge2$ let P minimize the moment and set $H=\mathbb E Z_S^{q-1}B_S$. If H restricted to the support of P has a negative direction then the doubled product law is not even a local minimum on its support.

Indeed P contains a separated subset of size at least $(3u^{1/q})^n>2^n$ by the full mask bound applied on its support and the three-letter product code. On this subset choose a nonzero vector y perpendicular to every $B_SP$, possible by dimension. The minimizing support equations $HP=(\mathbb E Z^q)\mathbf1$ on support imply $\sum y=0$. Also $y^\top H y>0$ since each restricted mask is identity on the separated subset. For a negative direction x supported on the original support, perturb the product along $x\otimes y$. Both signs are feasible near zero. Every masked quadratic form has zero first derivative because of y. The second derivative of the averaged qth power is $2q(x^\top H x)(y^\top H y)<0$. This detects an improvement by correlating blocks, with no uniform gain proved.

Conversely, if H is PSD on the support of P, then every tensor power of P minimizes the moment on that repeated support. Indeed let $b=b_{q,n}$ and let W be any probability there on r blocks. The support equations and PSD give
$$
 b^{qr}\le W^\top H^{\otimes r}W
 =\mathbb E[Z_S(W) Z_S(P^{\otimes r})^{q-1}]
 \le \|Z(W)\|_q b^{r(q-1)} ,
$$
using independent masks on blocks and Hölder. Thus the two-copy perturbation detects every possible improvement confined to repeated support. The PSD case requires new support points for an improvement.

On the pentagon all moments saturate the theta bound in even lengths by the diagonal code. The convergence argument on other graphs needs an appropriate kernel to assert the theta endpoint. No additional estimate is imposed on Haemers or W32.3.
