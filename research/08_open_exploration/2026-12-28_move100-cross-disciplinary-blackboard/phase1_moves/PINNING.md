# Five words from a pinned observation

[B93](CLOSURE.md) showed that five words can agree almost everywhere and still dominate the unfiltered count. Keep its filter of at least $n/100$ twos on **each** of the ten pairs. The earlier posterior estimate discarded the five-way overlap by Hölder. Here a few disclosed symbols let us keep the entire overlap and certify the filter by concentration.

For any sequence of separated codes with $M^{1/n}\to R\ge3.25$,
$$
 \liminf Z_{\rm far}^{1/n}\ \ge\ (R/7)^4 e^{-1.7334}.
$$
At $R=T$ this exceeds $0.00891524$. See [SPLITS](SPLITS.md) for the comparison construction and [CEILING](CEILING.md) for the limit of this method. All numerical inequalities have a [rational replay](../checks/five.py).

## Change of law

Use $p=(912,5775,3313)/10000$ indexed by $-1,0,1$, zero elsewhere on the cycle. From a uniform codeword $X$ observe independent frames $F_i=(\sigma,z)$ with conditional probability $p_{\sigma(X_i-z)}/2$, for $\sigma=\pm1$. For one letter tuple $a$ put
$$
 D(a)=\tfrac12\sum_{\sigma,z}\prod_{j=1}^5 p_{\sigma(a_j-z)},\qquad
 W(a)=\prod_{j<k}K(a_j,a_k).
$$
Their supports coincide by the consecutive-triple criterion in [CLOSURE](CLOSURE.md). For five independent posterior words given the frame sequence $F$,
$$
 Z_{\rm far}=M^4\mathbb E\left[(2^n P_F(F))^4
 \mathbf1_{\rm far}\prod_i(W/D)(a_i)\right].
$$
Indeed the five likelihoods summed over frames give $2^{-4n}\prod_i D(a_i)$.

Let $U$ report the letters at a deterministic set of $o(n)$ sites. Sample $F,U$ from one word and redraw independently given both. In this law multiply the integrand by $P(U\mid F)^4$ to count exactly those tuples agreeing on the disclosed sites. This gives a lower bound since all weights are nonnegative.

## Which sites to disclose

Start with no pins. At each step choose a site $j$ maximizing $\sum_i I(X_i;X_j\mid F,U)$ and disclose it. This decreases $\sum_i H(X_i\mid F,U)$ by that amount. The initial sum is at most $n\log 7$. Among the first $\lceil\sqrt n\rceil$ stages some stage therefore has
$$
 n^{-2}\sum_{i,j}I(X_i;X_j\mid F,U)=o(1).
$$
Fix that stage. The sites are chosen from the distribution before seeing the data.

With probability tending to one the context $(f,l)=(F,U)$ has $P_F(f)\ge14^{-n}e^{-o(n)}$ and $P(l\mid f)\ge e^{-o(n)}$ by counting. Also
$$
 H(X\mid f,l)/n\ge H(p)-\log(7/R)-o(1).
$$
Indeed the true log likelihood per site concentrates at $-H(p)-\log 2$. Bayes' formula gives this lower bound on posterior self-information per site with high joint probability. In all but a vanishing fraction of contexts the conditional success probability is $1-o(1)$, and self-information is nonnegative.

Write $a_i,c_i$ for the two endpoint probabilities in a fixed context. Encode a posterior word by signs fixed for its endpoints and free for its centers. The sign cylinders are disjoint since separation in a common window requires opposite endpoints. At free positions complete the signs independently in proportions $a_i:c_i$ (arbitrary if both vanish). Subadditivity for the completed signs, subtracting the entropy of the free choices, gives
$$
 H(X\mid f,l)\le\sum_i(a_i+c_i)h(a_i/(a_i+c_i))
 \le 2\log 2\sum_i\sqrt{a_i c_i}.
$$
Here $h$ is binary entropy in nats. For the last inequality, $h(x)/\sqrt{x(1-x)}$ increases to the midpoint. Its derivative has the sign of $(1-x)\log(1-x)-x\log x$, concave with zero endpoints on $[0,1/2]$.

Thus two redraws have expected fraction of twos at least
$$
 2\sum_i a_i c_i/n\ \ge\ (H(X\mid f,l)/n)^2/(2\log^2 2).
$$
This exceeds $0.01$ by a fixed margin even at $3.25$. The conditional variance of that fraction is $o(1)$ on average. For sites $i,j$, compare the joint two-redraw law to the product across sites. Its divergence is twice the single-word mutual information in that context. Pinsker bounds the absolute covariance by the square root of the latter. Average and use the choice of pins. Chebyshev and a union bound now give all ten separations with probability $1-o(1)$.

## Keeping the overlap

At an unpinned site first condition on all other observations and the pins. Let $r$ be the resulting prior on letters. For center $z$ put $q=(r_{z-1},r_z,r_{z+1})$, $P=p\odot q$, $Q=p\odot\operatorname{rev}(q)$, $s=\sum P$, $t'=\sum Q$. Define
$$
 A(v)=\sum_{i+j+k=5}\binom5{i,j,k}v_-^iv_0^jv_+^k
 \log(W/D)(-1^i,0^j,1^k),
$$
where superscripts inside the tuple denote multiplicities. Including the probability of the observation, the two orientations at this center contribute
$$
 \tfrac12[A(P)/s^4+A(Q)/(t')^4]
 \ge -0.37095(q_-+q_+)-0.9915q_0.
$$
Zero mass contributes zero. To check the inequality multiply through by $2s^4(t')^4$, round each log down to a multiple of $10^{-6}$ and subdivide the normalized $q$ simplex into 16 triangles of mesh $1/4$. Substitute positive combinations of the three vertices. All 55 coefficients of degree nine on each triangle are positive. The script encloses logs by the odd series for $2\operatorname{atanh}((y-1)/(y+1))$ after rescaling by powers of two.

Summing over centers gives $-1.7334$. Pinned sites cost $o(n)$ in total since the log ratio is bounded on its support. Restrict to far tuples and the high-probability frame and pin mass bounds above. This changes the normalized expected log ratio by $o(1)$. Applying Jensen on that event gives the stated result.
