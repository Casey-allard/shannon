# A necessary balance of positive and negative spectral mass

[Uniform-distance family](POOLS.md) · [Independent density](DISTANCE.md#exact-remaining-target)

B131 rules out a small raw collision list, and B129 shows that the positive product kernel can still have small total mass. Here we remove the origin from a collision law and keep its full signed spectrum. The assumption we drop is that one large negative eigenvalue settles the usefulness of that law for a density test.

Let $\nu$ be **any** symmetric probability on nonzero missed differences of a fixed $H$. Use unnormalized Fourier transforms on $V=\mathbb F_7^{2m}$ and $f=\widehat\nu$. Write $f=f_+-f_-$ with disjoint nonnegative parts. For every independent set $F$ with density $\delta>0$, let
$$P(\xi)=|\widehat{1_F}(\xi)|^2/(|V||F|).$$
This is a probability, with $P(0)=\delta$. Since $F$ misses every difference charged by $\nu$, its autocorrelation times $\nu$ vanishes identically. Thus **at every translate**
$$P*f_+=P*f_-.$$
The same $P$ works simultaneously for all such laws. In particular, for every set $B$ of frequencies and $1\le q\le\infty$,
$$
 \delta \|1_B f_+\|_q
 \le \|1_B (P*f_-)\|_q
 \le \max_\eta\|1_{B+\eta}f_-\|_q.
$$
For $B$ the full group the right side is simply $\|f_-\|_q$. For $q=\infty$ the usual one-point argument at zero even replaces the right side by $(1-\delta)\max f_-$.

## Many negative coefficients are necessary

In B131 the $2p$ root rows are independent linear forms because the two forms on each root are independent. The terminal pair rows are independent too by the same argument with ports 4 and 5, disjoint from the roots. Choose any $r$ of these $3p$ rows, denoted $h_i$. Use $B=\{\sum_i b_i h_i:b_i=0,\pm1\}$.

For $q>1$, $c=\cos(2\pi/7)$ and $x=c^{q-1}$, pairing $f$ on $B$ with the weights $x^{|\mathrm{supp}(b)|}$ gives
$$
 \mathbb E_\nu\prod_i(1+2x\cos(2\pi h_i(d)/7))\ge(1+2xc)^r
$$
since each output lies in $J$. Hölder gives $\|1_B f_+\|_q^q\ge(1+2c^q)^r$. This also holds at $q=1$ by taking $x=1$. Thus some translate has
$$
 \sum_{\xi\in B+\eta} f_-(\xi)^q\ge\delta^q(1+2c^q)^r .
$$
For $\delta=\exp(-o(m))$ and fixed finite $q$, $r=\Omega(m)$, this requires exponentially many negative values on a single translate. Even after dropping all magnitudes below $e^{-\epsilon m}$ the conclusion holds for fixed $q>\log(3)/\epsilon$ since the discarded sum is at most $3^r e^{-q\epsilon m}$. The translate may depend on the test. Typical-frequency estimates alone need not control this maximum.

## A control separating the tests for the same law

Take the ordinary heptagon power with differences $J^n$. Let $u=1/(2\cos(\pi/7))$, and $A=(1,u,u)/(1+2u)$, $B=(1,1,1)/3$ on $0,1,-1$. Mix their product laws equally, then condition away from zero. Before conditioning the spectrum is $(a^{\otimes n}+b^{\otimes n})/2$ with $a=\widehat A\ge0$ and $b=\widehat B$. At $(3,0,\ldots,0)$ this tends after conditioning to $(1-2\cos(\pi/7))/6<0$. The largest-negative-eigenvalue test on this law loses its exponential gain.

Write $s=(A(0)^n+B(0)^n)/2$. Conditioning subtracts $s$ from every coefficient then divides by $1-s$. The negative part has 2-norm at most
$(\|b\|_2^n/2+7^{n/2}s)/(1-s)$,
while the positive part has norm at least
$(\|a\|_2^n/2-\|b\|_2^n/2-7^{n/2}s)/(1-s)$.
By Parseval $\|a\|_2>\|b\|_2=\sqrt{7/3}$ since $A$ is nonuniform, and $\sqrt7 A(0)<\|b\|_2$. Thus the 2-norm ratio is exponentially small. This is only a separation for a fixed law. Choosing $A$ alone already gives the standard theta bound.

## Target on B131

Take $\nu$ proportional to the off-diagonal product kernel, which is nonempty by the additive deficit. Its transform is $(\lambda-1)/(Z-1)$ for the product kernel eigenvalues $\lambda$. A fixed exponential imbalance of the two sides about one, for any fixed norm, would rule out sublinear repair on this sequence. The distance bound gives $\mathbb E_{\rm unif} f^2=\sum_d\nu(d)^2\le\gamma^{\delta_0 m}/(T^{3a}-1)$ with $\delta_0$ the support-distance constant. That estimates the total variance only. It does not prove the needed imbalance or a capacity bound.
