# Strict second-moment interpolation on random coordinate sets

[Physical lift](PHYSICAL.md) · [Full output mixing](ORIENTATION.md)

B158 used a global rank surplus and randomized every output. Here the starting hypothesis is weighted mass alone. The extra input to the one-coordinate argument is that a **square** has a spectrum which is an autocorrelation of nonnegative numbers. We keep this property while changing the other coordinates. This gives a restriction on actual codes as well as on encoders.

## Scalar kernels and theorem

Use unnormalized character sums on the heptagon, $T=7\cos(\pi/7)/(1+\cos(\pi/7))$, $B=7/T$, $L(0)=1$, $L(\pm1)=1/(2\cos(\pi/7))$, zero otherwise. Write $W=\widehat L/B$, so $\widehat W=TL$. Take either $(K,R)=(L,T)$ or $(W,B)$. Both kernels are nonnegative, positive definite and normalized to one at zero, with $\sum K=7/R$.

For any nonnegative positive definite function $F$ on $\mathbb F_7^n$, put $Z=\sum F K^{\otimes n}$. Fix $0<\alpha<1$, $s/n\to\alpha$. For uniform $S$ of size $s$, some $c=c(\alpha,K)>0$ gives
$$
 \mathbb E_S\sum_{\mathrm{supp}(d)\subseteq S} F(d)^2
 \le e^{-cn} R^s F(0)Z
$$
eventually. The same bound with a smaller exponent holds except on an exponentially small fraction of sets. There is no independence assumption on the coordinates.

## Keeping nonnegative factors

Write $q=F^2$ and let $\mathbf1$ denote the constant function. For sufficiently large fixed $\lambda$ compare
$$
 D_0=\delta_0+\lambda\mathbf1,\qquad
 D_1=(1+\delta)K+(\lambda-\epsilon)\mathbf1
$$
where $\epsilon/\delta>1/R$ and $\delta>0$ will be small. The matrices $[\widehat D_i(a-b)]_{a,b}$ have nonnegative entries and are diagonally dominant for large $\lambda$, since the constant adds only to the diagonal. They are sums of $hh^\top$ for nonnegative vectors $h$. Use a multiple of $(e_a+e_b)(e_a+e_b)^\top$ for each unordered pair and the remaining diagonal. Tensor products retain this form.

Contract all but one coordinate of $q$ against any product of these two kernels, giving $g(t)$. Expanding $F\overline F$ by inversion gives, up to a common positive factor,
$$
 g(t)=\sum_h\left|\sum_j v_h(j)\omega^{jt}\right|^2,
 \qquad v_h(j)=\sum_a\widehat F(j,a)h(a)\ge0,
 \quad \omega=e^{2\pi i/7},
$$
where $a$ ranges over the other frequencies and $h$ labels their tensor factors.

For one summand normalize $v$ to be a probability, ignoring zero vectors. Write $z_t=\sum v(j)\omega^{jt}$ and $C=\sum v(j)^2$. We need
$$
 \delta+(1+\delta)\sum_{t\ne0}K(t)|z_t|^2\ge 7\epsilon C. \tag{1}
$$
On the zero set of the sum we have **strictly** $C<R/7$.

* For $L$, the barycenter vanishes. Projecting along any atom bounds its mass by $\cos(\pi/7)/(1+\cos(\pi/7))=T/7$.
* For $W$, moments one and two vanish. Inversion gives $7v(j)=1+2\Re(z_3\omega^{-3j})$. Some phase is within $\pi/7$ of the negative axis, so nonnegativity forces $2|z_3|\le1/\cos(\pi/7)$. Hence $v(j)\le B/7$.

In either case $C\le\max v$, with equality only for a uniform law on its support. Neither $7/T$ nor $7/B$ is integral. Compactness now gives a fixed $a>1/R$ such that $7aC<1$ on a neighborhood of the zero set. Elsewhere the sum has a strictly positive minimum, so (1) holds with $\epsilon=a\delta$ for sufficiently small positive $\delta$. This proves $\sum g D_0\le\sum g D_1$ by Parseval.

## Tensorization and extraction

Replace coordinates sequentially. With $b=1+\delta+(\lambda-\epsilon)R<1+\lambda R$,
$$
 \sum qD_0^{\otimes n}\le\sum qD_1^{\otimes n}
 \le b^n\sum q K^{\otimes n}\le b^n F(0) Z.
$$
The middle inequality uses $0\le\widehat D_1\le b\widehat K$ entrywise (equality at zero) and $\widehat q\ge0$. The last uses $0\le F\le F(0)$.

Choose $\lambda$ large enough that $p=\lambda R/(1+\lambda R)>\alpha$. Restrict to any $N$ positions with $N$ nearest to $s/p$, fixing the rest to zero. This retains positive definiteness and only decreases $Z$. Expand the left side on those $N$ positions and divide by $(1+\lambda R)^N$. This averages the hard restriction sum divided by $R^{|S|}$ under independent inclusion probability $p$. The binomial probability of size $s$ is $\Omega(N^{-1/2})$, so positivity gives the stated saving. Average over uniform choices of the $N$ positions. Markov gives the exceptional fraction.

## Consequence for every near-theta code

Let $X$ be uniform on a separated length-$n$ code of size $M=T^n e^{-o(n)}$. Use $F(\xi)=|\mathbb E\omega^{\xi\cdot X}|^2$ and $K=W$. Its transform is nonnegative by the difference law. Inversion gives $Z=T^n/M$ exactly since $L^{\otimes n}$ kills every nonzero code difference. Thus for four independent copies and all but exponentially few size-$s$ masks,
$$
 \Pr[X_S+X'_S=Y_S+Y'_S]
 =7^{-s}\sum_{\mathrm{supp}(\xi)\subseteq S}F(\xi)^2
 \le T^{-s}e^{-\Omega(n)}.
$$
The elementary comparison only gives $T^{-s}e^{o(n)}$ by bounding $F^2$ by $F$ and comparing the free kernel to $W$ in frequency. For separated codes the earlier [random-cut theorem](RANDOM_CUT.md) already implies this saving. Indeed the two-copy projection collision equals the mean exterior fiber size divided by $M$. Use its exponential tail and the deterministic completion bound $T^{n-s}$, then note convolution cannot increase the squared norm. The new content here is the general weighted estimate, used [even for spaces containing conflicts](POOL_MIX.md). The strict saving is compatible with uniform sums. It does not establish a capacity gap.

The proof also works on the pentagon. There $T=B=\sqrt5$, both kernels vanish at distance two, the same barycenter argument applies, and $5/T$ is nonintegral. On repeated diagonals each pair touched contributes a factor $1/5$ to the collision probability. A random proper fraction splits linearly many pairs with high probability, while a union of complete pairs has no extra saving. The keyed four-letter example is covered by the general code argument on its products. The theorem needs neither multiplicative graph parameters nor a G27 claim.
