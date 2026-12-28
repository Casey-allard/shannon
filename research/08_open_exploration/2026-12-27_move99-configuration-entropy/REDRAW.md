# A finite loss on resampling selected silences

The [list bound](WITNESS_LISTS.md) counts entire addresses. The [moment argument](WITNESS_MOMENTS.md) gives a sharper limiting threshold for diffuse families. Here is a finite test on the union itself. It requires no load estimates, posterior purity, diffuse weights, sampled block or terminal limit.

Use a physical code with any prior and the unmodified report channel. Let $g$ be its slack and let $U$ be any subset of the observed reports. Give both sides an arbitrary finite word statistic $J=J(X)$, paying
$$
 D=g+H(J\mid Y)
$$
where $Y$ includes all the observed reports. Draw $U'$ independently at the same word. For any $b_j=b_j(U,J)\in[0,1]$ on sites of $U$, zero unless $U_j$ is silent, write $b'_j=b_j(U',J)$, $N=\mathbb E\sum b_j^2$ and $M=\mathbb E\sum_{j:\text{endpoint}}b_j^2$. Put $\tau=2/s$.

Then
$$
 \boxed{\mathbb E\sum_j b_j b'_j
 \ \le\ \min\{N-uM,\ \tau N+(1-u)M+2\sqrt{DN}\}
 \ \le\ (1-u+u\tau) N+2u\sqrt{DN}.} \tag{1}
$$
Here $1-u+u\tau<0.924$. With $J$ constant and $g=o(N)$, any selected set of silences must lose at least $7.6\%$ of its expected size on a fresh draw. Take indicators to count ordinary intersections, or square roots of weights to count affinity. Count each site only once. The result also applies with all the path classes supplied when $N/k\to\infty$ and $g=o(k)$ since the cost of the $k$ classes is at most $k\log3$.

## Proof

Write $p_j=\mathbb E[b_j\mid X]$. Conditional independence gives left side $\mathbb E\sum_j p_j^2$. Zero letters contribute nothing. At an endpoint, silence has probability $v=1-u$, so Cauchy–Schwarz gives $p_j^2\le v\mathbb E[b_j^2\mid X]$. It remains to bound $A=\mathbb E\sum_{j\in I(X)}p_j^2$ on interiors by both $N-M$ and $\tau N+2\sqrt{DN}$. Jensen gives the first.

For the second apply the singleton direct sum of [CAPPED](CAPPED.md) conditional on $J$. Its average slack equals $D$ by the chain rule, since the channel given the word is unchanged. Use $d=\sqrt{s/2}$ and $a_j=d\,\mathbf1_{\{j\in I(X)\}}p_j$. At each site use the original vectors and a perpendicular copy of the two interior cliques, with relative amplitudes $\sqrt t\,a_j$ on the word and $\sqrt t\,b_j$ on the test. Normalize each by its Euclidean norm. The second copy has a separate perpendicular report direction. A zero amplitude needs no new vector. A difference of report bits or a separation of letters still gives orthogonality at that site even though amplitudes depend on entire inputs.

By Bessel and Jensen,
$$
 D\ge\mathbb E\sum_j
 [2\log(1+t d a_j b_j)-\log(1+t a_j^2)-\log(1+t b_j^2)]
 \ge t(d^2 A-N)-t^2 d^4 N .
$$
Use $x-x^2/2\le\log(1+x)\le x$ for $x\ge0$, $\mathbb E\sum a_j b_j=d A$ and $a_j^2\le d^2$. Take $t=\sqrt{D/N}/d^2$ for positive parameters and limits otherwise. This proves the second bound on $A$. Add the endpoint contribution and use the convex combination with weights $1-u,u$ to eliminate $M$.

## Test for the actual posterior

For example take $J=C$ on the sampled rows and form the union of sites silent in $U$ where at least one active class 1 row gives a high posterior probability of an interior given $U,C_i=1$. Every component of this rule is fixed before a redraw. If the expected union is much larger than $k$, it cannot have mean intersection exceeding $0.924$ times its expected size by a fixed margin in an escape. The same test with no class information applies at linear scale. A posterior threshold can itself be sensitive to other reports. Establishing stability at the necessary scale remains the missing step.
