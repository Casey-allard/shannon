# The exact tilted cost in a uniform random sample

Write $T,u,D_s$ as in [the counting theorem](COUNTING.md), $N=7^n$, $\sigma=1+2s$ and
$$
g_s=\log(T\sigma/7),\qquad u<s\le1.
$$
Let $R$ be any random subset with $\Pr(A\subseteq R)\le(M/N)^{|A|}$ for every set $A$, where $M=T^{n+o(n)}$. This includes uniform fixed-size sampling and constant-intensity Hermitian determinantal processes by the determinant inclusion formula and Hadamard's inequality.

**Theorem.** Fix $0\le\eta<g_s$. With probability tending to one every nonempty $S\subseteq R$ with $D_s(S)\le e^{\eta n}$ satisfies
$$
|S|\le\left(T\exp\left(-\frac{g_s-\eta}{2s}\right)+o(1)\right)^n.
$$
Equivalently the probability of exceeding any strictly larger fixed base tends to zero. At $s=1,\eta=0$ this bounds the largest independent subset by root $\sqrt{7T/3}<2.783$. The [Stage 26 determinantal calculation](../../05_exact_theta_stages/stage26_theta_c7/primal/cycle3_rounding/README.md#L5) concerned typical conflict counts and explicitly left the largest selectable subset open. Here the subset may be chosen after observing the whole sample.

In a uniform $M$-set, with high probability no subset of root rate $T$ can improve the row exponent below $g_s$ by a fixed amount. Conversely, the expected average row is
$$
1+(M-1)(\sigma^n-1)/(N-1)=\exp(ng_s+o(n)).
$$
Markov's inequality at a factor $n$, then retaining at least half the vertices with rows at most twice that average, attains the exponent $g_s$ in probability. Thus the exponent is exact at the target root rate. This is a statement about random samples. Optimizing over deterministic supports in [Move 96](../2026-12-27_move96-tilted-activity/README.md) is still open.

## Same-set inequality using a hidden edge

For a fixed $U$ of uniform density $x$, we first prove
$$
\frac{\mathbf1_U^T K_s\mathbf1_U}{N\sigma^n}\ge x^{1+2s}.
$$
The zero entries that defeated the [two-function reverse inequality](../../01_spectral_and_upper_atlas/c7_new_math/cycle24/packing/cycle24_packing.md#L41) are present. Instead of applying that inequality to the whole graph, choose a common uniformly random edge on each axis. The two conditional alphabets now have full mutual support. Compare the general [same-set problem of Hązła, Holenstein and Mossel](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.APPROX-RANDOM.2016.34). We give the needed power and its proof here.

On each chosen edge take two fair endpoint bits that differ with probability $2s/\sigma$, independently over axes. This gives the uniform first word and transition $K_s/\sigma^n$ to the second. Let $p=2/\sigma\in(0,1)$, $\rho=1-p$. The pair of signed bits has correlation $-\rho$. For nonnegative functions $f,g$ on a bit,
$$
\mathbb E f(X)g(Y)\ge (\mathbb E f^p)^{1/p}(\mathbb E g^p)^{1/p}.
$$
Indeed normalize nonzero functions to means one, with values $1\pm a,1\pm b$. For $|a|\le1$,
$$
\frac{(1+a)^p+(1-a)^p}{2}\le (1-\rho a^2)^{p/2}.
$$
Both series have negative nonconstant coefficients in $a^2$, identical at degree one. From degree $j$ to $j+1$ for $j\ge1$ the ratio of the left absolute coefficient growth factor to the right is $(2j+1-p)/((2j+1)(1-p))\ge1$. Use continuity at the endpoints. The bit bound follows from $1-\rho ab\ge\sqrt{(1-\rho a^2)(1-\rho b^2)}$. Applying it successively to the last bit and then the functions of the remaining bits given by the conditional $p$-means proves the product version.

Use this with both functions the indicator of $U$ in the chosen product of edges. If that conditional density is $z$, the conditional probability of two hits is at least $z^{2/p}$. Its mean is at least $x^{2/p}$ by Jensen, giving the result.

## Uniform control over all selected subsets

Use the [weighted encoding lemma](COUNTING.md#a-weighted-encoding-lemma) with uniform measure and stop at $x_0=e^{-\lambda n}$, $\lambda=(g_s-\eta)/(2s)>0$. For $x>x_0$ some vertex has off-diagonal row at least $\sigma^n x^{2s}-1$. The first term is at least $(7/T)^n e^{\eta n}$, so we may take $a=\sigma^n/(2N)$ and exponent $2s$. With budget $e^{\eta n}$ and entry bound one, the number of recorded vertices per set is at most
$$
O(n)\left(\frac{7 e^\eta}{\sigma}\right)^n x_0^{1-2s}
=O(n)(Te^{-\lambda})^n.
$$
Hence the number of possible remaining sets $U$ is at most $\exp(O(n^2)(Te^{-\lambda})^n)$. For any fixed one of these sets the probability it contains at least $j$ sample points is bounded by $(eMx_0/j)^j$ by the inclusion hypothesis and a union bound. Take $j=\lceil b^n\rceil$ with $b>Te^{-\lambda}$. This beats the number of remaining sets, and the recorded vertices are negligible compared with $j$. This proves the theorem.

## Why a stronger density power alone cannot prove strictness

For identical independent coordinates let $X$ be uniform and $Y$ the transition at $s$. If $\Pr(X^n,Y^n\in U)\ge x^\gamma$ held for every $n,U$, applying it to a code would give the root upper bound $7/\sigma^{1/(\gamma-1)}$. A strict improvement needs $\gamma<1+\log\sigma/\log(1+2u)$.

A small bias in the frequency-three direction already prevents this. Let $f$ be the cosine at frequency three scaled to variance one. The covariance of $f(X),f(Y)$ is $r=(1-s/u)/\sigma$. Take $U$ where $\sum f(X_i)\ge z\sqrt n$ for fixed $z>0$. The central limit theorem gives limiting density $\Pr(Z\ge z)$ for a standard normal $Z$. Two hits imply $\sum(f(X_i)+f(Y_i))\ge 2z\sqrt n$, giving limiting upper bound $\Pr(Z\ge z\sqrt{2/(1+r)})$. Taking $n\to\infty$ then $z\to\infty$ and using the Gaussian tail exponent forces $\gamma\ge2/(1+r)$.

For $s>u$ this necessary exponent exceeds the strictness threshold. Both functions are two at $u$. The derivative of $2/(1+r)=2(1+2s)/(2+(2-1/u)s)$ is $2(2+1/u)/(2+(2-1/u)s)^2$, which is at least $2(2+1/u)/(4-1/u)^2>1.5$ on this interval. The derivative of the threshold is at most $2/((1+2u)\log(1+2u))<1.3$, using $0.55495<u<0.555$ and $\log(2.1099)>0.74$.

Thus a universal power with no structural hypothesis cannot give the needed contradiction. The example tests the full range of densities. It does not refute a bound specific to exponentially sparse configurations at the code rate.
