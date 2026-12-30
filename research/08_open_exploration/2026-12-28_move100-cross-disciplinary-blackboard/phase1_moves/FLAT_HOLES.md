# One flat law outside all the partial neighborhoods

[Flat bases](FLAT_BASES.md) asked for a test supported on a partial
neighborhood. The implicit premise that size and separation suffice
for finding the test fails. Unlike [Common sum](COMMON_SUM.md), here
the code is real and one **positive** probability law defeats every
test, even on the full neighborhood. The law need not be a translate
of the code. That distinction is essential.

Use $b=\log(7/3)$ and $T=\vartheta(C_7)$. For fixed $0<p<1$ and
any attainable body log rate a there are separated codes C with
$$
 n^{-1}\log |C|\ge pb+(1-p)a-o(1),\qquad
 \beta(C)\le e^{-pbn/2+o(n)}.
$$
Simultaneously there is a probability law q outside the full closed
neighborhood with
$$
 \beta(q)\le e^{-.464pn+o(n)},\qquad
 \max_x q(x)\le 7^{-n}e^{o(n)} .
$$
Thus for every real test f supported anywhere in that neighborhood
(including sums over different coordinate orders), with normalized
Fourier coefficients,
$$
 |\widehat f(0)|\le e^{-.464pn+o(n)}\sum_{j\ne0}|\widehat f(j)|
$$
by expanding its zero expectation under q.

* At $p=.473$ and $a=\log(3.2588588840205)$ the guaranteed log rate
  exceeds 1.02335, above the midpoint 1.023280 rounded up. The hole
  exponent .219472 beats $b/4=.21182446\ldots$. The code exponent
  guaranteed is only .20038594… . In fact this common header cannot
  reach the midpoint bias by marginal Parseval since it uses at most
  $\lceil e^{bh}\rceil$ headers in $h=\lfloor pn\rfloor$ positions.
* If $\Theta=T$, take $a=\log T$ and $p=1/2$. Even exact midpoint
  candidates in the asymptotic sense would then coexist with the
  stronger hole exponent .232. This is conditional. It shows why
  adding the midpoint bias premise to the test still requires a
  proof capable of excluding the entire equality construction.

## Remove low modes without losing the zeros

On h letters take $B=\{-1,0,1\}^h$, $v=|B|/7^h=e^{-bh}$,
$L=\lceil1/v\rceil$. All norms and Fourier coefficients below use
uniform probability, except that sums over Fourier coefficients
are counting sums. Let P project onto frequencies of Hamming weight
at most $.15h$, including zero. Its rank R is at most
$\exp(h(H(.15)+.15\log6))<e^{.692h}$ by binomial weighting, with
binary entropy H in nats. Put
$$
 G=1_B-1_{B^c}P1_B.
$$
This preserves G equal to one on B while canceling low modes up
to the error $1_B P1_B$. More precisely
$$
 \|P1_B\|_\infty\le Rv,\quad
 \mu=E G=\|P1_B\|_2^2\le Rv^2,\quad
 E G^2\le2v,\quad \|G\|_1\le v(1+\sqrt R).
$$
The last inequality uses Cauchy and Parseval. Every nonzero letter
has ternary multiplier of absolute value at most
$(1+2\cos(2\pi/7))/3<.75$ after division by the zero multiplier.
Thus
$$
 \|\widehat G\|_\infty\le v(.75^{.15h}+Rv).
$$

## Random product

Take L independent uniform shifts $t_i$ and
$W_j(x)=\prod_{i\le j}(1-G(x-t_i))$. For large h the factors are
nonnegative. The last product vanishes throughout the union of all
shifted cubes. With probability tending to one all partial products
are bounded by $K=\exp(h^{3/4})$ everywhere. Indeed use $1-z\le e^{-z}$
and sum $\mu-G(x-t_i)$, centered with upper bound $\mu+Rv$ and
total variance at most $2Lv$. The one-sided Bernstein exponent at
$h^{3/4}$ is $\Omega(h^{3/2})$, enough for all $7^h L$ choices.

For each frequency k the increment
$$
 D_j=\widehat W_j(k)-(1-\mu)\widehat W_{j-1}(k)
$$
is conditionally centered. Stop using increments once any preceding
product exceeds K. Their magnitudes are at most $2K\|G\|_1$.
Their conditional second moments are at most
$$
 \sum_{\ell\ne0}|\widehat W_{j-1}(k-\ell)|^2|\widehat G(\ell)|^2
 \le K^2\|\widehat G\|_\infty^2
$$
before stopping, by orthogonality in the fresh shift and Parseval.
Multiply the stopped increments by $(1-\mu)^{L-j}$. The individual
bound is at most $e^{(-.501+o(1))h}$ and the square root of total
conditional variance at most $e^{(-.4668+o(1))h}$.
By [Freedman's inequality, Theorem 1.1](https://arxiv.org/pdf/1101.3039)
on both signs of the real and imaginary parts, the probability of
exceeding $e^{-.464h}$ in modulus is at most
$4\exp(-\exp(\Omega(h)))$ per frequency. The same inequality with
one-sided increments gives the Bernstein estimate above.
Union bound and discard the stopping event. Telescoping yields
$$
 \max_k|\widehat W_L(k)-(1-\mu)^L1_{k=0}|\le e^{-.464h}.
$$
Since $L\mu=o(1)$ we can normalize $W_L$ to a probability density
with the asserted bias and maximum.

## Couple to the same code

Use those very shifts as singleton proposals in [Priority](PRIORITY.md).
The simultaneous size and bias event there has probability tending
to one. Retain the resulting separated headers. Each receives an
independent translation of a common body of length n−h and rate
$a-o(1)$. Mixed and body-only modes have bias $O(\sqrt{n/L})$
simultaneously by the [translated body argument](PRIORITY_LAWS.md).
Use the normalized hole law times uniform body letters for q.
All projected neighborhoods of retained headers are covered by the
excluded cubes, giving disjointness. No optimality of the body
beyond the stated rate is needed.

## Why sampling from holes alone loses rate

For any law of exponentially small bias with density bounded by
$e^{o(n)}$, two independent draws have closed conflict probability
$(1+o(1))(3/7)^n$. Divide by the uniform probability and Fourier
expand the normalized cube. The constant contributes one. Below
weight $cn$, for c sufficiently small and positive, the nonconstant
contribution is negligible by the bias squared times the number of
modes. Above it, the multiplier is at most $.75^{cn}$ in modulus
and the sum of squared biases is at most $e^{o(n)}$ by Parseval.
Thus the maximum supported local mass cannot have a better exponent
than b. This uses the density bound, absent for normalized codes.
