# The cost of simultaneous multiplication

[Stage 17 R4B.2](../../../02_discovery_stages/stage17/round4/holonomy_r4b.md)
rounded small relative errors. [Common sum](COMMON_SUM.md) permits
tiny pair corrections. We price all changes together, allow even
subexponentially growing relative errors and prove a reverse transfer
under a near-Parseval cap. Flat amplitudes need not have flat squares.

## Exact exponent

Let $N=7^n$, $D=3^n$, $M=\lfloor T^n/2\rfloor$, $a=A_n$.
Use real f with $\sum f=\sum f^2=M$ and unnormalized transform
$F_j=\sum_x f_x\chi_j(x)$ with $|F_j|\le6\sqrt{nM}$ off zero. Put
$$
 E=\sum_x(f_x^2-f_x)^2+\sum_{x\sim y}f_x^2 f_y^2,
 \qquad Q=\sum_{x\simeq y}f_x^2 f_y^2
$$
with ordered open and closed conflicts respectively. Then
$$
 \min_f(1+E/M)\asymp 1+M/a,\qquad
 \lim_n\big[\min_f(1+E/M)\big]^{1/n}=T/\Theta(C_7).
$$

Indeed $M^2/a\le Q\le 2(E+M)$ by merging conflicting atoms
of $f^2/M$ as in [Every guard](EVERY_GUARD.md) and squaring
$f^2=(f^2-f)+f$. Thus $E/M\le e^{o(n)}$ suffices for equality
along a subsequence.

For the reverse, pair up $r=2\lfloor a/2\rfloor$ words of a maximum
code. Give each pair opposite signs in independent random order,
zero elsewhere, forming $\sigma$. Put
$$
 p=M/N,\qquad f=p+\sqrt{M(1-p)/r}\,\sigma .
$$
Both moments hold exactly. Each real or imaginary Fourier component
of the signing is a Rademacher sum with squared coefficients summing
to at most $2r$. Hoeffding and a union bound give failure probability
at most $4N\exp(-36n/8)<1$ for the cap. Since
$f^2\le2p^2+2M\mathbf1_{\mathrm{code}}/r$,
$$
 Q=O(M^2/a+DM^3/N^2+DM^4/N^3).
$$
Relative to the first term the others decay at least as fast as
$(3T^2/49)^n$ and $(3T^3/343)^n$ by $a\le T^n$.
Now $E\le2Q+2M$. Pairing was suggested in independent review.
In fact $f^2/M$ is within $O(\sqrt{M/N})$ in total variation of
the uniform law on the paired words by expanding the square.
Thus large peaks can return after squaring, for example on adding
one fixed header letter to optimal blocks at unchanged root rate.

The comparison works on the pentagon including keyed optimal blocks,
and the Schläfli complement with $T=9$, $D=11^n$, $a\le7^n$
(cross ratio at most $11\cdot9\cdot7/27^2$). These controls concern
the signing argument only. No spectral point or change to W32.3 follows.

## Price of exact shifted sums

Define
$$
 \delta^2=\min_B\frac{\sum_{j,l}|B_{jl}-F_jF_l|^2}{N^2 M^2},
 \qquad \sum_j B_{j,k-j}\chi_d(j)=NF_k\mathbf1_{d=0}
$$
for every k and ternary d. Inverse double Fourier transform prescribes
the entries on closed conflicts to be f on the diagonal and zero
elsewhere. Keeping the other entries of the outer product unchanged
is orthogonal projection. Thus $\delta^2=E/M^2$ exactly.
This projection need not preserve pair magnitudes or fixed rows.
Any feasible correction has normalized distance at least $\delta$.
A maximum phase error $\epsilon$ gives $\delta\le\epsilon$ by
Parseval. The sufficient root scale for equality is $T^{-1/2}$.

## Sharp aggregate cost in the random phase example

For the random F of Common sum, with probability tending to one
$$
 Q/M^2=(1+o(1))D/N,\qquad E/M^2=(1+o(1))D/N.
$$
Normalize $X_x=f_x\sqrt{N/M}$. Its mean is $\sqrt{M/N}$,
its second moment one, and its distinct-site covariance is $O(M/N)$
by Fourier inversion of R there (the off-diagonal tracial p is $O(1/N)$).
For any at most eight entries, their joint moment differs by
$O(1/N)$ from that of a Gaussian vector of matching mean and covariance.
Group the independent frequency sign pairs. Each centered
summand has magnitude $O(N^{-1/2})$, has zero odd moments and
matches a Gaussian replacement through degree three. In the expanded
centered moment, only partitions into even blocks survive. Terms with
a block of size at least four have at most half the degree minus one
free indices, giving the claimed error also for the Gaussian terms.

Consequently the mean of $X_x^2X_y^2$ is $1+o(1)$ off diagonal
and bounded on it. Two such products on disjoint sites have covariance
$o(1)$ uniformly by Gaussian pairing. Only $O(1/N)$ of pairs of
ordered conflicts share a site and eighth moments are bounded.
Chebyshev gives the first claim. The second follows from
$|\sqrt E-\sqrt Q|\le\sqrt M$ and $MD/N\to\infty$.

Even the magnitude-preserving corrections constructed there attain
this distance up to polynomial factors. At each fixed point,
$w=w_0-P(zH(Jw))$. On changed entries $|z|\le2$ and
$\|Jw\|_\infty\le .81^n$, so the nonlinear term has 2-norm at
most $.81^n\|J\|_{2\to2}\|w\|_2=o(\|w\|_2)$.
The correction to z thus costs at most polynomial times
$\|w_0\|_2$, the unrestricted projection cost there. Square and
sum over k, restoring the common M factor. The root distance is
$\sqrt{3/7}$, strictly above $1/\sqrt T$. This rules out the
random starting phases at the needed precision. Other global
phases remain open.
