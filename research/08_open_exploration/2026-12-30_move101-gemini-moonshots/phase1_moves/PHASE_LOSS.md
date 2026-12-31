# A phase-sensitive loss with exactly the unrestricted exponential gap

This uses no Ocean construction. The Gemini phase session derived
the inverse projection test below. We add a quantitative loss,
an arbitrary-length transfer and a signed construction proving
the converse transfer. The [trace criterion](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PHASE_TRACE.md)
asks for an exact integral realization. Here we allow real signed
amplitudes and charge the cost of failing that realization. Unlike
the scalar [flat frame](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FLAT_FRAME.md),
we prescribe a constant convolution and simultaneous Fourier
bounds on the optimizing array itself.

## Rate theorem

On $G=\mathbb F_7^n$ let $N=7^n,\ M=T^n$ where
$u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$ and $K$ is convolution by
$(\delta_0+u\delta_1+u\delta_{-1})^{\otimes n}$.
Let $A(k)=\sum_x f(x)\zeta^{k\cdot x}$ with $\zeta=e^{2\pi i/7}$.
For **any** positive sequence $c_n\to\infty$, however slowly,
minimize over real signed f satisfying
$$
 Kf=\mathbf1,\qquad \sum f^2=M,\qquad
 |A(k)|\le c_n\sqrt M\quad(k\ne0).
$$
The first condition forces $\sum f=M$ and $A(k)=0$ on
$B\setminus\{0\}$, $B=\{0,\pm1,\pm2\}^n$. One can additionally
require **every** nonzero Fourier coefficient away from DC to
have $k_1=\pm3$. Define
$$
 D(f)=\sum_x(f(x)^2-f(x))^2+
 \sum_{x\ne y,\ x-y\in\{0,\pm1\}^n} f(x)^2 f(y)^2 .
$$
Pairs are ordered. Either domain is nonempty and compact eventually.
With $D_n$ its minimum,
$$
 \boxed{\lim_{n\to\infty}(1+D_n/M)^{1/n}=T/\Theta(C_7).}
$$
Hence $D(f)/M\le e^{o(n)}$ along an unbounded sequence suffices
for equality. A uniform exponential lower bound for all sufficiently
large n suffices for strictness. Both implications are reversible.
The Fourier constraint is on a signed array. A code extracted from
it need not have small Fourier coefficients. No estimate deciding
the sign of the exponential gap is known here.

## Reading the loss from a common phase assignment

Write $\lambda(k)$ for the Fourier transform of the convolution
kernel, positive on B and zero elsewhere. On B form
$$
 P_{k,l}=\sqrt{\lambda(k)\lambda(l)}A(k-l)/N.
$$
Fix d. For $k\in B\cap(B+d)$ the entries of $P^2-P$ after
multiplying by $N/\sqrt{\lambda(k)\lambda(k-d)}$ are
$$
 \frac1N\sum_{j\in B}\lambda(j) A(k-j)A(j-k+d)-A(d)
 =\sum_{s\in\{0,\pm1\}^n} u^{|\mathrm{supp}(s)|}\zeta^{k\cdot s} R_d(s),
$$
where
$$
 R_d(s)=\sum_y\big(f(y+s)f(y)-1_{s=0}f(y)\big)\zeta^{d\cdot y}.
$$
This follows by expansion and Fourier inversion. Each coordinate
of the overlap contains at least three frequencies since $5+5-7=3$.
Choose any three. The evaluation matrix with exponents $-1,0,1$
is invertible by Vandermonde. Tensoring and dividing out the
positive powers of u recovers every $R_d(s)$.
Parseval gives $D=N^{-1}\sum_{d,s}|R_d(s)|^2$.
Thus idempotence is equivalent to a separated Boolean indicator
even without the rate theorem's constraints. For the five-cycle
the analogous three-frequency band can overlap a translate in
only one point, so the same inversion argument does not apply.

The loss is measured **after inversion**. Bounding the raw
Frobenius defect without tracking the tensor inverse could lose
an exponential factor. The magnitudes alone govern d equal to
zero. The other slices require simultaneous phases.

## Lower estimate and extraction

Let H sum $f(x)^2 f(y)^2$ over all confusable pairs including
the diagonal. Write $\alpha_n$ for maximum code size. By the
simplex conflict inequality $H\ge M^2/\alpha_n$. Indeed transfer
the combined probability of two adjacent points of $f^2/M$ to
one of them, choosing the cheaper endpoint. The internal cost
is constant and the external cost linear. Continue to independent
support and use Cauchy. This also constructs a code of size at
least $M^2/H$. Now $D=H-2\sum f^3+M$ and
$|\sum f^3|\le\sqrt{MH}$. Therefore
$$
 1+D/M\ge 1+(\sqrt{H/M}-1)^2\ge H/(2M)
 \ge M/(2\alpha_n).
$$
Without the constant convolution and bias constraints the exact
minimum of D is $M(\sqrt{M/\alpha_n}-1)^2$, attained by a
rescaled maximum code since $M\ge\alpha_n$. This observation
alone says nothing about the cost of the additional constraints.

## A lift that pays no exponential price

Take integers $b\to\infty$, $b=o(n)$ so slowly that
$7^b\le c_n^2/8$. Take a separated b-block code with
$m=\alpha_b$ words labeled $0,\ldots,m-1$. Put
$\ell=\lfloor(n-1)/b\rfloor$, $r=m^\ell$. Use a first digit a,
then $\ell$ successive blocks indexed by $j_1,\ldots,j_\ell$,
then zero padding. On these $7r$ positions set
$$
 h=\Re\left(\zeta^{3a}\exp\left(\frac{2\pi i}m
 \sum_{i=1}^{\ell-1}j_i j_{i+1}\right)\right)
$$
and set h to zero elsewhere. Its sum is zero, $Kh=0$,
$\sum h^2=7r/2$ by summing over a. At a nonzero Fourier
coefficient of h exactly one of the conjugate summands
contributes, with first-digit factor $7/2$. The remaining sum
is a product of diagonal unitary character matrices alternating
with $\ell-1$ unnormalized Fourier matrices of size m between
two all-ones vectors. Each Fourier matrix has norm $\sqrt m$,
including composite m. Thus
$|\widehat h|\le(7/2)m^{(\ell+1)/2}$. This is a norm bound,
not a constant-modulus claim.

Set
$$
 f=M/N+\gamma h,\qquad
 \gamma^2=2M(1-M/N)/(7r).
$$
All constraints hold since $K\mathbf1=(N/M)\mathbf1$ and
$|\widehat f(k)|\le\sqrt{7m/2}\sqrt M$ off DC.
For H use $f^2\le2((M/N)^2+\gamma^2 1_{\text{positions}})$.
There are exactly $21r$ ordered closed conflicts within the
positions because different block tuples separate. Every position
has $3^n$ closed neighbors in G. Expansion gives
$$
 H\le4\left[N3^n(M/N)^4+
 14r3^n(M/N)^2\gamma^2+21r\gamma^4\right]
 =O(M+M^2/r),
$$
using $3T^2/49<1$ and $3T^3/343<1$. Since $D\le2H+2M$,
taking roots proves the matching direction by
$r^{1/n}\to\Theta(C_7)$ from supermultiplicativity.

**Limits.** The lift starts with good physical blocks and does
not produce them. The added prefix may put substantial signed
correlation on its hard shifts. Imposing a particular full
autocorrelation or requiring nonnegative f would need another
proof of the matching direction. The [small replay](../checks/phase_loss.py)
checks normalization and interpolation directly.

## Finite comparison with a square-root logarithmic allowance

For $c_n=7\sqrt n$ even the smaller domain satisfies at every
positive length
$$
 \frac M{2\alpha_n}\le 1+D_n/M\le6\frac M{\alpha_n}.
$$
Indeed take a maximum separated suffix of size $r=\alpha_{n-1}$
with $\alpha_0=1$. A heaviest adjacent pair in the first coordinate
projects injectively onto a separated family, so $r\ge2\alpha_n/7$.
Use the same formula for f with $h(a,x)=\epsilon_x\cos(6\pi a/7)$
on these suffixes and zero elsewhere. Choose the signs independently.
For any suffix frequency the probability that the modulus of the
signed character sum exceeds $\sqrt{12nr}$ is at most $4e^{-3n}$
by the real and imaginary Hoeffding bounds. Multiplying by
$7^{n-1}$ gives less than one. One choice thus works simultaneously
and $|\widehat f(k)|^2\le42nM$ away from DC.

For clarity write $v=M/N$, $W=M(1-v)$ and
$l_j=1+2\cos(2\pi j/7)$. In the closed conflict form H the
constant, frequency-three and frequency-one terms of
$f^2=v^2+2v\gamma h+\gamma^2h^2$ are orthogonal across the
first digit (combine the two constant contributions). Suffixes
in the support interact only with themselves. Thus
$$
 H=N3^nv^4+2v^23^nW+4v^2 l_3 W+
 (3/7+l_1/14)W^2/r .
$$
Indeed on each occupied suffix $h^2=(1+\cos(2\pi a/7))/2$.
Also $\sum f^3=Nv^3+3vW\ge0$. Discard the negative $l_3$
term and use $T<3.318$, $l_1<2.25$ to get
$$
 1+D/M\le 2+H/M
 \le 2+.32^n+2(.675)^n+(3/7+2.25/14)(7/2)M/\alpha_n
 <6M/\alpha_n .
$$
In particular this finite transfer requires only a real sign
choice per selected suffix. It leaves open the optimization over
all admissible signed arrays.

## Only one nonzero frequency slice is needed

In the smaller domain write
$f(a,x)=v+\zeta^{3a}g(x)+\zeta^{-3a}\overline{g(x)}$
with $v=M/N$ and $W=M(1-v)=14\sum |g|^2$.
One may impose the following additional *specified* hard-shift
correlations at no cost to either lift. For $s=(j,t)\ne0$ in
the ternary cube require
$$
 \sum_y f(y+s)f(y)=Mv+1_{t=0}W\cos(6\pi j/7).
$$
Both constructions satisfy this since distinct supported suffixes
separate. This is not the zero-conflict mock. It fixes every
$d=0$ residual, whose total contribution divided by M is at most
$2M/N+3^n(M/N)^3$. Both terms decay exponentially.

For this restricted domain define
$D_1=N^{-1}\sum_{d:d_1=1}\sum_s |R_d(s)|^2$.
In the first-digit character sum of $R_{(1,d')}(j,t)$ only
the product of two positive-frequency-three terms survives,
as $1+3+3=0$ modulo seven. Subtracting f at shift zero has
no such frequency. Thus this residual is $7\zeta^{3j}$ times
the suffix Fourier transform of $g(x+t)g(x)$. Parseval gives
$$
 D_1=21\sum_{x\sim y}|g(x)|^2|g(y)|^2
 \ge \frac{3W^2}{28\alpha_{n-1}},
$$
including equality pairs. Both lifts have constant modulus on
their separated suffix support of size r, so their values are
$3W^2/(28r)$. In particular, with the explicit cap $7\sqrt n$,
$$
 \boxed{\min D_1=\frac{3W^2}{28\alpha_{n-1}}}
$$
at each n. For arbitrarily slowly diverging caps the nth root
of $\min D_1/M$ tends to $T/\Theta(C_7)$.

This equality prices the simultaneous phase constraint exactly.
It also exposes a circular approach. Minimizing the suffix
conflict form over arbitrary absolute squares merely asks for
the original independence number. An advance must use a new
estimate or construction, for example across the different
phase convolutions before reverting to that form.

## Connection to separately corrected products

[Common sum](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/COMMON_SUM.md)
allows a different correction for every pair. Suppose its
equations hold at mass m with Hermitian amplitudes F satisfying
Parseval and $|B_{j,l}-F_jF_l|\le\epsilon |F_j F_l|$.
Each uncorrected residual has modulus at most $\epsilon m$ by
Cauchy after division by N. Hence $D/m\le3^n m\epsilon^2$.
The extraction inequality applies with m in place of M, without
the band restrictions. At $m^{1/n}\to T$, a correction base
at most $1/\sqrt{3T}$ would therefore prove equality. The
previous $.81^n$ estimate is too large for this argument.
Controlling the summed squared residual directly can also
suffice without such a uniform bound.
