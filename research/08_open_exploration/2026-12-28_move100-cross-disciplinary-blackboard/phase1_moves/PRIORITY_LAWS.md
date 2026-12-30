# Priority for laws and the cost of random shifts

## Round while preserving Fourier bias

[Global error](GLOBAL_ERROR.md) loses control of the bias when we
square. Instead of assuming that merging atoms preserves bias, start
from a law p on words with bias b and set
$$
 h(x)=p(x+\{-1,0,1\}^n),\quad \rho=\max_{p(x)>0} h(x).
$$
There is a separated set of size $\Omega(1/\rho)$ and bias at most
$b+O(\sqrt{n\rho})$. For $L=\lceil1/\rho\rceil$ take independent
samples. Keep sample i at x if no earlier sample conflicts and an
independent coin passes with probability
$((1-\rho)/(1-h(x)))^{i-1}$. The case $\rho=1$ is trivial.
Use every earlier sample even when rejected. The expected output
measure is exactly $p(1-(1-\rho)^L)/\rho$. On revealing each sample
and coin, the conditional mean of a real observable bounded by one
has range at most $2+2\rho(L-1)\le4$ since future changes require
hitting one of two neighborhoods. As in [Priority](PRIORITY.md),
Azuma at $16\sqrt{nL}$ and union over size and all real and imaginary
characters give simultaneous deviations at most this large. Divide by
size when the deviation is below half expected size. Otherwise
$\sqrt{n\rho}$ is bounded below and expectation suffices.

Thus the midpoint is equivalent to finding laws along unbounded n
with $b\le(3/7)^{n/4}e^{o(n)}$ and
$\rho\le(7T/3)^{-n/2}e^{o(n)}$. The noise is exponentially smaller
than the cap. Necessity uses uniform laws on codes. We may even
except mass up to the bias cap by conditioning it away, at cost
$O((3/7)^{n/4}e^{o(n)})$ in bias and $1+o(1)$ in local mass factor.
Average conflict alone gives no such tail estimate at the same
threshold by Markov. The sampling proof applies to any finite graph
and any listed bounded observables with the corresponding union cost.
On keyed pentagon indicators local mass is exactly reciprocal size.
No spectral functional is asserted.

## When the random shifts in Priority saturate their scale

An independent specialist derived the following obstruction. Unlike
a universal peak hypothesis on codes, we need a peak only on the seed
or its neighborhood. Write m for seed size, v for neighborhood density,
$r=1-v$, $L=\lceil1/v\rceil$. At a nontrivial character let A,B be
the averages on the seed C and neighborhood V, and S the character
sum on the output. For independent uniform shifts $t_i$,
$$
 \mathbb E[S\overline{\chi(t_i)}]/m=
 r^{i-1}A-(r^{i-1}-r^{L-1})B .
$$
Indeed earlier copies contribute zero, the ith gives the A term and
each later j gives $-vr^{j-2}B$ by excluding the ith neighborhood.
The shift characters are orthonormal. Their coefficients alone give
$\mathbb E|S|^2\ge c m^2 L (|A|^2+|B|^2)$ as $v\to0$ by convergence
of the normalized Gram matrix to that of the independent functions
$e^{-u},e^{-1}-e^{-u}$ on $[0,1]$.

Assume $|A|+|B|$ bounded below. Choose the real or imaginary part
with larger variance $\sigma^2$. Normalize its Doob differences by
$\sigma$, calling them $x_i$. They are $O(L^{-1/2})$. For U the
uncovered sites before i, the unnormalized difference is the chosen
component of the following expression minus its conditional mean
over $t_i$:
$$
 H_i=\sum_{U\cap(C+t_i)}\chi-
 (1-r^{L-i})\frac m{|V|}\sum_{U\cap(V+t_i)}\chi .
$$
This follows by summing expected future survival. Changing a prior
shift changes U on at most $2|V|$ sites, hence changes $H_i$ in
conditional mean absolute value by at most $4mv$. Therefore
$q_i=\mathbb E_{t_i} x_i^2$ changes by $O(v/L)$, by factoring the
difference of squares. The sum of the q's has mean one and variance
$O(Lv^2)=o(1)$ by bounded differences.

For fixed real t the process
$\exp(it\sum_{i\le k}x_i+t^2\sum_{i\le k}q_i/2)$ has bounded
modulus and conditional expected multiplier $1+O_t(L^{-3/2})$
by Taylor expansion. Telescoping and the variance estimate give
the standard normal characteristic function in the limit. Thus
the probability of output bias at most $\epsilon_n\sqrt v$ tends
to zero for every $\epsilon_n\to0$, since output size is at most mL.

For a padded maximum body, a padding character has A equal to one.
Padding fraction strictly below one half by a fixed margin misses
the midpoint bias with high probability. This argument does not
exclude deterministic shifts or other seeds.

For this padded case with growing padding length ($v\to0$) the conclusion extends to every finite
$L\ge1/v$. Here $|B|\le(1+2\cos(2\pi/7))/3<1$, so the first
$\lfloor1/v\rfloor$ coefficients give variance $\Omega(m^2/v)$.
Truncate L at $\lceil2\log(1/v)/v\rceil$ if larger. Expected discarded
size is at most $mv$. Now $|x_i|=O(\sqrt v)$ and each $q_i$ changes
by $O(v^2)$ per earlier shift, giving variance $O(v\log^3(1/v))$
for their sum. Stop before the predictable sum exceeds two, an event
of vanishing probability. The same Taylor errors sum to
$O_t(\sqrt v\log(1/v))$. The tail is negligible on the fluctuation
scale and full size is $O_p(m/v)$ by expectation, proving the claim.

## What coordinated shifts must buy

For a **common** h-site padding block, any law on the result of L
placements, however pruned, has header marginal w supported on at
most L points. Parseval on this marginal alone forces
$$
 L^{-1}\le\sum w_i^2\le 7^{-h}+(1-7^{-h})\beta^2.
$$
In particular at $h/n\to p\in(0,1/2)$ and $L\le(7/3)^h e^{o(n)}$
even deterministic placements miss the midpoint bias. This argument
uses no independence or full coverage. It does not cover varying
padding positions.

For a body covering its whole space, ordered Priority keeps precisely
whole copies whose headers avoid every earlier header neighborhood.
Thus the retained headers themselves form a separated code. Conversely
any separated header set works in any order. If h grows proportionally,
a midpoint output forces header bias exponent at least $b_0/(4p)$
where $b_0=\log(7/3)$. In this regime Parseval forces header log rate
at least $b_0/(2p)$ whenever $b_0/(2p)<\log7$.

This last cost is also enough for the following construction. Let
$R=3.2588588840205$ and
$$
 p_0=1-\frac{\log T}{2\log R}=0.49243053\ldots,\qquad
 s_0=\frac{b_0}{4p_0}=0.43016111\ldots .
$$
It suffices to find separated headers on unbounded lengths h with
bias at most $\exp(-s_0 h+o(h))$. **No size premise** is needed.
Their size K is at least $\exp(2s_0 h-o(h))$ by Parseval. Use
$n=\lceil h/p_0\rceil$ and independently translate the same
rate-at-least-R body for each header, as in [G245](../G245.md).
The size has lower log rate $2s_0p_0+(1-p_0)\log R=\log(7T/3)/2$.
Header characters retain their bias. Every mixed or body-only
character has normalized sum bounded by the magnitude of an average
of K independent mean-zero unit phases, simultaneously
$O(\sqrt{n/K})$ by Hoeffding and a union bound. Hence the midpoint
is reached. By the law rounding above, it even suffices to find
header laws of this bias and local mass $\le\exp(-2s_0h+o(h))$.

The singleton Priority guarantee gives $b_0/2=0.42364893\ldots$,
short of this sufficient exponent. Reaching it would defeat one
converse test only. The numerical threshold uses the C7 lower bound.
On the pentagon taking R equal to its attained theta gives exactly
one half padding and the known singleton guarantee suffices.
