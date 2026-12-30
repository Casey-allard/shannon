# Local lists, distinct rivals and a seventh-root wave

[Static tests](PRODUCT_OBSERVATIONS.md) · [G233](../G233.md) · [G234](../G234.md) · [G235](../G235.md) · [Replay](../checks/rival_waves.py)

The binary output box of x is $x+\{0,1\}^n$. Write K for maximum
list size at one output, D for the largest number of boxes meeting one
box, counting itself. A word has D−1 distinct rivals if it achieves
this maximum. For M words the actual independent set rate R (in
root units) gives $D\ge M/R^n$ by greedy selection. Thus the bare
question about separated unit-change coverings at the Lovász radius
is already equivalent to equality by [Safe centers](SAFE_CENTERS.md).
There is no evidence that an arbitrary large clique wastes an exponential
fraction of covering volume. We impose an explicit list condition instead.

[Dalai and Polyanskiy](https://arxiv.org/abs/1702.07703) use distance
spectra for reliability on the typewriter channel. Here we ask how
many distinct competitors there are collectively across *all* outputs.
Unlike [Peak masks](PEAK_MASKS.md) we permit collisions on the full
set of sites and price them separately from the worst list.

## A finite inequality on every subset

Let $u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$,
$b=\log_2(2u)=0.1504508\ldots$. For a probability p on n-letter
words let $E_s$ be the sum of $p_xp_y s^{d_H(x,y)}$ over ordered
confusable pairs including equality. Put
$$
 A=-n^{-1}\log\max_z p(z-\{0,1\}^n),\qquad
 B=-n^{-1}\log E_1 .
$$
Averaging the list mass over the corners of a random word gives
$E_{1/2}\le e^{-nA}$. The matrix with diagonal one and weight u on
the two neighbors is PSD by the seven Fourier eigenvalues. Taking
tensor powers and retaining its constant mode, then using Hölder,
$$
 T^{-n}\le E_u\le E_{1/2}^{1-b}E_1^b,\qquad
 (1-b)A+bB\le\log T.
$$
On any subset with closed degrees at most L in the original family,
apply this to the uniform distribution on the subset. Its size is at
most $T^n K^{1-b}L^b$. Thus for $K=e^{o(n)}$ and rate
$r=\lim n^{-1}\log M>\log T$, outside an exponentially small
fraction every word has closed degree at least
$\exp(n((r-\log T)/b-\epsilon))$ for fixed positive epsilon.
The slope is $1/b=6.64668\ldots$. At root 10/3 this forces a log
degree per letter of at least 0.03131 asymptotically. The estimate
vanishes at T. It has no positive intercept there.

## Exact translation to actual families

For any fixed p, one can attain rate A with subexponential lists
and log maximum closed degree per site at most $(A-B)_+$ in the
limit. Sample $N=\lfloor e^{mnA}\rfloor$ indices from $p^{\otimes m}$
independently. Each output list has mean at most one. Its probability
of size at least k is at most $1/k!$ by the factorial moment, so
$k=mn$ suffices by a union bound as m grows. Expected total closed
degree is at most $N+N^2e^{-mnB}$. Markov gives a realization
satisfying the list bound and at most three times this degree sum.
Remove rows above twice the realized average, then deduplicate.
At least $N/(2mn)$ words remain, proving the assertion.

Consequently for $0\le t\le1$ the exact supremum over sequences
with $\log K=o(n)$ of the limiting upper score
$\limsup (\log M-t\log D)/n$ is
$$
 F(t)=\sup_{n,p} ((1-t)A+t B).
$$
The converse uses uniform p on the family. In the lower bound, if
$B>A$, replace p by a uniform independent set with rate at least B.
Indeed moving the combined mass of two conflicting atoms to one of
them can only decrease $E_1$ for the better choice, by affinity.
Iterate and apply Cauchy–Schwarz on the independent support.
Thus $F(0)=\log(7/2)$, $F(b)\le\log T$, $F(1)=\log R$.
F is convex and nonincreasing by the score formula. Equality at
Lovász requires a flat segment at $\log T$ from b through one.
A strict deficit anywhere there proves strictness. The characterization
does not add a covering guarantee to the sampled families.

## Why a single harmonic changes the tradeoff

The two obvious points are the separated limit $(\log R,\log R)$
and the uniform point $(A_0,B_0)=(\log(7/2),\log(7/3))$.
Products interpolate them. The assumption that the line between
them is best fails, even allowing the largest possible R.

For odd d take the law on d letters
$$
 7^{-d}\left(1+\cos\left(\tfrac{2\pi}7\,3\sum_i x_i\right)\right).
$$
Set $y=\cos(3\pi/7)$, $x=(2\cos(\pi/7)-1)/3$.
A binary average multiplies the complex oscillation by a phased
factor of magnitude y at each site. The uniform average over
$0,\pm1$ multiplies it by $-x$. Orthogonality gives mean square
1/2 for the cosine, so
$$
 A_0-A\le\log(1+y^d)/d,\qquad
 B-B_0=-\log(1-x^d/2)/d .
$$
The sign depends on parity. For even d the conflict probability
increases. For odd d the gain divided by the allowed loss is at
least $(x/y)^d/2$, unbounded. Thus for **every** fixed $t>0$ the
uniform point is strictly suboptimal for F(t). This says nothing
about continuity of the optimal degree at the endpoint. It rules
out any finite supporting slope through that particular point.

Already d=15 gives a ratio above 7, while the chord gain per unit
loss $(\log R-B_0)/(A_0-\log R)$ is below 7 even at T.
Use the conservative rate $A_0-\log(1+y^{15})/15$ by sampling
at that rate, and mix with either endpoint. This improves the chord
for **every interior rate** between $\log R$ and $A_0$. It remains
a list construction. In particular B here is below $\log3$, so
greedy extraction cannot certify a record from this estimate.

### What depends on seven

For odd cycle size q use the highest frequency $(q-1)/2$. Then
$y=\sin(\pi/(2q))$ and $x=(1-4y^2)/3$. Thus $x>y$ exactly when
$y<1/4$. Seven is the first odd cycle with this property. Five fails.
This particular advantage persists at larger odd sizes.

There is also an exact heptagon constraint on changing frequencies.
With $\zeta=e^{2\pi i/7}$, doubling runs through $1,2,4$ and back.
These represent all nonzero frequencies up to sign. Along this orbit
$$
 \prod_{j=1,2,4}(1+\zeta^j)=1,\qquad
 \prod_{j=1,2,4}(1+\zeta^j+\zeta^{-j})=-1.
$$
The first telescopes by doubling. For the second use
$\zeta^{-j}(1-\zeta^{3j})/(1-\zeta^j)$ and $3=-4$ modulo seven.
Thus a balanced three-site sweep has binary magnitude 1/8 and
ternary magnitude 1/27. It **reverses** the advantage of holding
the third frequency. The calibration is specific to the two filters,
with no complement claim (W32.3) or assumed equality for Haemers G27.
The general finite bound applies on the pentagon with its own u and
T, including nonlinear keyed codes.

## Poincaré balls and the same binary corners

[Earlier probes](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_deformation/HIDDEN_DIMENSION.md)
use shattering and local doubling. Hyperbolic space allows growth
without a global doubling constant. Pair the probes instead.
For query $v\in\{-1,1\}^n$, exactly one of $+e_i,-e_i$ is confusable
with v for each i, namely $v_i e_i$. Any hyperbolic representation
with a common distance threshold therefore realizes all $2^n$
strict nearest-probe sign patterns.

In the [Poincaré ball](https://brice.loustau.eu/ressources/book.pdf#page=197)
the distance comparison to probes a and c compares
$\|z-a\|^2/(1-\|a\|^2)$ with $\|z-c\|^2/(1-\|c\|^2)$.
Divide by $1+\|z\|^2$ and subtract. The result is affine in the
Klein coordinate $2z/(1+\|z\|^2)$, since the coefficient of
$\|z\|^2$ in the difference equals its constant term.
If the dimension is below n the n linear parts are dependent.
A nonzero linear combination of the affine functions is constant,
contradicting the two sign patterns aligned and anti-aligned with
its coefficients. Thus dimension is at least n, even with a new
threshold at each length. This does not exclude dynamical encoders,
variable decision rules or a product of disks with maximum distance.
A regular heptagon in each disk with threshold between the first and
second chord lengths in hyperbolic distance realizes the latter exactly.

## Remaining question

For strictness try to improve the **intercept** of F at an interior
t above b. A near-saturating sequence there would need both A and B
near log T if F is bounded at b and one as above. A harmonic that
improves only the uniform point cannot decide this. The open task is
to transfer the wave to near-separated laws, where a high peak can
occur at every occupied corner, or prove a uniform obstruction.

## Can many third harmonics supply the missing gain?

G235 suggested a Riesz product to amplify the small gain. Unlike a
single Fourier support test we allow arbitrary dependencies, phases
and even small lower harmonics on the conditional lines. The following
barrier requires control of the **conditional** law, not the marginal.

Suppose k sites have the following property. For each such i, given
any assignment of the other letters of positive probability, the
resulting law v on site i satisfies
$|\widehat v(1)|+|\widehat v(2)|\le h$, $h=1/25$, with transforms
taken as expectations of characters. By mixing this holds also given
any earlier sites, in any order. Put $c=\cos(\pi/7)$. Nonnegativity
of the inverse Fourier series at a letter where the third harmonic is
within $\pi/7$ of its trough implies
$|\widehat v(3)|\le(1+2h)/(2c)$. For any two such laws v,w, their
independent letters are confusable with probability at least
$$
 z=\frac{3-6h^2-(2c-1)(1+2h)^2/(2c^2)}7>1/3 .
$$
Indeed the Fourier multipliers for the closed neighborhood are 3 at
zero, bounded by 3 at modes 1,2, and $1-2c$ at mode 3. Pair conjugates
and take the adverse phase for each.

Expose all other sites of two independent words first. Their probability
of being confusable there is at least $T^{-(n-k)}$ by the PSD bound.
Given any two surviving prefixes the next letters are independent under
their respective conditional laws. Therefore
$$
 E_1\ge T^{-(n-k)}z^k,\qquad B\le\log T-(k/n)\log(Tz).
$$
Even with h=1/25, a B reaching the Ocean checkpoint requires $k/n<0.14$.
For a uniform separated law B is its actual rate. At the Lovász rate
only a vanishing fraction of sites could satisfy this property. In
particular Fourier support in $\{0,3,-3\}^n$ gives h=0 on every
line and $e^B<2.8$. A product of many waves that stays in this
support cannot work. The inequality does not force mixing on typical
lines. Even one exceptional conditioning can disqualify a site.

There is a specific way out. Since $3+3=-1$ and $3+3+3=2$ modulo
seven, overlapping third-frequency factors can populate both missing
bands. The next test is to account for their signs and the resulting
increase in peak box mass before treating that overlap as amplification.
