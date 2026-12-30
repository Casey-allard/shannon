# A seven-phase delay and Doppler experiment

[Interactive I/Q scope](../checks/iq_scope.html) · [FFT and pilot replay](../checks/radar_iq.py) · [G238](../G238.md)

[Polar contact](POLAR_CONTACT.md) already uses two complex coordinates
and an offset inside a product. [Ring readout](RING_READOUT.md)
recovers a full histogram with exact precision. For a zero-error
decision we need only a support test. Change the product to a sum
of nonnegative penalties so cyclic shifts can all be checked by FFT.

The analogy is the [complex baseband representation in pulsed radar](https://wikis.mit.edu/confluence/download/attachments/206766842/Semeter_RadarSignalProcessing.pdf).
These are finite alphabet correlations. There is no continuous
propagation or velocity estimate.

## Two different decisions

Let $c=\cos(2\pi/7)$, $\zeta=e^{2\pi i/7}$ and
$R_k=\sum_j\zeta^{k(y_j-x_j)}$. Then
$$
 (c+1/2)n-(1+c)\Re R_1+\tfrac12\Re R_2
 =\sum_j(1-t_j)(c-t_j),\quad t_j=\Re\zeta^{y_j-x_j}.
$$
The summands vanish at 0 and ±1 and exceed one at every other
difference (use $.62<c<.63$, $\cos(4\pi/7)<-.22$).
This is the symmetric confusability test. For a received signal y
from the typewriter channel $y=x+\{0,1\}^n$ use instead
$$
 n\cos(\pi/7)-\Re(e^{-i\pi/7}R_1).
$$
Every term vanishes at 0 and 1 and is at least
$\cos(\pi/7)-\cos(3\pi/7)>.67$ elsewhere. Output 1 from input
0 passes the symmetric test against the wrong input 2. The directed
test rejects it. Both tests have a constant absolute gap before
normalization. Numerical errors still have to be bounded in any
certified implementation. Use direct modular tests to certify.

For $T_{d,r}x(j)=x(j-d)+rj$ with cyclic time modulo n and phase
modulo seven, correlate $\zeta^{k(y_j-rj)}$ against the shifted
$\zeta^{kx_j}$. For each r and k one circular correlation computes
every delay in $O(n\log n)$ arithmetic. This is per reference word,
not a fast search through an exponential codebook.

## A rate-preserving construction

Let $m\ge3$ be coprime to seven, $b=m^2$, $n=7b$.
Repeat a fixed pattern every b sites. Put zero on $0,\ldots,m-1$
and three on $m,2m,\ldots,(m-1)m$. In the separate orbit
$m+1+tb$, $0\le t<7$, put a three at t=0 and zeros elsewhere.
Use **any** separated payload code on the $n-14m$ remaining sites.
All $7n$ transforms of every resulting word are jointly separated.

Indeed the differences between the two constant groups include
$1,\ldots,b-m$ and their negatives, covering every nonzero
residue modulo b. For two delays differing modulo b, align two such
opposite tags. For equal delays modulo b align a repeated zero.
If the two ramps differ, the seven copies of the comparison traverse
all residues since b is invertible modulo seven. If ramps agree but
delays differ modulo b, the opposite tags already separate. If ramps
agree and delays agree modulo b but differ modulo n, use the unique
three on the separate orbit. Identical parameters preserve payload
separation. Thus one can recover delay, ramp and payload under the
original binary uncertainty. The diagram demonstrates alignment
with a known reference.

The root tends to the payload root since $14m/n\to0$ and
$\log(7n)/n\to0$. Conversely these are ordinary separated words.
Thus the same capacity is attainable with this discrete synchronization
requirement. This statement does not grant invariance under the whole
generated group. Composing delay and ramp can contribute a constant
phase ±1, which is confusable with the original. Delays restricted
to multiples of seven do form a group with the ramps.

## Rotation in the sampled law

[Entropy Monte Carlo](ENTROPY_MC.md) used the edge factor
$f(y-x)f(x+y-1)$ with $f(j)=1-a\cos(6\pi j/7)$. Change the first
argument to $y-x-d_t$ for prescribed drift. This is a phase model,
not a simulation of the fluid equations. With differences alone
one can translate by cumulative drift on an open chain. The unary
and sum terms fix a reference. Reversing the order negates and
reverses the drift and preserves E. For 64 letters the transfer
calculation gives the following inverse roots.

| Strength | 0 drift | +1 or −1 | Alternating +1,−1 |
|---|---:|---:|---:|
| 1/2 | 2.289916 | 2.557146 | 2.563593 |
| 1 | 1.806085 | 2.303997 | 2.317543 |

Run the sampler with --drift 1, --drift -1 or --drift 1 -1.
The following uniform bound supersedes comparing more schedules.

## All fixed drift schedules at these two strengths

Use the unnormalized edge weights
$W_t(x,y)=f(y)f(y-x-d_t)f(x+y-1)$. At strength one remove letter
zero since it has zero unary weight. For a block of k transitions
let U be the product of W matrices. Form L by multiplying their
pair matrices $W_t\otimes W_t$ restricted at every step to
confusable pair states. Retain only diagonal endpoints, so
$L(x,y)$ counts weighted confusable path pairs from common x to
common y. Zero L implies zero U by identical paths.

[Integer replay](../checks/phase_drift.py) certifies
$\max_x\sum_y U(x,y)^2/L(x,y)<(16/5)^k$ omitting zero terms,
over all $7^k$ choices. For strength one k=4 the upper bound is
89.56663221. For strength 1/2 k=5 it is 332.20339113.
Each f is bounded on both sides by scaled integers from the cubic
bracket for $\cos(\pi/7)$. Scales cancel between squared U and L.

For clarity, partition the n−1 transitions into full blocks and
a remainder of length h. Sum the single-path weights over boundary
letters, with the first unary f included. Restrict the confusable
pair partition sum to paths identical at every boundary. Its terms
are products of L with the first squared unary. Cauchy–Schwarz
bounds the squared single partition sum divided by the restricted
pair sum by the sum of products of $U^2/L$. The initial sum costs
at most seven. Expose the remainder as h separate transitions,
each costing at most seven. Hence
$$
 E^{-1}\le 7^{1+h}(16/5)^{n-1-h}.
$$
The limiting upper root is at most 3.2 for either fixed strength
and any deterministic drift sequence, below the Ocean checkpoint.
This does not cover feedback, mixed strengths or general interacting
waves. The certificate uses seven-letter weights and implies no
universal bound for the pentagon, W32.3 or Haemers G27.
