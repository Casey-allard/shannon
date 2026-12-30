# Which linear coordinates can separate a flat set?

[Priority laws](PRIORITY_LAWS.md) prices common padding.
[Orientation](ORIENTATION.md) randomizes the outputs of a specific
wiring. Drop both assumptions and fix an arbitrary C in the vector
space before choosing coordinates.

## Any fixed set

Let $N=7^n$, $b=\log(7/3)$, $|C|\ge\exp(an-o(n))$ with $a>b$,
and maximum normalized nonconstant Fourier bias
$\beta\le\exp(-sn+o(n))$ for $s>0$. In a uniform ordered basis
the probability that C is separated is at most
$$
 \exp\left[-\left(\frac{s(a-b)}{\log3}-o(1)\right)n^2\right].
$$
The coefficient exceeds .00509 for the header target (take $a=2s_0$
by Parseval), and .03393 at the midpoint (take $a=(b+\log T)/2$,
$s=b/4$). The union bound permits an advance list of up to
$\exp((s(a-b)/\log3-\epsilon)n^2)$ sets with uniform parameters
and still gives vanishing probability of any success.

After i columns let U be C plus all ternary combinations of these
columns and $u=|U|/N$. For the next column v define
$U'=U\cup(U+v)\cup(U-v)$. Two tests have opposite density costs.

1. Call a step slow if $|U'|\le(3-\delta)|U|$. The loss from
   $3|U|$ is at most $2|U\cap(U+v)|+|U\cap(U+2v)|$.
   For uniform v on the whole group its expectation is at most
   $3u|U|$. Thus slow steps have probability at most $3u/\delta$.
2. Success requires $(C+v)\cap U=\varnothing$ by linear independence
   and separation. The fraction of C translated into U has mean u
   for uniform v. Its variance is at most $\beta^2 u(1-u)$ by
   Parseval, since averaging translates by C multiplies nonconstant
   Fourier coefficients by numbers of modulus at most $\beta$.
   The empty event has probability at most $\beta^2(1-u)/u$.

Conditioning v outside the span costs at most $7/6$. Taking the
smaller bound gives a conditional probability at most
$q=(7/6)\sqrt{3/\delta}\,\beta$ for a slow step passing the empty
test. In every successful order at least
$$
 L=\max(0,\lceil n-\log(N/|C|)/\log(3-\delta)\rceil)
$$
columns must come from lists of at most q times the available
columns defined by these tests on the actual prefix. Indeed even
slow steps cannot decrease size. For $\delta=1/n$, $q<1$ eventually.
Union over the designated positions and iterate conditional
probabilities to get $2^n q^L$.

One good basis only supplies $2^n n!$ signed permutations automatically.
Their fraction is $\exp(-n^2\log7+o(n^2))$, so no contradiction
follows. For pentagons replace 7 by 5 and $7/6$ by $5/4$. This allows
known exceptional coordinates including keyed optimal blocks.
Neither argument here asserts a spectral point or applies to the
Schläfli complement. W32.3 is unchanged.

## A deterministic restriction for quadratic graphs

[Vertical](VERTICAL.md) uses local incidence constraints. Instead
let $C=\{(x,f(x)):x\in\mathbb F_7^m\}$ with k arbitrary quadratic
outputs and $n=m+k$. Let $H_w$ be the Hessian of $w\cdot f$ and
$r=\min_{w\ne0}\operatorname{rank}H_w$. Then $\beta=7^{-r/2}$.
Indeed the autocorrelation of the phase of $w\cdot f$ vanishes off
the radical and equals a linear character on it by differencing.
Fourier transformation gives squared normalized magnitudes zero or
$7^{-\operatorname{rank}H_w}$, with the latter attained. Pure input
modes vanish.

An independent specialist found the following necessary inequality:
$$
 3^m-1\le(T^k-1)(3^{m-r}-1).
$$
Use the ternary probability proportional to $(1,2\cos(\pi/7),1)$.
Its Fourier transform g is nonnegative, $g(0)=1$, $\sum g=T$.
For each nonzero ternary d the affine derivative $f(x+d)-f(x)$
must miss the output cube. Average the product probability there
over x and expand in characters. Only $H_w d=0$ terms survive.
The constant one must be canceled, so
$\sum_{w\ne0:H_w d=0}g^{\otimes k}(w)\ge1$.
Sum over d and pivot each Hessian. At most $3^{m-r}-1$ nonzero
ternary vectors can lie in its kernel. This proves the inequality.
At header bias $r/n\ge2s_0/\log7-o(1)$, whence
$k/n\ge2s_0\log3/(\log7\log T)-o(1)=.40501282\ldots-o(1)$.
Root size is at most 3.182897 asymptotically, still above the
required 2.363922… . Bent components all of full rank are impossible.

Even in the remaining range, fix f before a uniform change of input
basis. Over all directions the same weighted test admits at most
$(T^k-1)(7^{m-r}-1)$ nonzero directions. Thus their fraction is at
most $T^k7^{-r}$, exponentially small since
$(1-2s_0/\log7)\log T<2s_0$. Every input basis vector must pass.
Conditioning successively costs at most $7/6$ per column, so success
probability is at most $((7/6)T^k7^{-r})^m$. This leaves specially
aligned radicals open.

## Every coordinate order at the midpoint

[G249](../G249.md) suggested testing the Fourier algebra norm of U.
Density must be proved before that test gives an exponential cost.
Unlike an assumed expansion rate for a typical prefix, the following
holds in **every** successful basis for **every** proper coordinate
subset J. Put $i=|J|$, $l=n-i$, and form U using J. Then
$$
 \frac1N\sum_{\xi\ne0}|\widehat{1_U}(\xi)|
 \ \ge\ \frac{u}{\beta}
 \ \ge\ \frac{|C|}{\beta T^i7^l}.
$$
Indeed one remaining basis vector v has $C+v$ disjoint from U.
Expand the zero inner product in frequencies and bound each nonzero
C coefficient by $|C|\beta$. For density, slice C by the l remaining
coordinates. Each nonempty i-dimensional fiber of size m is separated.
Its closed neighborhood occupies fraction at least $m/T^i$ by the
[Priority](PRIORITY.md) packing guarantee and Lovász. Sum over fibers.

Thus at the midpoint the log norm per original coordinate is at least
$.03584245-(l/n)\log(7/T)-o(1)$, positive even for $l/n=.048$.
At the header target it is at least $.09122-(l/n)\log(7/T)-o(1)$,
positive through .122. In particular the neighborhood cannot be a
disjoint union of subexponentially many affine subspaces in these
ranges, since each has Fourier algebra norm one. The disjointness
qualification matters. Overlapping unions need not obey this estimate.

When the full neighborhood is exponentially sparse its norm need
not be small. Nor does a lower bound for a proper subset of coordinates
give one for the full set. A converse using this result still needs
a low-norm witness for some J. More generally, every real test h
supported in U obeys the same first inequality with absolute mean
in place of u. The inequality even holds if h merely vanishes on
one unused translate of C. Its usefulness requires a way to build
such tests from the geometry with mean large relative to norm.
