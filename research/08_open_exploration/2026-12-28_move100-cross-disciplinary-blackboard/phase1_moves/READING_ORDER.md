# Which time profiles can force a gap?

[Decoded components](DECODED.md) asks whether earlier noisy readings
necessarily consume extra information at specific times. Unlike
[Missing note](MISSING_NOTE.md) we prescribe a whole trajectory,
including its derivative. Unlike [Peak masks](PEAK_MASKS.md) we also
allow the observed set to depend on the readings.

Use nats. Set $C=\log\Theta(C_7)$ and $L=\log(7/2)$. Let X be a
uniform codeword and Y its output under independent fair bit addition.
Define the step function g on the n equal time slots by
$g_i=I(X;Y_i\mid Y_{<i})$. Its integral through slot i is the
information in the first i readings divided by n.

## Full answer for a single order

At limiting log rate R in $[0,C]$, the possible $L^1$ limits g are
**exactly**
$$
 0\le g\le L,\qquad f(t)=\int_0^t g,\qquad f(1)=R,\qquad
 f(t)\ge R-(1-t)C .
$$
In realizing each profile, for any prescribed sublinear window size
one can also make every group up to that size of remaining body
letters exactly uniform given the decoded prefix component. A final
tag takes a vanishing fraction of sites. Therefore the possible limits
of the mean per-step losses $I(Y_i;Y_{<i}\mid K_{i-1})$ for these
uniform components are exactly $L-g$. In fact the fair edge channel
is the clique channel in the earlier proof at uniform p. Every
coordinate of z is one half, and the tight-edge weights are uniform.

Necessity follows since a transcript leaves a separated suffix code
(the observed prefixes are pairwise confusable), so at most
$(n-i)C$ nats remain. Each reading has noise entropy $\log2$ given X
and entropy at most $\log7$. Full reading recovers X.

### A tree with a sharp transition

Take d consecutive blocks of d sites, each with B choices from a
maximum d-code and independent translations indexed by earlier
choices as in [Peak masks, (2)](PEAK_MASKS.md). Write $m=d^2$,
$r=\log B/d$ and $a=C/L$. That proof gives one tree such that
for **every** mask S and compatible reading the number N of surviving
leaves satisfies
$$
 \log N\le mr-L|S|+
 \max_{0\le j\le d}\{L|S\cap[jd]|-rjd\}+o(m). \tag{1}
$$
Here $[u]$ is the initial u sites. The uniform error is at most
$d\log2+\log(1+5mB)$ without padding. This follows by bounding
the number of compatible children per surviving parent divided by B
as independent [0,1] variables across parents. The exponential moment
at one and union bound over masks and values give the recurrence
in (2) of the linked proof. We use only ordinary adjacent readings.

Take $\lfloor ad\rfloor$ sites in each block and read these k sites
first. The maximum in (1) is $o(m)$ as $r\to C$. Hence conditional
entropy after them is $o(m)$. This proves
$\sum_{i\le k}(L-g_i)+\sum_{i>k}g_i=o(m)$ for that order.
Call these the high and low parts. Independent copies can be
interleaved in any way preserving their internal orders.

### Scheduling and smoothing

Fix q equal time bins and $R>0$. For a uniform real V on [0,1) put
$$
 H_j=q f(j/q)/L,\quad B_j=\lfloor H_j+V\rfloor,\quad h=H_q .
$$
The increments of B are zero or one, with means $H_j-H_{j-1}$.
Only finitely many schedules occur. Give each bin D sites with
$D/m\to\infty$. Use the same $\lceil(h+1)D/k\rceil$ independent
copies for each schedule. For a one bin consume the next D sites of
the stream of concatenated high parts. For a zero bin consume low
parts of copies whose high parts have finished, or fixed filler.

Through bin j the required filler is bounded by the largest positive
shortfall through j, with shortfall at i given by
$$
 (i-B_i)D-\lfloor B_iD/k\rfloor(m-k)
 \le (1-R/C)qD+O(D+m)+o(qD).
$$
Indeed $H_i\ge h-a(q-i)$ and $k/m\to a$. Use the maximum required
filler over all schedules. Append all remaining high parts, then
unused lows and filler. Total length is between qD and
$qD+O(D+m)+o(qD)$ with constants independent of q. All schedules
use the same messages and have the same length.

Choose a uniform finite seed approximating the schedule probabilities
to total variation at most $1/q$. Give each seed its own separated
tag at the end using 0 and 2. Given the seed, expected increments
over schedules on the q bins approximate the bin averages of g in
normalized absolute sum by the high/low estimate. Removing seed
knowledge increases the body increments by nonnegative quantities
summing to at most its entropy by the chain rule, since noise is
fresh and the body letters are part of X. Send d and D/m to infinity
at fixed q, then q to infinity. Bin averages converge in $L^1$,
and the vanishing time dilation from the tail preserves the limit
by continuous approximation. At R zero use a fixed body.

### All local harmonic data in a decoded component

For body length b and desired window $1\le w=o(b)$ choose a binary
matrix with b columns and $s=o(b)$ rows whose every w columns are
independent over the field of seven elements. For independent fair
entries, a fixed nonzero relation holds with probability at most
$2^{-s}$ by exposing one participating bit per row last. There are
at most $\sum_{j=1}^w {b\choose j}6^j=\exp(o(b))$ candidates.

Translate the body by a uniform linear combination of rows and append
the coefficients to the separated tag. This preserves separation and
costs only $s\log7$ in the increment comparison. For each fixed
message and seed, changing one coefficient by one moves every body
position by zero or one. Thus the entire coefficient orbit stays
inside the same prefix component in any body order. Conditional
on that component the coefficients remain uniform even given the
original message and seed. This proves the joint uniformity claimed
above. It does not assert uniformity given the actual noisy transcript.

## A single code against readers with limited choice of mask

Fix **any** budget $h_n=o(n)$ in advance. There are codes at log
rate C such that every adaptive reader of k distinct positions with
final unordered query set S satisfying $H(S)\le h_n$ obtains
$$
 I(X;\text{transcript})=\min(kL,nC)+o(n)
$$
uniformly in k and reader. Private randomness independent of X and
noise is included in the transcript. In particular this holds
simultaneously for every fixed subset, and even for adaptive ordering
within such a subset. We can also impose the preceding joint uniformity
on the body. There is a reader on the very same codes using a mask
of entropy $o(n)$ **above the prescribed budget** that obtains only
$tnC+o(n)$ after $\lfloor tn\rfloor$ queries at every fixed
$0<t<1$. The order of quantifiers is essential.

Use the tree in (1). Take $u=o(m)$ tending to infinity with
$u\gg\log m+\max_{m\le n\le 2m}h_n$, and a uniform index J in
a list of $\lceil e^u\rceil$ permutations of its m sites.
Put the index in a final separated tag, optionally with the shifts
above. Thus $n=m+o(m)$. For a fixed body mask A and random permutation
$\pi$ the probability of
$$
 \max_j\left||\pi^{-1}(A)\cap[jd]|-|A|j/d\right|>\epsilon m
$$
is at most $2(d+1)\exp(-2\epsilon^2 m)$ by [sampling without replacement](https://www.cs.rpi.edu/academics/courses/spring06/random/hoefding.pdf#page=17).
Take $\epsilon=(u/m)^{1/4}$. A list of independent permutations has
with positive probability at most $e^{-u/2}$ bad fraction for
**each** A simultaneously. Indeed the single probability is below
$e^{-2u}$ eventually, so the binomial tail at $e^{u/2}$ is at most
$\exp(-\Omega(u e^{u/2}))$, enough for all $2^m$ masks.

Apply this to the random body portion A of S. Under independent
marginals of J and A the exceptional probability is at most $e^{-u/2}$.
Under their joint law it is at most
$2(I(J;A)+\log2)/u=o(1)$ by binary divergence. This is the only
place the budget enters. Even a large mask entropy is allowed if
the information it contains about J is small enough.

Given the transcript and tag, undo the permutation and translation.
All surviving messages satisfy (1), irrespective of how A arose.
On good masks the maximum term is at most
$\max(0,L|A|-mr)+L\epsilon m$. Thus residual entropy is at most
$(mr-kL)_++o(m)$ on average, including the tag entropy and exceptional
cost. The upper bound follows by the chain rule and full decoding.

Conversely read the short tag first, then the first whole blocks
in the tree's own order, using at most one partial block. These
readings depend only on the tag and the corresponding choices. Whole
blocks recover those choices exactly, so the information is
$tnC+o(n)$. Mask entropy is at most the index entropy. The gap from
the previous maximum is positive per letter at each interior t as
$0<C<L$. In fact the binary divergence estimate forces any reader
losing a fixed positive fraction of n to reveal $\Omega(u)$ nats
about J through its mask.

## What remains

All proofs also work for the pentagon using its own C and L, with
diagonal pairs as inner codes and coefficients modulo five. They
make no uniqueness assumption about optimal codes. No odd-cycle
conclusion is inferred for general graphs.

A temporal deficit at a prescribed time cannot improve the endpoint
by itself. At rate C one order can spread the loss evenly or defer
it to the last fraction $1-C/L$, and a single code can defer it
against all prespecified low-entropy mask budgets. The open variant
is a code handling **all adaptive readers**, with no budget. Even
that property at an unspecified rate would not settle capacity.
At rate $\log T$ it suffices to attain nearly full $kL$ information
through $k/n\to\log T/L$ in a separated construction. Conversely
an adaptive obstruction needs a conversion from arbitrary near-theta
codes before it could prove strictness.
