# Parallel feedback with a private order

[Graph avoidance](AVOIDANCE_GAME.md) compares simultaneous tests and
full sequential information. Here the separated code is fixed before
the tester draws any coins. Every row is marked once. All marks in a
batch must be submitted before seeing that batch. Afterward it suffices
to learn one pivot from each occupied row and which rows are empty.

Let $G=C_7^{\boxtimes t}$, $Q=7^t$, $a=\alpha(G)$,
$\lambda=-\log(1-a/Q)$. Let H be any finite nonempty exterior graph
with $b=\alpha(H)$ and $N=|H|$. Use natural logs. Write P for minus
the log of the best guaranteed probability of missing every codeword
in $G\boxtimes H$, and set $D=(7/2)^t/a\ge1$.

## A bound independent of the number of exterior vertices

For any $r\ge1$ batches, with the schedule chosen privately,
$$
 \lambda b\le P\le(2\rho-1)\lambda b,\qquad
 \rho=(1+D)^{1/r}.
$$
The lower estimate follows by placing independent random translates
of an a-word code on b separated rows, exactly as with full feedback.
The tester gets no information about unseen translates.

For each row draw an independent uniform priority in $(0,1]$. Use the
r intervals with endpoints $p_i=(\rho^i-1)/D$ for $0\le i\le r$.
For any row having an occupied neighbor in an earlier batch, copy
one pivot from that neighbor. Separation guarantees a miss there.
Else use an independent uniform mark. Call the latter rows fresh.

Fix the code. Write $c_z$ for each row size. On its occupied support
let $d_z$ count the occupied closed neighborhood. Given the smallest
priority u of the other occupied neighbors (one if absent), a fresh
row has priority at most the upper endpoint of u's interval, hence
at most $\rho u+(\rho-1)/D$. The mean of u is $1/d_z$.
Also
$$
 \sum_{z:c_z>0}1/d_z\le b,\qquad
 \sum_z c_z\le (7/2)^t b .
$$
Indeed the strict local minima form an independent set. For the
second inequality restrict pivots to a random product of uniform
cycle edges. The retained words have distinct separated exteriors
and each survives with probability $(2/7)^t$.

Conditional on the priorities the negative log miss probability is
the sum of $-\log(1-c_z/Q)\le\lambda c_z/a$ on fresh rows. Its mean
is at most $\lambda(\rho b+(\rho-1)b)$. Jensen gives the claim.
Thus even for enormous H the excess factor tends to one if $r/t$
tends to infinity. Any diverging r suffices at exponential scale in t.
Replacing a by a certified lower bound in D also works.

## Explicit short seeds for the schedule

Only the schedule is compressed here. The fresh marks still use
independent coins. Take a binary field of order L with
$\max(2,N)\le L<2\max(2,N)$ and evaluate a uniform polynomial of
degree at most four at distinct row addresses. Number field elements
from 1 through L and divide by L. Interpolation gives five-wise
independent uniform grid priorities from $5\log_2 L$ bits. This
uses the limited independence idea of
[Pătraşcu and Thorup](https://arxiv.org/abs/1302.5127).
The following estimate includes ties and the batch boundaries.

Condition on a row priority x. If $x>\delta=(\rho-1)/D$, freshness
requires no other occupied neighbor at priority at most
$y=(x-\delta)/\rho$. Their count has mean
$\mu=(d_z-1)\lfloor Ly\rfloor/L$ and fourth centered moment at most
$\mu+3\mu^2$ by expanding the fourth power using four-wise independence.
For $k=d_z-1>0$ and $y\ge 2/k$, we have $\mu\ge ky/2\ge1$ since
$k\le L$. Hence the zero probability is at most $16/(ky)^2$.
Use one for smaller y. The resulting decreasing bound on the grid
has mean at most its integral, at most
$\delta+\rho(2/k+8/k)\le\delta+20\rho/d_z$.
This last bound also holds for isolated rows. Consequently
$P\le(21\rho-1)\lambda b$ with this menu. At $N=7^m$ the schedule
uses only $O(m+1)$ bits.

## Why a single public partition behaves differently

Let $H=\overline{G}$, taking the complement **after** the power.
Then $b=2^t$ by projecting cliques. For any fixed ordered partition
into at most r batches, even with arbitrary correlated private marks,
$$
 P\ \ge\ 1/(rL_t),\qquad L_t=\binom{t+3}{3}.
$$
More generally if one schedule has probability w, the lower bound
is $w/(rL_t)$. Schedules here are sampled before any row observations.

Choose a largest batch U of that schedule. Use the separated code
$(g(z),z)$ for $z\in U$, where g is a uniform signed coordinate
permutation followed by a uniform translation. It is separated
because distinct confusable exteriors are nonconfusable pivots.
Earlier rows are empty, so conditional on this schedule the marks
on U are independent of g. Fix them arbitrarily.

Let X count hits. Then $E X=|U|/Q$. Conditional on a hit at z the
signed permutation is still uniform. For a different row v, the
difference $g(v)-g(z)$ is uniform on the orbit of $v-z$. Each
orbit O has at most $|O|$ candidates v and each contributes at most
$1/|O|$. The orbits are exactly the histograms of absolute cyclic
differences 0,1,2,3. Including the hit at z gives
$E X^2\le L_t E X$. Cauchy gives hit probability at least
$|U|/(QL_t)$. Average over marks and extract one code. Finally
$-\log(1-p)\ge p$ for hit probability p. This use of the
[GLn type grouping](https://github.com/Casey-allard/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/ForMathlib/Entropy/MethodOfTypes.lean#L56-L87)
cancels each multiplicity against its own orbit probability.

## Consequences and the missing physical implication

For subexponential r the supremum of $P/b$ over H with a public
partition has t-th root tending to $1/2$. The matching upper estimate
is $(7/4)2^{-t}$ by independent marks, the chord and the edge boxes.
For private schedules and diverging r the same supremum has t-th
root tending to $\Theta(C_7)/7$, even with the short seeds.
Here $a/Q\le\lambda\le(7/4)a/Q$. On the complement example the
separation is exponential since $2\vartheta(C_7)/7<1$.
For subexponential diverging r a menu attaining the latter rate
there must have at least $(7/(2\Theta(C_7)))^{t-o(t)}$ schedules
by the largest atom bound.

The complement is an auxiliary graph. This comparison does not
establish a gap for $H=C_7^{\boxtimes m}$. For these actual exteriors
and $n=t+m$, any diverging r gives $7^{t/n}P^{1/n}\to\Theta(C_7)$
by the two bounds and the capacity limit (also for bounded t or m).
One still needs an upper estimate on this cost independent of the
unknown $A_t,A_m$. A static family count cannot be inferred directly
from a private schedule because the copied pivots depend on the code.
