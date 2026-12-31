# Where the coupled words separate

Use the [paired experiment](PREFIX_NOISE.md#predicting-a-second-word-on-the-same-code)
on a random translated tree of length n, with block size d dividing n,
$d=o(n)$, and any separated base of rate $3\le R\le T$.
All logarithms are natural. Put
$$
g=\log(T/R),\quad a=(2u/s)\log(1/u),\qquad
F(t)=a k_t+g(n-t),\qquad D=\min_t F(t),
$$
where t ranges over block boundaries from 0 to n and
$k_t=|A\cap[1,t]|$. Write J for the length in letters of the common
whole-block prefix of the two words, including n for identical words.

With probability tending to one over the translations, simultaneously
for **all** deterministic A and all optimal couplings,
$$
\delta=D+o(n),\qquad \mathbb E[F(J)-D]=o(n).
$$
This holds also for sets chosen after seeing the tree. The expectation
is for a fixed tree and set. The first differing block is significant
because it ends the common translation history. Charging a fresh
separation constraint in every block would assume that history persists.

## An upper bound on every tree

At fixed Y optimize over full posterior self-couplings confusable on B.
The term for the A part of the cost is fixed by the second marginal.
The chain rule bounds the conditional entropy by
$H(X'_B\mid X_B,Y)+H(X'_A\mid X'_B,Y)$. Equality is attained by
sampling the B pair first and then sampling each A part independently
conditional on Y and its own B part. Thus minimizing the full cost
gives precisely the stated $\delta$.

Sample a common prefix of length t from its posterior. Conditional on
this prefix, the remaining prior is uniform on its subtree, and the
remaining observations use just that subtree and fresh noise. Use its
optimal posterior coupling. This is feasible, with prefix cost $a k_t$
after averaging, zero prefix conditional entropy and suffix cost at
most $g(n-t)$ by the walk gain identity applied on the subtree.
Consequently $\delta\le D$. This argument does not factor the
unconditional posterior across blocks.

## A lower bound resolving the first difference

Let $Z_t$ be the sum of $W_b(x')$ over leaves whose common prefix with
X has exactly t whole letters in complete blocks. The conditional
log-sum inequality, grouping by J, gives
$$
\delta\ge \mathbb E[-\log Z_J]-\log(n/d+1).
$$
Only nonempty groups of positive weight are used. The common prefix
contributes $\exp(-C_t)$ with $C_t=c\,d_H(X_{A\cap[1,t]},Y_{A\cap[1,t]})$.
Uniformly in A the expected maximum of $|C_t-a k_t|$ is $O(\sqrt n)$
by the martingale maximal inequality for the independent noise.
The group at n has exactly this prefix weight.

First fix A. For a uniform source path, reveal its translations and
noise. After a fork at t the next block costs at most one in weight.
Each target path after that block uses independent uniform translations
off the source path. Its expected suffix weight is $T^{-(n-t-d)}$.
There are at most $R^{n-t}$ targets. Hence for $t<n$
$$
\mathbb E_{\rm tree,X,Y}\big[e^{C_t+g(n-t)} Z_t\big]\le T^d .
$$
The maximum over t of the positive log of this expression inside the
expectation therefore has mean at most $O(d+\log n)$. This already
proves the result in probability for any preassigned sequence of sets.

## Simultaneity

Here are details to handle a choice among exponentially many A.
Choose a block boundary h with $h=o(n)$ and $h\ge\sqrt n$, for example
round up $\sqrt n$ to a boundary. Condition on the tree through h.
There are $N=R^h$ equally likely source prefixes with independent
subtrees. For each t consider the random variable
$$
L_t=\log^+(e^{C_t+g(n-t)} Z_t)
$$
with value zero for a zero sum. It is bounded by $K n$ for an absolute K.

For $h\le t<n$, average $L_t$ over the source path and noise within
each subtree. These N averages are conditionally independent, and
the preceding fork estimate applies within each subtree. To control
the maximum over t without accumulating errors, use instead the
within-subtree probability of $L_t>r$, of conditional mean at most
$T^d e^{-r}$.

For $t<h$, label the N prefixes by distinct binary strings of length
$\lceil\log_2 N\rceil$. For each bit and orientation restrict sources
to one side and targets to the other, counting only pairs with fork t.
Condition also on all target subtrees. The source subtree averages
of the restricted tail indicators are still independent (use zero
outside the source side). For any fixed target, the random source
suffix beyond h is uniform, so b there is uniform too. Drop all
weights between t and h after cancelling the common prefix. With at
most $R^n$ targets this bounds the conditional mean of the restricted
exponential by $e^{gn}R^n T^{-(n-h)}=T^h$.
Thus each restricted tail probability has conditional mean at most
$T^h e^{-r}$.

Take $r=h\log T+6\log n$. Hoeffding gives failure probability at most
$\exp(-2N/n^{10})$ for an excess of $n^{-5}$ in any of these averages.
Remove the conditioning and union bound over $2^n$ sets, all cuts and
all bit choices. Every pair for an early fork is covered, so summing
over orientations and bits costs only $O(\log n)$ in the log threshold.
The union of the exceptional source events over cuts and bits has
probability $O(n^{-3})$ for every A on the resulting trees. Hence
$\mathbb E\max_t L_t=o(n)$ uniformly. Substitution in log-sum yields
$D\ge\delta\ge\mathbb E F(J)-o(n)\ge D-o(n)$ as claimed.

## The price of prediction

For a fixed $0<\lambda<1$ put
$D_\lambda=\min_t[(1-\lambda)a k_t+g(n-t)]$.
On the same construction, with high probability, any paired reader
of [prefix noise](PREFIX_NOISE.md#the-price-of-sequential-memory)
with row sums at most s satisfies
$$
\lambda\,\mathbb E\log(\mathrm{score}(X')/W_b(X'))
\le D-D_\lambda+\log S+I(X';L\mid X,Y)+o(n).
$$

Indeed round the reader weights up to multiples of $1/n$, and use
the resulting score divided by $(s+7/n)^n$ as a subprobability p.
Its marginal on any t specified letters is at most $s^{-t}$ by the
read-tree induction. Let $Q=W_b/s^n$. Restrict
$w=Q^{1-\lambda}p^\lambda$ to words whose A cost on each prefix t
is at least $a k_t-n^{2/3}$. For each prefix, Hölder on the suffix
and the prefix bounds give
$$
w_{:t}\le s^{-t}\exp(-(1-\lambda)(a k_t-n^{2/3})).
$$
Thus dividing w by $\exp(gn-D_\lambda+n^{2/3})$ meets the prefix
hypothesis $w_{:t}\le(R/7)^t$ in the
[conditional Bernstein estimate](PREFIX_NOISE.md#1-subprobability-normalization-and-conditional-bernstein).
Apply that estimate directly to the sum over leaves (negate the
argument of the weights and evaluate at zero). Include all A, b,
rounded tables, orders and transitions. For each $S\le 7^n$ the
log count is $O(n^2 S)$, by counting at most
$n S^7(n+1)^7$ choices per row and S starting states.
Indeed $\log S\le n\log 7$, so the Bernstein parameter is at most
$C n^2 S$ and its prefactor at most $C'(n+1)^4 R^d S$.
The displayed S below pays for all dependence on the state count.
Using failure probability $7^{-2n}$ per state count, the estimate gives
$$
\sum_{x'\text{ typical in tree}} W_b(x')^{1-\lambda}
\mathrm{score}(x')^\lambda
\le S\exp(-D_\lambda+O(d+\log n+n^{2/3})).
$$
Here the normalization contributes $(sR/7)^n=e^{-gn}$ and rounding
costs at most a constant factor. Larger state counts are trivial
by bounding each summand by one and the number by $R^n$.

Apply log-sum conditional on X,Y,L, splitting off the atypical event.
Its unconditional probability is $o(1)$ by the second marginal and
the noise maximal inequality. Its log mass is at most $n\log 7$
and splitting costs at most $\log 2$. The left side after log-sum
is the asserted log advantage times $\lambda$ minus $\delta$ and
the advice information. Use $\delta\le D$. This works for any
fixed $\lambda$, or simultaneously on a polynomial grid.

## Two regimes and the rate

Take $k_t=\rho t+O(1)$ using a balanced deterministic schedule.
For sublinear log state count and advice information, if
$a\rho>g$ with fixed slack, choose a small fixed $\lambda$.
Both minima are $gn+O(1)$, so the best advantage is $o(n)$
even at fixed rates strictly below theta. In particular reading
all noisy sites cannot give the proposed uniform gain.

If $a\rho<g$ with fixed slack, $\mathbb E(n-J)=o(n)$.
Use weight one at the first word's symbol and $(s-1)/6$ elsewhere.
The expected log score is $-o(n)$, while the expected negative log
baseline is at least $a k_n$. Thus the best gain is $a\rho n+o(n)$
by the original paired bound. No claim at the critical density is needed.

In fact the optimum over A and even just one-state readers without
advice is $gn+o(n)$ on these trees. To see this take
$\rho=(g-\eta)_+/a$ for arbitrary fixed $\eta>0$ and use the
baseline when $g\le\eta$. Here $\log(T/3)<a$. The matching upper
bound follows from the sequential estimate. This recovers the
unknown rate loss without providing a positive lower bound on it.
The sparse predictor requires knowing that loss or detecting the
transition independently. No rank or complement claim is used.
The argument allows zero loss on theta-attaining products including
nonlinear pentagon controls with their own walk parameters (the
seven-letter reader constants are specific to this cycle).

## What would change the upper bound

Fix $0<\rho<1$ and $3<R_0<T$. Suppose every sequence of bases
with $R\ge R_0$ and depths tending to infinity has, with probability
bounded away from zero over translations, some balanced A
($|k_t-\rho t|\le 1$) with an optimal coupling satisfying
$\mathbb E J\ge\epsilon n$ for fixed $\epsilon>0$.
Then
$$
\Theta(C_7)\le\max(R_0,T\exp(-a\rho)).
$$
Indeed any base above this maximum can be held fixed and repeated
at increasing depths. The positive slope $a\rho-g$ would force
$\mathbb E J=o(n)$ uniformly, contradicting the hypothesis.
Conversely a strict gap lets one choose a smaller positive density
with negative slope uniformly, giving $\mathbb E J=n-o(n)$.
Thus mere existence of some such density is equivalent to strictness.
A useful proof needs an independent lower bound on prefix agreement.
