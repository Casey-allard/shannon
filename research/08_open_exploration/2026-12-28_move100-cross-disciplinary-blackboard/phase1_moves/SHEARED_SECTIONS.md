# Uniform hits from repeated systematic codes

Take ANY separated code $(x,z(x))$ with one word per pivot
$x\in K=\mathbb F_7^t$, $t\ge1$, and $z(x)\in\mathbb F_7^s$.
Put $Q=7^t$ and $L=\binom{t+3}{3}$. For **every** m there is a
distribution on systematic separated codes of $Q^m$ words at length
$m(t+s)$ such that for every static function f from exteriors to pivots,
$$
 \Pr[\exists\text{ selected }(y,z)\text{ with }y=f(z)]
 \ge p_t=\frac1{1+2(L-1)}.
$$
The distribution is independent of f. Distinct messages may share
an exterior. The [Move 97 trees](../../2026-12-27_move97-localized-extraction/SUBCODES.md)
used independent node translations for partial boxes. Here we retain
the exterior and use one triangular map with shared subdiagonals
against arbitrary functions. A signed permutation on all tm coordinates
would give an orbit count growing with m.

## Construction

For each message $u\in K^m$ retain $Z(u)=(z(u_1),\ldots,z(u_m))$.
Uniformly permute input blocks to get v. Identify K linearly with
the field of order Q. Before an independent uniform output block
permutation use
$$
 y_i=Bv_i+\sum_{j<i}a_{i-j}v_j+b_i .
$$
B is one uniform signed coordinate permutation in dimension t.
The $m-1$ subdiagonal coefficients and m shifts are independent
uniform field elements, independent of all permutations.
At the first different v block the pivot difference is transformed
by B alone. Its original exterior partner is still present. Thus
separation holds and the triangular map is bijective.

## A prefix agreement estimate

Set $h(u)=f(Z(u))$. Take independent uniform messages U,V. Read
inputs in input order and h in inverse output permutation order.
Let J be the first output disagreement (infinity if none).
For fixed nonzero $\delta\in K$ let $q_{ij}$ be the probability of
agreement through j outputs conditional on agreement through
$i-1$ inputs and difference $\delta$ at i. The suffixes remain
independent and both orders remain uniform. We claim
$$
 \sum_{i=1}^m p_i^\delta := \sum_{i=1}^m(q_{i,i-1}-q_{ii})
 \le 2-1/m.
$$

Fix the output order and j. Expand the vector indicating the
j-output prefix in orthonormal characters on the uniform input
product. Its mean squared norm is one. In the expected inner product
for U,V, common translation invariance leaves only equal frequencies.
A frequency S supported on r blocks contributes its squared Fourier
norm times
$$
 \frac{\binom{i-1}r+\beta_S\binom{i-1}{r-1}}{\binom mr}.
$$
Indeed independent suffixes kill any frequency using them.
The support may be entirely in the common prefix or include i.
In the latter case $\beta_S$ is the average real part of the
characters at $\delta$ over the r nonzero components, by the
uniform input permutation. Take the constant multiplier as one
for r zero. Taking real parts preserves the agreement probability.

By Pascal and $\beta_S\le1$, the increment from i to $i+1$ of
each nonconstant multiplier is at most
$\binom i{r-1}/\binom mr$. For $i<k=\lceil m/2\rceil$ this is
at most $r2^{1-r}/m\le1/m$ by comparing the $r-1$ falling factors
of i and $m-1$. The same bound holds after averaging output orders.
Consequently the first k terms sum to
$$
 q_{1,0}-q_{kk}+\sum_{i<k}(q_{i+1,i}-q_{ii})\le1+(k-1)/m.
$$
For $i>k$, fix inputs and input order. With r differing outputs
the probability of $J=i$ is zero for r zero, otherwise
$\binom{m-i}{r-1}/\binom mr\le1/m$ by the same comparison.
This proves the claim.

## Two hits

Let X count hits. Translations give $E X=1$. Identical messages
contribute one to $E X^2$. For a random ordered pair the input
condition defining $q_{ij}$ has probability $Q^{-i}$. To hit twice
requires $J=i$, matching B on the difference at i (probability at
most $1/|O_\delta|$ for the signed orbit), and matching the remaining
differences (probability $Q^{-(m-i)}$). Indeed the suffix depends
triangularly on $a_1,\ldots,a_{m-i}$ with diagonal $\delta\ne0$.
Matching the first entire message costs $Q^{-m}$ independently
by translation. Multiplying by $Q^{2m}$ ordered pairs gives
$$
 E X^2\le1+\sum_{\delta\ne0}|O_\delta|^{-1}\sum_i p_i^\delta
 \le1+(2-1/m)(L-1).
$$
The signed types are the [same histograms](PRIVATE_BATCHES.md)
as in the complement comparison. Cauchy proves the theorem.

For $t=s=1$ take $Z(u)=u$ and replace B by a uniform slope in
$\{\pm2,\pm3\}$. A first difference of $\pm1$ is separated by
the slope and every other nonzero difference by Z. Replacing the
orbit factor by $1/4$ for six differences gives $E X^2\le4$,
hence hit probability at least $1/4$. This affine example has rate
$\sqrt7$.

## Construction at the seed rate

For arbitrary fixed row permutations of the $Q^m$ labels, allocate
$H=\lceil(m\log Q+1)/p_t\rceil$ independent sheared codes to distinct
separated headers using $\lceil\log_3 H\rceil$ extra sites from
$\{0,2,4\}$. For each header and desired label the inverse permutation
specifies one static f. The chance some label is absent is at most
$Q^m e^{-(m\log Q+1)}<1$. Keep one word per label. The root rate
tends to $Q^{1/(t+s)}$.

[All sections](ALL_SECTIONS.md) already supplies systematic seeds
at rates approaching capacity. The additional conclusion is a
uniform probability for a structured ensemble at a fixed seed rate
even under arbitrary repetition. The theorem needs a systematic
seed and static permutations. It gives no rate increase by itself.
