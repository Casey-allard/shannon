# Charging only the next transition

[Origin splicing](ORIGIN_SPLICE.md) charged the whole future at each cut.
A distant copy of a single earlier symbol can keep that charge positive for
many frames. We show that the same exact rate ceiling holds when only the
next update is charged. This also sharpens the [bounded-width likelihood
test](OUTPUT_RANK.md) on clean inputs to an exact entropy threshold
for time-dependent hidden Markov models at fixed width, without assuming
a theta-rate sequence.

## The quantity and its rate threshold

Take any law P supported on a separated code of n frames, each of m
physical letters $(s_i,a_i)$, first letter s and remaining tuple a.
Use a fixed dummy $s_{n+1}$. Write $L_i$ for earlier frames. The charge
in nats is
$$
 D=\sum_i I_P(L_i;a_i,s_{i+1}\mid s_i)
   =H(s_1)+\sum_i H(a_i,s_{i+1}\mid s_i)-H(P).
$$
It is exactly the KL divergence to the closest law using only the
current origin and time to generate the next transition. The minimizer
Q takes the true initial and one-transition conditionals by the chain
rule. In particular $H(Q)=H(P)+D$. No distant suffix is in the charge.

**Exact threshold.** Among sequences with $D=o(n)$ the supremal limiting
entropy per frame is $\log B_m$, where
$B_m=\max(A_m,\sqrt{A_{m-1}A_{m+1}})$ as in [the state count](ORIGIN_SPLICE.md).
The two attaining constructions there, with uniform block choices, are
Markov on the displayed origin and have D zero. Even when time and
order are chosen anew in each advice cell at total information cost
$o(n)$, the upper assertion holds with the conditional charges averaged.
Thus at the known heptagon lower rate or higher, the mean next-update
charge is bounded away from zero for triples in every ordering.
The proof below supplies a finite inequality, not a useful numerical
estimate of that constant.

For contrast, draw an origin string uniformly over 0 and 2 with even
parity and keep both other letters constant. This is a separated code.
At every interior origin with nonempty left and right, past and future
share exactly one bit given the origin. Yet for $n\ge3$ the next-update
charge totals only one bit. Vanishing average next-update charge is
strictly weaker than the previous hypothesis.

## A finite bridge estimate

More generally let Q emit frames from alphabet size b by d hidden states,
with arbitrary time-dependent joint emission and next-state kernels.
Write $D=D_{\rm KL}(P\Vert Q)$, assumed finite. Lift P to hidden paths
using Q's posterior. Divergence is unchanged. Take $n=Nk$ for now and
condition on the hidden states Z at the $N+1$ boundaries of k-frame
pieces. Under Q the outputs are independent bridges with laws $q_j$
depending on the endpoints. Under lifted P let their conditional
marginals be $p_j$, which may depend on all of Z.

For each $q_j$ partition its alphabet into confusable cliques, and
let $\beta_j$ be the minimum over such partitions of the sum of the
heaviest probabilities in each cell. Under the product law a separated
set has mass at most $\prod_j\beta_j$, since every product cell holds
at most one member. Therefore
$$
 D\ge \mathbb E_{P_Z}\sum_j-\log\beta_j,\qquad
 D\ge \mathbb E_{P_Z}\sum_j D_{\rm KL}(p_j\Vert q_j).
$$
The first is restriction to the code after conditioning, and the second
drops the conditional total correlation from the product divergence.
These are separate bounds. In particular, for any two distinct
confusable outputs in piece j the smaller probability is at most
$1-\beta_j$ by using that pair and singletons.

Write $R_k$ for the largest output entropy of a separated-support
k-frame bridge of the model class with endpoints fixed. For any
$0<\tau<1$ put
$$
 e=\sqrt{D/(2N)}+kdb\tau+D/(N\tau^k).
$$
Then, with binary entropy h in nats,
$$
 H(P)\le (N+1)\log d+
 N\left[R_k+h(\min(e,1/2))+ek\log b\right].
$$

Indeed, after conditioning on its terminal state, a bridge remains
Markov. Multiply each transition by the probability of reaching the
endpoint from its target divided by that from its source. Remove
transition atoms of probability below $\tau$ in these normalized
kernels. The cost in probability is at most $kdb\tau$ by the union
bound. Each surviving path has probability at least $\tau^k$.
When $1-\beta_j<\tau^k$ the remaining output support must be separated.
Duplicate paths giving the same output do not matter. Conditioning on
survival is again a Markov bridge, by the same recursion with deleted
edges. If nothing survives use a deterministic bridge and charge
variation one. This is covered by the deletion bound in that case.

Exceptional bridges cost at most one in variation and their expected
fraction is at most $D/(N\tau^k)$. Pinsker and the second divergence
bound give the first term of e. Thus the mean variation between
$p_j$ and a separated bridge law is at most e. Couple each pair,
encoding the mismatch event and paying at most $k\log b$ on mismatch.
Concavity gives the entropy error in the display. The remaining cost
is the boundary transcript and conditional subadditivity. For leftover
frames reveal their entire outputs and the extra endpoint at cost
at most $k\log b+\log d$; equivalently treat them as one more bridge
with singleton cells and use only the complete pieces in both bounds.

Take n large at fixed k and $\tau$, then $\tau$ down to zero. For the
displayed-origin model $d=7$, and every separated bridge has at most
$B_m^k$ words by the fixed-endpoint count. Let k grow to finish.
The finite inequality also averages over advice by concavity or by
including the advice among the conditioning variables throughout.

For unrestricted time-varying d-state kernels the exact limiting
threshold is $\sup_k R_k/k$. The upper direction follows as above.
Concatenate independent copies of any fixed bridge for the reverse
direction, renaming the deterministic endpoints between periods.
Count output entropy rather than paths: a hidden word may have many
realizations and the model need not be able to sample distinct words
uniformly. In fact this finite-state entropy statement does not use
the heptagon geometry. The pentagon two-step diagonal pays zero D when
the first letter is the origin and the second twice it. No claim of
a strict gap is made for general graphs or nonlinear pentagon codes.

## Relation to the open problem

This rules out recycling all the dependence at sublinear update cost.
D is excess log loss of a restricted predictor. It is not an additive
penalty on the number of distinguishable messages. For the actual
prefix theta increments $g_i$ of [Hidden guards](HIDDEN_GUARDS.md),
$\sum_i g_i=H(P)$. Consequently
$$
 D+\sum_i g_i=H(s_1)+\sum_i H(a_i,s_{i+1}\mid s_i).
$$
An upper bound on D by a constant times the total theta deficit
would now imply strictness. This identity alone supplies no such bound.
See the [product control](FRESH_PRODUCT.md) before trying one.
