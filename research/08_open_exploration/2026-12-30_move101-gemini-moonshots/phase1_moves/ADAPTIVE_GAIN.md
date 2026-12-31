# An adaptive information bound for local resampling

[Full shift](FULL_SHIFT.md) uses an unknown independence number to
produce local permutations. Here is a quantitative alternative for
each sliding rule. [Payment](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PAYMENT.md)
uses a fixed posterior factor of a pair law. The soft heptagon
matrix has no such nonnegative factor at its endpoint (each column
would live on a clique, forcing trace at least twice the edge sum).
We allow different channels at every transcript with a PSD inequality
and retain the unread posterior. Two static views alone can be
combined into one product observation, so the
[product observation examples](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PRODUCT_OBSERVATIONS.md)
matter here.

Use natural logs. Write $t=\log T$, $u=1/(2\cos(\pi/7))$,
$c=-\log u$, $K_b=[T(I+uA)]^{\otimes b}$, A cycle adjacency.
For a law p on b sites write
$$
 G(p)=bt-\min_Q\{I_Q(X;X')+c\,\mathbb E_Q d(X,X')\},
 \qquad F(p)=bt-\min_Q I_Q(X;X').
$$
Both minima use two copies of p supported on closed confusable
pairs, and d counts changed sites. Use $G=F=0$ on zero sites.

## One budget for successive observations

Let Q optimize G, $l=\mathbb E_Q d$. Then
$$
 F(p)\ge G(p)+cl,\qquad
 H(p)\le bt-G(p)-cl+b\,g(l/b),
 \quad g(x)=h_2(x)+x\log2 .
$$
The second inequality encodes the displacement by a change flag
and direction, then uses concavity. Also $F(p)\ge bt-H(p)$.

For a channel W reading a subset of k sites choose a strictly
positive reference law r on its outcomes and impose
$$
 W\,\mathrm{diag}(1/r)\,W^\top\preceq K_k .
$$
With Y its answer and Z the unread sites,
$$
 G(p)\ge D(p_Y\Vert r)+\mathbb E_Y G(p_{Z|Y}).
 \tag{1}
$$
Thus any finite adaptive tree querying disjoint sets of sites
along each path gets the divergence of its whole transcript from
the reference tree, plus the expected remaining G. Choices including
when to stop can depend on the answers. References are exactly the
responses under uniform inputs, by testing the uniform vector.

For example at a single site choose any center j and answer yes
with probabilities $1,u,0,0$ at cyclic distances $0,1,2,3$.
The reference probability is $1/T$. Indeed $K_1-J$ is PSD,
J all ones, and the channel Gram matrix minus J is the outer
product of column j of $K_1-J$ divided by its diagonal entry.
The inequality follows by Cauchy. The same construction works
at any block length with yes probability $K_k(x,j)/T^k$.

## Proof and extra terms

For positive trial probability a put $Z_a=a^\top K_b a$. Then
$$
 G(p)=\inf_a[2D(p\Vert a)+\log Z_a]\ge0.
$$
Indeed the divergence of Q from the normalized matrix with
entries $a_i K_b(i,j)a_j$ equals
$I_Q+c\mathbb E_Q d-bt+2D(p\Vert a)+\log Z_a$.
At the optimizer the divergence can be made zero on the support
of p by diagonal scaling. To see this, mix the diagonal coupling
with small swaps on every allowed edge to get strict feasibility.
The entropy derivative forces positivity there and multipliers
for the two marginals give the scaling, symmetric by uniqueness.
Approximate zeros off support by positive masses. Finally
$K_b\succeq J$ by Fourier diagonalization, so $Z_a\ge1$.

Let $q_y,t_y$ be response probabilities under p,a respectively,
and $a_y$ the conditional law of unread sites under a. Tensor
the channel inequality with $K_{b-k}$ to get
$$
 Z_a\ge\sum_y (t_y^2/r_y) Z_{a_y}.
$$
Take log using Jensen with weights q. The result is at least
$D(q\Vert r)-2D(q\Vert t)+\sum q_y\log Z_{a_y}$.
Apply the divergence chain rule after mapping to the response
and unread sites. This proves (1). One can retain twice the
conditional divergence lost by discarding the read sites and
the log ratio of the two sides of the last energy comparison.

## A hard first stage

Before any soft tests, let C be an arbitrary transcript which
specifies a set of k read sites, possibly varying with C, and
restricts the input there to a clique for each transcript.
Let $p_C$ describe the unread sites. Couple these according to
their soft optimizer given C, then sample read symbols independently
on the two sides given their respective unread symbols and C.
This gives a hard self-coupling. The mutual information chain
rule yields
$$
 F(p)\ge t\mathbb E k-I(X;C)+I(X;C\mid X')
       +\mathbb E_C [G(p_C)+c l_C].
 \tag{2}
$$
Indeed $I(X;X'\mid C)$ equals the conditional mutual information
of the unread pair. The last G can now pay for adaptive tests
by (1). Even a randomized transcript is allowed. The displayed
cost is for F, since changes on the read sites are free only
for the hard problem.

## Transfer to the fixed source

Let $S(f)$ denote the local resampling supremum in Full shift.
Take m free quaternary inputs with $w-1$ iid exterior symbols on
each side for a width-w rule. Given exterior B let p be the law
of the $n=m+w-1$ affected outputs. Then
$$
 S(f)\ge\log4-t+\limsup_{m\to\infty}\mathbb E_B F(p)/n .
 \tag{3}
$$
Lift the optimal output pair to two uniform input blocks by
sampling independently conditional on their respective outputs.
The mutual information remains $nt-F(p)$. The conditional law
on input blocks is doubly stochastic. Apply the local permutation
construction of Full shift with unchanged boundary B. Its entropy
guarantee is $(m\log4-nt+\mathbb E_B F(p))/(m+2w)$.
This comparison fixes w before taking m large. We do not
condition an unconstrained optimal pair on equal exterior labels.

In particular if $S(f)$ approaches $\log4-t$ along any sequence
of rules, their output entropy rates approach t. Indeed the
lower estimate on entropy follows from $F\ge nt-H$ and the upper
one from the displacement bound with Jensen and $l\le F/c$.
Revealing B costs at most $2(w-1)\log4$ per block.
The expected per-site divergence in (1) must vanish even if
the tree is selected using B.

## Why the hard stage matters

There exist actual sliding rules for which the output entropy
rate tends to t and, in the same order of limits,
$$
 \lim_{r\to\infty}\limsup_{m\to\infty}
 \mathbb E_B [G(p)+cl]/n=0,\qquad
 \liminf_{r\to\infty}\liminf_{m\to\infty}
 \mathbb E_B F(p)/n\ge \log(3T/7)>0 .
$$
Thus even the complete adaptive soft bound with the optimizer's
displacement can miss an extensive resampling gain. Unlike the
fixed support examples in [Rare spectrum](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RARE_SPECTRUM.md),
this separation uses the prescribed iid source and allows
arbitrary adaptive observations from (1).

### A payload with two scales

For large b take a random linear space V in seven-ary b-space
of dimension $\lfloor(bt-b^{4/5})/\log7\rfloor$.
For some choice, writing $D=\{0,\pm1\}^b$,
$$
 \sum_{v\in V\cap D,\ v\ne0}u^{|v|}
 \le e^{-b^{4/5}/2},\qquad
 \log |V\cap D|\ge b\log(3T/7)-o(b).
$$
Here $|v|$ is Hamming weight. A nonzero vector is included with
probability $(|V|-1)/(7^b-1)$. The first estimate follows by
Markov since $1+2u=7/T$. For the second, group nonzero hard
vectors in pairs on lines. Distinct lines have nonpositive
inclusion covariance since given one, the probability for a
second is $(|V|-7)/(7^b-7)$. The expected count grows exponentially,
so Chebyshev gives both estimates simultaneously.

### Local implementation

For $r=s^2$ use the guards from Full shift. Write
$a=\lceil5\log_4 r\rceil$, $R=4^{2a}$. Mark every start of
$a$ zeros. From each mark i lay consecutive complete r-frames
inside $[i+2a,\min(i+R,j-2a))$ for next mark j. The rule
looks only a bounded distance in either direction. Outside
frames write 0. In a frame use $b=r-2s+1$ nonguard output
positions for a V-word. Map the first b raw inputs in that
frame to V by balanced counts, leaving at least a raw symbols
unused at the end for large s. The uniform input on those b
symbols produces total variation at most $|V|/4^b$ from uniform
on V.

The expected inactive fraction is
$O((r+a)4^{-a})+O(\exp(-\lfloor R/(2a)\rfloor 4^{-a}))$.
Indeed unless within $r+2a$ of a mark, a mark in the previous
$R/2$ positions suffices. Test disjoint a-words for absence.
The density of starts and ends of active runs is at most
$2\cdot4^{-a}$.

Expose all mark indicators needed for the n outputs (include a
fixed buffer depending on r), along with B. Keep frames wholly
inside the free interior, discarding a fixed boundary strip
large enough that all mark tests touching their inputs are
included. Expose all raw letters outside the kept b-symbol
inputs. Given these data the kept inputs are independent since
each mark test meets at most one kept input. The sum of their
expected divergences from uniform is at most the entropy of
the mark indicators, bounded by $(m+O_r(1))h_2(4^{-a})$.
Indeed use the entropy chain rule on all free letters given B,
bounding the entropy of the exposed letters by their expected
number times $\log4$. The kept sets are determined by the mask
before exposing the letters.

Pinsker and Cauchy therefore give total expected variation
from uniform V over the kept output frames, divided by $m/r$,
at most
$$
 |V|/4^b+\sqrt{r h_2(4^{-a})/2}+o_m(1).
$$
For each frame of conditional law q, on pairs differing by
an element of $V\cap D$ assign mass
$\min(q_x,q_y)/|V\cap D|$ and fill remaining mass diagonally.
This symmetric coupling has both marginals q. It differs
from the uniform hard pair by at most twice the variation in
total variation, since the initial mass retained is at least
one minus twice the variation by the triangle inequality.
Its conditional entropy is at least $\log|V\cap D|-O(1+b\,\mathrm{TV})$
by revealing a mismatch flag in a maximal coupling of the two
joint laws and bounding lost entropy by log alphabet size.
Likewise its marginal entropy is $\log|V|-O(1+b\,\mathrm{TV})$.

Use these couplings independently given the common exposed data.
Other outputs coincide. Conditioning on the data only lowers
conditional entropy. Thus the hard coupling earns at least
$n(\log(3T/7)-o(1))$ conditional entropy on average. Also
$\mathbb E H(p)/n\to t$ by the marginal estimate and the upper
bound from sending the mark mask and one index in V per frame,
with fixed-size boundary information. This proves the F claim.

### Checking every soft optimizer

Lift both endpoints to mark masks by their posterior laws.
Given the masks, every common active interval of length at
least r must have aligned phases by the guards. Up to a strip
of length $2r$ per interval, both use matching complete frames.
The expected fraction outside these frames is
$\epsilon_r+o_m(1)$ with $\epsilon_r=O(r4^{-a})$, by the inactive
and run estimates (the exponential tail is smaller). Both endpoints
have the original mark statistics after averaging over B.

For each matching frame condition also on the first endpoint.
With conditional change probability z, its contribution to an
upper bound on $H(X'|X)-c\mathbb E d$ is at most
$\log2-z b^{4/5}/2$. Indeed reveal the change flag, then on
change use the entropy inequality against weights $u^{|v|}$
on the nonzero allowed increments. The other sites cost at
most $\log7$ each. The two masks cost at most
$2(n+O_r(1))h_2(4^{-a})$. By comparison to the diagonal,
the soft optimizer has nonnegative conditional entropy minus
distance cost. Hence the expected number of changed aligned
frames divided by $n/r$ is at most
$$
 \frac{2r}{b^{4/5}}\left(
 2h_2(4^{-a})+\frac{\log2}{r}+\epsilon_r\log7+o_m(1)
 \right)=o(1)
$$
in the stated limits. This implies $\mathbb E l/n\to0$.
Dropping the negative term shows the optimized surplus per site
also vanishes. Together with the output entropy estimate this
proves the G claim.

A universal converse must earn extra information beyond this
soft budget. The explicit hard coupling exploits many allowed
increments with tiny total soft weight. The unresolved question
is how to find comparable marginal-preserving moves without the
linear payload structure, or build a source where no such moves
exist at positive rate and $h(f(X))\to t$.

## A test using only far pairs

The exact transfer for the target does not need equality in (3)
for individual f. In fact $F(p)\ge nt-\log\alpha_n$ by the same
scaling dual with $K_n$ replaced by $T^n$ times the hard indicator,
using simplex elimination instead of PSD. Hence even one family of
block laws with $F(p)=o(n)$ would give $L=T$. Conversely uniform
laws on near-theta codes have this property if equality holds.

For explicit quantifiers, let $B_\delta(p)$ be the maximum mass
of a symmetric nonnegative matrix supported on closed confusable
pairs at distance at least $\delta n$, with row sums at most p
and entries at most $e^{-\delta n}\min(p_x,p_y)$. If
$J=F(p)+H(p)-nt$ is the largest conditional entropy of a hard
self-coupling, put $a(p)=\mathbb E|-\log p_X-H(p)|/n$.
For fixed $0<\delta<1/2$,
$$
 \delta B_\delta(p)\le J/n\le
 g(\delta)+B_\delta(p)(\log3-g(\delta))+a(p)+(\log3)/n.
$$
Fill unused mass diagonally for the lower bound. For the upper
bound use the symmetric optimizing coupling. Near pairs have
at most $\exp(n g(\delta))$ choices per row by the binomial bound.
For a far entry violating the cap its forward surprisal
$\log(p_x/Q_{xy})$ is at most
$\delta n+(\log p_x-\log p_y)_+$. Symmetry of this class
bounds the positive part in expectation by half the absolute
difference averaged over the whole coupling, at most $na(p)$.
Use $\delta\le g(\delta)$. The remaining far entries
form a feasible partial matrix, with at most $3^n$ choices
per row. Conditioning on the three classes costs at most
$\log3$. Within the violating class the conditional surprisal
can only decrease on normalization. This proves the estimate.

For the conditional sliding laws above, $\mathbb E_B a(p)\to0$
for fixed f. Split the n outputs into consecutive blocks of
length k separated by $w-1$ omitted sites and drop boundary
blocks. Retained blocks have independent common laws unaffected
by B. For fixed k the normalized absolute deviation of their
joint surprisal tends to zero by the variance bound. The
remaining nonnegative conditional surprisal and its mean cost
at most twice the omitted fraction times $\log7$ in expectation.
Let k grow.

Consequently strictness is equivalent to a positive uniform
lower bound on the expected $B_\delta$ for some fixed $\delta>0$
on sliding rules sufficiently close to output entropy rate t
(in the liminf over m for each rule). Strictness gives this by
the upper estimate for J, taking the entropy tolerance and
$\delta$ small relative to $t-\log L$. Conversely equality
would give rules with $S(f)\to\log4-t$, hence entropy approaching
t and vanishing limiting expected $J/n$ by (3), contradicting
the lower estimate. The frame example shows why detecting the
far mass cannot rely only on soft optimizer displacement.
