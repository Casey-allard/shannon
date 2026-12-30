# Exactly how much can the current origin carry?

[Hidden guards](HIDDEN_GUARDS.md) requires testing code-dependent orders.
[G202](../G202.md#review) suggested reading the [delayed origin](../G201.md#gemini-return-and-delayed-construction)
in reverse. Allow feedback from the current origin into the next one.
[Switch](SWITCH.md) gives qualitative strictness at bounded width.
Here we determine exact growth with the displayed origin as state,
then extend the ceiling to approximate splicing without a width assumption.

Let $A_j=\alpha(C_7^{\boxtimes j})$. Each length $m\ge2$ frame emits
$(s,a)$ with origin $s\in\mathbb Z_7$ and $m-1$ other physical symbols.
A transition goes from s to t. Relative addresses are equivalently $a-s$.
Take a trimmed layered graph with one vertex per available origin per
layer, arbitrary initial choices and fixed terminal. All accepting paths
must emit distinct, pairwise separated words. Tables can change at
every step.

**The supremal asymptotic growth per frame is**
$$
 B_m=\max\{A_m,\sqrt{A_{m-1}A_{m+1}}\}.
$$
Thus the per-site root for triples is at most $1140^{1/6}<3.233$,
below the established lower bound, using [certified finite powers](../../../../RESULTS.md)
$A_2=10,A_3=33,108\le A_4\le114$. Which term wins at $m=3$ remains
undetermined here. For pairs the exact frame growth is 10.
The same proof works on the pentagon with its own powers and gives
the full root $\sqrt5$ at both frame sizes.

## Two norms and a moving boundary

Before frame i join physically adjacent origins in $R_i\subseteq C_7$
if they can be reached by confusable earlier prefixes, including empty
prefixes. Pad missing states by isolates. For distinct transitions from
equal or joined sources and with confusable a labels, targets must be
distinct (append a common completion otherwise), and if physically
adjacent they must be joined in $R_{i+1}$. This uses free concatenation
at each state.

Let M count transitions by source and target. On nonnegative vectors use
the sum norm at a full cycle and otherwise the maximum sum on a clique
of R, including singletons. Proper subgraphs of the cycle are bipartite.
Every vector in their nonnegative unit ball is a mixture of independent
set indicators: take a uniform threshold in [0,1], include left vertices
above the threshold and right vertices above one minus the threshold.
At a full cycle use zero and singletons.

For the backward map $x\mapsto Mx$ the bounds are

| Source | Target | Factor |
|---|---|---|
| proper | proper | $A_m$ |
| proper | full | $A_{m-1}$ |
| full | proper | $A_{m+1}$ |
| full | full | $A_m$ |

Take a source clique or all sources respectively, and an independent
target set or singleton. In the proper/proper case the selected
transitions form a code in $(a,t)$ by the preceding rule. Proper/full
drops t since it is fixed. Full/proper keeps $(s,a,t)$ since confusable
sources coincide or are joined. Full/full drops t again.

Changes of type alternate, so each pair costs at most $B_m^2$.
With fixed initial and terminal states both graphs are proper, giving
at most $B_m^k$ paths in k frames. With arbitrary start split by the
initial state for a bound $7B_m^k$.

For attainment repeat an optimal m-code, allowing every next active
origin and fixing the final target. Or in each two frames take $(s,a,t)$
from an optimal $(m+1)$-code and the remaining letters of the second
frame from an optimal $(m-1)$-code. Out of t permit every second code
choice and every next starting origin, with final target fixed.
Separation holds on the two disjoint coordinate sets.

## Approximate closure for arbitrary codes

For any law P on a separated code of n frames let $L_i$ be the earlier
frames, $s_i$ the origin and $F_i$ everything after this one letter. Put
$$
 d_i=\operatorname{TV}(P_{L_i,s_i,F_i},P_{L_i,s_i}P_{F_i\mid s_i}).
$$
Use a dummy terminal with $d_{n+1}=0$. If $\sum d_i=o(n)$ then
$H(P)\le n\log B_m+o(n)$. This includes $\sum I(L_i;F_i\mid s_i)=o(n)$
by Pinsker and Cauchy.

For the uniform law there is a combinatorial sufficient condition.
Draw the origin by its marginal, then two independent words given that
symbol. Swap their futures. Given the origin the pair is uniform on a
Cartesian square. The swap is an involution, so variation from its
image equals the chance that at least one resulting word is absent.
Projecting onto one word shows $d_i$ is at most twice the one-word
failure probability. This step needs uniformity.

**Proof.** Partition into windows of fixed k frames, leaving fewer than
k final frames. For a window $l,\ldots,r$ let W be its emissions and put
$$
 Q=P(L_l,s_l)\prod_{i=l}^r P(a_i,s_{i+1}\mid s_i)P(F_{r+1}\mid s_{r+1}).
$$
Q preserves each transition marginal there. Replace true conditionals
from right to left. Each change with true preceding law costs at most
the projection of the corresponding conditional independence error
before applying later kernels. Thus
$\operatorname{TV}(P,Q)\le\sum_{i=l}^{r+1}d_i$.

By the chain rule $H_P(W\mid L_l)\le H_Q(W\mid L_l)$: expand the
first origin, each pair $(a_i,s_{i+1})$ through $r-1$ and finally $a_r$,
dropping conditioning down to the current state under P after the first
origin. Under Q the future beyond W depends on W only through the
next origin. Thus the latter entropy costs at most $\log7$ plus mean
Q entropy of W given both exteriors.

Each Q bridge given these exteriors has an initial law and transitions
depending only on time and current origin, by reweighting with the
probability of reaching the fixed endpoint. Write e for its mass outside
the original code with those exteriors. Its Q mean is at most the
displayed variation bound. Delete initial and conditional transition
atoms below $\tau>0$, costing at most $(7+k7^m)\tau$ probability by a
union bound. If $e<\tau^{k+1}$ every surviving path lies in the code
since it has mass at least $\tau^{k+1}$. All states except the fixed
terminal are displayed. Hence the surviving paths are distinct and
separated, giving at most $7B_m^k$ possibilities. Splitting entropy by
survival bounds the window cost by
$$
 k\log B_m+\log(2\cdot7^2)+km\log7\left[(7+k7^m)\tau+
 \tau^{-k-1}\sum_{i=l}^{r+1}d_i\right].
$$
Exceptional bridges were charged the entire alphabet by Markov's
inequality. Sum, divide by n, let n grow at fixed k and $\tau$, then
send $\tau$ to zero and k to infinity.

Thus every sequence at the known lower rate or better has positive
liminf average swap failure and conditional information in every ordering
into triples. The information conclusion survives advice costing $o(n)$
nats, even with order depending on advice: average the finite bound over
advice cells. No useful numerical size of the forced information is claimed.

## Controls and limit

In the hidden-guard singleton example read guards first. Further triples
are deterministic in each prefix component. The aggregated physical
matrix is diagonal since distinct parents are already separated.
In the three-tag example of G201 read frames backwards. Within each
confusable prefix component the outgoing tag is fixed by its appearance
as the next origin. There are at most three incoming origins times ten
addresses for the current triple. Splitting the physical matrix by
component gives PSD summands on at most 30 labels with zero confusable
correlations. Both controls therefore meet the
[signed criterion](HIDDEN_GUARDS.md#carrying-the-signed-test-through-the-prefix-comparison)
on bulk steps. For growing blocks L the alphabet is no longer bounded
by 50 and the state may itself be an L-word.

This is an unavoidable cost of forgetting the past at the current
rotation. Information can be reused across many cuts, so summing it
does not bound additional channel uses. No unrestricted rate changes.
