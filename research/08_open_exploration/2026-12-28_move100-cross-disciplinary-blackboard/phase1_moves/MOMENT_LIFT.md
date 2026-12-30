# The pair profile imposes no additional asymptotic restriction

[Order mixtures](ORDER_MIXTURE.md) treated actual codes.
[Pair square](PAIR_SQUARE.md) ruled out one fourth layer. Here
both lower moments and completion are free. The [question to
Gemini](../G205.md) is equivalent to the unrestricted fixed-size
level-two question, even with **two-sided** constraints on every
pair entry. No rounding to codes is assumed.

## Exact comparison

Fix an integer r at least one. Use Boolean variables indexed by
words on n sites and square-free moments $y_A$ through degree $2r$.
Require

* $y_\varnothing=1$, nonnegative entries, zero on nonseparated sets,
* $\sum_x y_{A\cup\{x\}}=M y_A$ for $|A|<2r$,
* $(y_{A\cup B})_{|A|,|B|\le r}$ positive semidefinite.

M is fixed within a solution and may be required integral.
Let $a_r(n)$ be the maximum M and $c_r=\sup_n a_r(n)^{1/n}$
using the same convention throughout. Products below give
convergence of the roots. $c\le c_r\le T$ by genuine codes and
the theta bound. Divide the singleton Gram block by M for trace one
and sum M. All entries are bounded by one using Cauchy–Schwarz
and Boolean reduction, so the maximum exists.

Average over translations and permutations. The difference law
is $\nu(z)=M^{-2}\sum_x y_{\{x,x+z\}}$, including $\nu(0)=1/M$.
The normalized pair entries are $7^{-n}\nu(z)$. Let D be the minimum
over solutions of the largest of both pointwise ratios between
$\nu$ and the symmetrized law $\bar P$ of [Order mixtures](ORDER_MIXTURE.md).
Skip common zeros. Missing required support costs infinity. Then
$$
 \lim_{n\to\infty}\frac{\log D}{n}=\log(T/c_r).
$$
Zero gives the lower bound. We prove the reverse direction.

## Composition with repeated indices

At each node of a fixed-depth rooted tree use a local system on
the labels of its children. All nodes at level i have mass $K_i$.
For a set A of leaves let $A_v$ be the children entered by paths
to A at node v. Put $y_A=\prod_v y^{(v)}_{A_v}$.
The Gram matrix is a restriction with possible repeated indices
of the tensor product of local Gram matrices because projection
commutes with union. Thus the degree does not increase.
Use one physical block per level. Confusable distinct leaves give
a forbidden pair at their first divergence.

For the size equation sum an added path from the last level upward.
For each fixed prefix summing over the next child replaces the
augmented local factor by $K_i y^{(v)}_{A_v}$, including children
already hit. All other factors stay in place. The mass is $\prod_i K_i$.
This also gives supermultiplicativity. No division by a possibly
zero moment occurs.

## All difference types at once

Start with any solution on d sites at mass $M\ge 3^d$. In $w=d+1$
sites place two independent copies with initial symbols zero and
s, with s uniform on $\{\pm2,\pm3\}$. Translate the second tail
by an independent uniform vector. Variables outside both copies
vanish. Within the union use products of the two systems. PSD
follows by tensoring, and summation gives $K=2M$. Cross pairs
are separated. Average over these choices and a common uniform
translation. The singleton entries are constant. The local
difference law L has
$$
 L(0)=1/K,\qquad L(a)\ge1/(16\cdot7^d)
 \quad\text{if its first symbol separates}.
$$
One orientation suffices by its mass $1/4$ and the probability
$1/4$ of the prescribed s.

Use m levels of these systems and put $R=K^{1/w}\le T$.
For j equal initial blocks followed by nonzero block a,
the probability of a particular difference vector is
$$
 K^{-j} L(a)7^{-(m-j-1)w}.
$$
A shared child uses a repeated index. After divergence the two
paths use independent singleton factors. The zero probability
is $K^{-m}$. Average over coordinate permutations. Conditional
on block types, the first position of a separating block separates
with probability at least $1/w$. A first nonzero block with no
separating symbol costs zero in both laws. For a separating block,
the target at R has the same outer factors and a middle factor
between $7^{-(w-1)}\min_{s=\pm2,\pm3} b_R(s)$ and one by (1)
of Order mixtures. Here $b_R(0)=1/R$ with the remaining mass
rescaled proportionally. These comparisons cost $\exp(O(w+\log w))$
in both directions **once**, not per block. The diagonal agrees.

For arbitrary n take $d=\lfloor\sqrt n\rfloor$ and append any
remaining $t<w$ positions as one last block of mass two by using
two singleton tails in the same construction. The comparison
still costs $\exp(O(w+\log w))$ including the zero case since
$2/R^t$ and its reciprocal are within that factor. Take
$M=a_r(d)$ so $R\to c_r$. Comparing the first-nonzero laws at R
and T term by term gives the upper bound.

Thus excluding the symmetrized target in degree four requires
an exponential bound on all feasible degree-four systems.
Conversely a family without the profile already settles
feasibility with the profile. For the pentagon use its two
separating symbols and lower rate $\sqrt5$ along even inner lengths.
Its exact capacity gives zero limiting price at all levels without
assuming uniqueness. The cyclic difference law is specific to
these controls.
