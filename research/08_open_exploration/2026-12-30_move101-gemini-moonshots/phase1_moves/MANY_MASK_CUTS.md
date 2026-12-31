# Recovering many cuts from one mask

Use [the finite energy](FOURIER_THRESHOLD.md#a-finite-target-with-no-consistency-requirement)
$E=p^\top K_z^{\otimes n}p$, $K_z=(1-z)J+zTP$, J all ones,
$P=I+uA$, $D=1-z+zT$, $b=1-z+zTu$.
Here $0<z<1$ and $1<Tu<T$. A single projection gives a maximum
over cuts. We can charge their **sum** by using the observed mask
to identify the cut, even with different orders for different words.

## A sum for any input

Before drawing the mask, give each word x a permutation with
first t sites $I_t(x)$. Write
$$
 c_t=\sum_{x,y}p_xp_y\,1\{I_t(x)=I_t(y)=I,\ x_I\sim y_I\}
 \prod_{i\in I} K_z(x_i,y_i),
$$
where I denotes the common set when it exists, and $\sim$ allows
equality or adjacency at every site. Define
$$
 v=zTu/b,\qquad \rho=\sqrt{zv}+\sqrt{(1-z)(1-v)},\qquad
 L=\lceil\log(9)/(-\log\rho)\rceil .
$$
Then for every probability p
$$
 \sum_{t=0}^n c_t\le 2L E .
$$

Draw S by independent inclusion with probability z. Use TP
on S and J elsewhere, a product matrix H with mean
$K_z^{\otimes n}$. For one residue class modulo L with available
cuts, each x chooses the cut maximizing the product of
$\ell(1)=v/z$ and $\ell(0)=(1-v)/(1-z)$ on its prefix, evaluated
at the inclusion bits. Break ties deterministically. Group words
by winning cut and unordered prefix set. Drop cross-group pairs
by entrywise nonnegativity. Within each group replace every
suffix factor by J. This decreases the quadratic form because
$TP\succeq J$ by the constant mode and positivity, and all factors
are PSD. This comparison is on the group as a whole. Now discard
nonconfusable prefixes by entrywise nonnegativity.

For a pair in the formula at t, tilting by its retained prefix
product in H gives normalizer $\prod_{i\in I}K_z(x_i,y_i)$.
In this law the bits are independent with probabilities
$zT/D$ or v on I, and z outside. Against a later cut at distance
k, the probability of tying or beating t is at most $\rho^k$
by Markov applied to the square root of the likelihood ratio
on the added sites. Against an earlier cut use the inverse
square root on deleted sites. Its expectation per bit is at
most $\rho$ since $zT/D\ge v$ and the inverse decreases.
Apply both estimates to both orders. Failure has probability
at most $4\rho^L/(1-\rho^L)\le1/2$. Thus averaging recovers
at least half the sum in this residue. Sum over residues.

As z increases to one,
$1-\rho\sim(1-z)(1-1/\sqrt{Tu})^2/2$ by the squared distance
of the two square-root probability vectors. The order of L is
necessary for general inputs. Uniform product input has E equal
to one and common-order $c_t=((D+2b)/7)^t=(1-4(1-z)/7)^t$.
This example has no separation guarantee.

The argument even allows some separating sites. Require in
each backwards segment from t to a competing earlier cut in the same residue, in
both orders, a fraction at most $\gamma$ of such sites, where
$(1-\gamma)v>z$. Keep their factors $1-z$ in the averaged
product. Use the score $|S\cap I_t|-ht$ for
$z<h<(1-\gamma)v$. Separating sites tilt to zero. Hoeffding
now bounds each error by $\exp(-2k\min(h-z,(1-\gamma)v-h)^2)$,
so choose L by substituting this one-site exponential for
$\rho$. The condition is imposed before seeing S.

## What divergence costs

With a common order and at most $M_t$ prefixes, equal prefixes
alone give $c_t\ge D^t/M_t$. Thus every depth m tree repeating
a separated d-letter base of rate $R=D$ with injective children
has $E\ge(m+1)/(2L)$ for **every** law. Uniform leaves have
diagonal one. Independent translations give expected $O_d(m+1)$
at fixed base by the finite energy estimate. The linear minimum
over such trees leaves unrestricted finite minima undecided.
For $R>D$ the block-boundary count terms instead form a bounded
geometric sum for the full tree.

Even without a prefix hypothesis, with $a=D^n\sum_x p_x^2$,
$$
 E-a\ge 1-\sqrt a\left(\frac{1-z+z\sqrt T}{\sqrt D}\right)^n .
$$
Indeed $p^\top H p$ dominates both one and its diagonal
$T^{|S|}\sum_xp_x^2$. Average their maximum using
$\min(1,w)\le\sqrt w$. Strict concavity makes the ratio less
than one. This forces a constant contribution from distinct
words when a stays bounded. Strictness via the finite minimum
needs divergence at a fixed z, even for arbitrarily large
constant budgets.

## Why connected components do not give a reverse estimate

Move 99 used components of assignments to control balance.
For a separated input the graph at cut t joins words with confusable prefixes
in a common order. Its components refine as t grows. Give each
component an independent uniform translation on the next letter,
fresh at every step. Every pair keeps its differences through
its first separating letter, so the output remains separated.
For a distinct pair let j be its first cut in different components.
The expected energy is the diagonal plus the weighted sum over
distinct ordered pairs of their K-products through j, since all
later factors average to one. If each component is a clique at
every cut, j is exactly the first separating letter. Thus the
mean is at most $a+(1-z)\sum_{t<n} c_t$.

In general the loss can be exponential even with rate slack.
Fix any z for which a separated d-letter base of rate $R>D$
exists. Take k independent letters X with common law
$w=(1-\epsilon)U+\epsilon\delta_0$, U uniform, and use the order
$$
 (X,\ C^m,\ 2X)
$$
where the middle consists of m independent uniform base words,
independent of X. The endpoints separate different X since a
nonzero confusable difference doubles to a separator. Put
$$
 g=\sum_{i\sim j}w_iw_j K_z(i,j),\quad
 e=w^\top K_z w=1+\epsilon^2(D-1),\quad
 h=D^2\sum_i w_i^2,\quad l=(D/R)^d .
$$
Take positive $\epsilon$ small enough that $g<1$ by continuity
from uniform. Through the first k sites $c_t=g^t$. After j
complete middle blocks and fewer than d further middle sites
the charge is at most $g^k l^j D^d$. After i final sites it is
$l^m g^{k-i} h^i$. Choose $m=\lceil Ak\rceil$ with
$l^A\max(1,h)<1$. Thus the entire sum is bounded and even
the diagonal vanishes exponentially. Yet the initial prefix
graph stays connected through k, since the full seven-letter
cube is present. Every allowed component translation preserves
the prefix energy $e^k$, a lower bound on full energy by PSD.
This holds at every smaller positive masking parameter too.
The example concerns a supplied order and law. It does not
obstruct changing either, or finding a better code.

There is also an all-orders obstruction at $1<D<\sqrt7$.
Omit the middle and choose the positive bias still smaller.
For every fixed one-pair word $(x,2x)$ each nonempty subset of
its two letters has conditional confusable K-sum against an
independent word at most some $q<1$. At zero bias the singleton
sums are $(D+2b)/7$ and the full sum is $D^2/7$, so continuity
over finitely many choices suffices. Now allow any word-dependent
orders. Conditional on the first word drop the requirement that
the second uses the same set. At least $\lceil t/2\rceil$ pairs
are touched, giving $c_t\le q^{\lceil t/2\rceil}$ by independence.
Energy still exceeds or equals $e^k$ by projecting onto X.
This second argument does not reach the near-theta regime.

## A counterexample for all orders throughout strict slack

In fact whenever $D<\Theta$, one regular tree has uniformly
bounded sums over **all** word-dependent orders at all block
boundaries, but exponentially growing full energy. The order
restriction in the first counterexample can therefore be removed
for comparison of the two functionals on the same law.

Take a power of a base beating D and append one constant zero
letter per enlarged block, retaining rate $R>D$. Call the new
length d. Use independent translations at each parent with all
coordinates uniform except the appended coordinate, shifted by
law w above independently. Separation is unchanged. Put
$F(x,y)=1\{x\sim y\}K_z(x,y)$. Every row has uniform mean
$1-4(1-z)/7<1$. Choose $q<1$ sufficiently close to one that
$D/q<R$ and every row mean is below q, then take the bias
small and positive so the same holds against w.

Use the [level Bernstein estimate](WIDTH.md#upper-bound-by-translations)
for the eight possible site tests 1 and $F(x,\cdot)/q$.
The conditional mean is now at most the previous average,
since for each individual child its translated letters are
independent with the specified laws. There are at most $8^{jd}$ patterns through level j. Bernstein
still applies since the variance is bounded by the maximum
parent contribution times the conditional mean. The maximum factor is
$D/q$. Thus almost surely a finite C works at all completed
lengths for every pattern of tests. In particular for every
word x and subset I,
$$
 \mathbb E_Y\prod_{i\in I} F(x_i,Y_i)\le C q^{|I|}
$$
under an independent uniform path Y in the realized tree.
Condition on the first word x in the cut formula and drop
the requirement that Y select the same set. The remaining
test on Y is fixed given x, even when the orders were designed
using the entire tree. Hence $c_t\le Cq^t$. This argument
would fail if one could select the test by inspecting Y itself.

For the reverse behavior of the full energy project to the m
appended letters. Their marginal laws at successive levels
converge almost surely to w by concentration of the independent
parent shifts (the variance of each frequency is at most
$R^{-d(j-1)}$ at level j). Test the projected law against
$v^{\otimes m}$ where $v=(1-h)U+h\delta_0$. Cauchy–Schwarz
in the PSD kernel and Jensen on the cross term give
$$
 \liminf_m m^{-1}\log E\ \ge 2\mathbb E_{i\sim w}\log(1+h(K_z(i,0)-1))
 -\log(1+h^2(D-1)).
$$
Indeed the log of the cross term dominates the sum of the
marginal log expectations, with no independence assumption on
the path. The right side vanishes at zero with derivative
$2\epsilon(D-1)>0$. This proves the exponential gap. It does
not compare minima over redesigned codes, and does not assume
that any base beating the current lower bound exists.
