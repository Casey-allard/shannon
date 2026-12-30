# A small set of words can spoil every ordering of shifts

[Additive cuts](ADDITIVE_CUT.md) packs portions of translates into
$V=A+Q$ where Q is the ternary cube. Can choosing better shift laws
or orders always gain a positive power of inverse density? Here is
a counterexample even at rates tending to capacity. It also tests
the premise of B54 by distinguishing thinning **before** shifts
from rejecting collisions during placement.

Take even m, a maximum m-letter code of size $M_m$, and k header
positions. Use the maximum body at header $0^k$. At each header
$$
 0^{j-1}\,(\pm2)\,\{\pm1\}^{k-j},\qquad 1\le j\le k,
$$
put instead the product of $m/2$ copies of the seven-word diagonal
$\{(x,2x):x\in\mathbb F_7\}$. Call these extra words guards.
Headers separate at the first nonzero position of the earlier
branch or a sign disagreement. The diagonal separates by the first
coordinate unless its difference is $\pm1$, when the second separates.
Both types of bodies cover the entire body space with ternary
neighborhoods. For the maximum this follows by maximality, and for
the diagonal from $2\{-1,0,1\}-\{-1,0,1\}=\mathbb F_7$.

Thus the resulting separated A has
$$
 |A|=M_m+(2^{k+1}-2)7^{m/2},\qquad v=(2\cdot5^k-3^k)/7^k.
$$
Indeed the projected neighborhood covers $[-2,2]^k$ by branching
at the first nonzero coordinate, and contains all bodies there.
The other covered headers have one $\pm3$ at j, preceding symbols
ternary and later symbols in $[-2,2]$. This contributes
$2\sum_j3^{j-1}5^{k-j}=5^k-3^k$.

## All shift sequences

Propose any sequence of ternary shifts of A. Keep every word that
fits against earlier retained words. Even this version, which only
charges for retained words, keeps at most
$$
 M_m+7^k7^{m/2}.                                             \tag{1}
$$
The first proposal stays whole. Its neighborhood already blocks the
shifted main body of every subsequent proposal, since two ternary
headers differ inside $[-2,2]^k$. At every step an offered guard
body is kept whole or rejected whole. Indeed every previously kept
body covers the body space, so any header conflict suffices. Induct
over proposals, using separation within each. Each of the $7^k$
possible headers can accept at most one guard body. Charging also
for rejected words as in Priority satisfies the same bound.

Take $k\to\infty$ with $k=o(m)$, for example $k=\lfloor\sqrt m\rfloor$.
Then the rate tends to $\Theta$ in root units, $v\to0$ and (1) is
$(1+o(1))|A|$. The negligible relative gain persists for fixed positive
$k/m$ below $\log(3.2588588840205/\sqrt7)/\log7$, by the established
lower bound. In this latter regime v is exponentially small in total
length and the main body pays the factor $m/(m+k)$ in log rate.

## Changing the premise

Delete all guards **before** proposing shifts and recompute the
neighborhood. Using the $2^k$ sign headers then fits $2^k M_m$
words in the original V. In fact all $3^k$ headers in
$\{-2,0,2\}^k$ with maximum bodies fit in V if the insertion need
not be a ternary translation of the core. These are product rates,
below the target. The example defeats the universal greedy rule
even with adaptive ordering, leaving arbitrary insertions and
preselection open. It is not known to embed as a cut of a maximum
code. [Exact small controls](../checks/additive_cut.py).

A sufficient route to uniform power expansion now allows a different
subcode $A'\subseteq A$ for each cut. All insertions in $N(A')$ fit
beside the original far side. If $|A'|\ge v^\epsilon|A|$ and the
factor h in (2) of Additive cuts for $A'$ is at least $v^\epsilon$,
then $|D(A)|\ge |A|v^{-c+2\epsilon}$ since $v'\le v$.
For $\epsilon<c/2$ this is a power gain. Requiring high additive
structure of the entire body may still lose when a short header
carries all the sparsity. The example suggests pricing fibers
separately before pooling shifted words.
