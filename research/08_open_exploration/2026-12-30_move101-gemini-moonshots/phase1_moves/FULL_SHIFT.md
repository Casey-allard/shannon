# A fixed source and a worst-input formula for capacity

[Pair memory](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PAIR_MEMORY.md)
allowed a tailored source with a cyclic clock. Here the source is
uniform quaternary with **no external clock** and one deterministic
local rule at all sites. Phases of two inputs need not agree.

Let f map bi-infinite quaternary sequences to seven-symbol sequences
by one finite sliding window. On n consecutive sites let $M_n(f)$
be the maximum over x of the number of distinct length n input
strings y on those sites admitting extensions such that f(y) is
confusable with f(x) throughout. Put $J_n(f)$ equal to the number
of ordered length n input pairs admitting such extensions. Both
counts are submultiplicative by restriction. With $L=\Theta(C_7)$,
$$
 \boxed{\inf_f\lim_n M_n(f)^{1/n}=4/L,\qquad
 \inf_f\lim_n J_n(f)^{1/n}=16/L.}
$$
Thus $1/L$ is the infimum of spectral radii of principal restrictions
of $P\otimes P$ to confusable colors where P ranges only over uniform
quaternary de Bruijn chains of width w, colors arbitrary on windows.
Counting admissible paths of n window pairs counts each admissible
interior pair between one and $16^{w-1}$ times (use a window
containing the center). Each transition has weight $1/16$. The
matrix power growth rate gives the second formula divided by 16.
Every such P has $P^w$ exactly uniform.

For the lower bounds choose one fixed extension per input string
and push the uniform law onto outputs. By simplex elimination
the closed collision probability is at least $1/\alpha_n$. Counting
just those extensions gives both lower bounds by averaging.
Moreover $J_n\le4^n M_n$.

## Building a clock inside a local rule

Use the [marker idea from symbolic dynamics](https://www.impan.pl/shop/en/publication/transaction/download/product/90560#page=4).
Here periodic points require explicit accounting.
Take integer $s\ge3$, frame length $r=s^2$, $h=r^2$, $H=h^2$.
Process length $2h$ input patterns with no period below h
in a fixed order. For each pattern mark every occurrence start
at distance at least h from all previously marked starts.
Equal patterns cannot overlap at a distance below h by the period
condition. Each stage needs only a finite neighborhood of the
preceding stage. The final rule has finite radius, marks are
h-separated, and any site without a mark at distance below h
starts a word with period below h.

Call a site active if within H of any mark. Assign it to the nearest
one, breaking ties to the left. Use the mark as phase zero of an
r-periodic grid of frames in both directions. At each active site
use its assigned grid and the entire input frame containing the site,
even if other sites there use different grids. Inactive output is 0.
In a frame output 0 on residues $0,\ldots,s-1$ and 2 on
$s,2s,\ldots,(s-1)s$. Positive differences from multiples to
the initial segment cover $1,\ldots,r-s$, so taking both signs
covers every nonzero residue. On the remaining $b=r-2s+1$
sites output a member of a maximum separated code of length b
by a balanced assignment from the $4^r$ input frames. Each member
has at most $B=\lceil4^r/\alpha_b\rceil$ preimages.

## Worst input, including periodic exceptions

Fix x and enumerate y marks in the n sites enlarged by H on each
side. By the spacing and the binomial sum this costs at most
$\exp(nH_2(1/h)+o(n))$ choices for fixed h, with binary entropy
in nats. Inactive y runs number at most $n/H+O(1)$ since internal
active islands have length at least $2H+1$. Each inactive run
costs at most $4^{2h}$ choices. Indeed its first window determines
all successive windows. If the previous window has period p and
the next period q, both below h, their overlap of length $2h-1$
has both periods. At the new index t the predicted symbols at
$t-p$ and $t-q$ both equal the symbol at $t-p-q$ in the overlap.
Thus continuation is unique even without knowing q.

Partition by changes of assigned mark or activity on either input.
There are $O(n/h+1)$ pieces for fixed h. On each y-active piece
of length at least r, x must be active with the same phase, since
otherwise some guards exhibit 0 against 2. Each complete frame
then has the same payload word by separation. There are at most B
choices for that y frame. Discard fewer than $2r$ sites per piece
to handle boundaries or short pieces. Counting inactive y runs
before these cuts gives
$$
 \lim_n M_n^{1/n}\le
 e^{H_2(1/h)}4^{2h/H+O(r/h)}B^{1/r}.
$$
Since $b/r\to1$ and $\alpha_b^{1/b}\to L<4$, this tends to $4/L$.
The local radius can be enormous. Only its finiteness for each
fixed s is used before taking the limit in s.

## A quantitative check at fixed window

Under uniform iid input let p be the output marginal and use the
unnormalized Fourier transform. Write $u=1/(2\cos(\pi/7))$,
$\lambda_j=1+2u\cos(2\pi j/7)$ and $T=7/\lambda_0$.
The tensor soft kernel with entries 1 on equality and u on edges
is bounded by the hard indicator. For two independent inputs its
expectation is at most $J_n/16^n$. In the nonnegative spectral
sum keep frequencies supported on sites spaced w apart.
Those output sites are independent, so
$$
 \lim_n J_n^{1/n}\ge\frac{16}{T}
 \left(1+\frac{2\lambda_1|\widehat p(1)|^2+
                   2\lambda_2|\widehat p(2)|^2}{\lambda_0}\right)^{1/w}.
$$
The integer counts $4^w p_j$ cannot all agree. By the seventh
cyclotomic polynomial $4^w\widehat p(1)$ is nonzero and its
absolute algebraic norm is at least one. Pairing conjugates and
using $|\widehat p(3)|\le1$ gives
$|\widehat p(1)\widehat p(2)|\ge4^{-3w}$.
Hence the parenthesis exceeds one by at least
$4\sqrt{\lambda_1\lambda_2}\,4^{-3w}/\lambda_0$.
The improvement vanishes with w. The same arithmetic obstruction
occurs for a quaternary source on the pentagon even though its
capacity equals theta. Fixed-window strictness alone is insufficient.

## Exact local resampling criterion

Take X uniform iid quaternary. Permit an independent iid random
seed at each site. Let Y be generated by a translation-equivariant
finite window of X and the seeds, with Y itself uniform iid and
f(Y) confusable to f(X) everywhere almost surely. Require even
that, for fixed seeds, the transformation on X be invertible with
a finite-window inverse. Then
$$
 \boxed{\inf_f\sup_Y h(Y\mid X)=\log(4/L).}
$$
Here h is conditional entropy rate in nats. The upper bound follows
from $M_n$ by conditioning also on the finite input boundary
needed for f(X), which costs only $O_f(1)$.

For the reverse, fix f of width w. First fix a block of m input
letters and the $w-1$ exterior letters on either side. Join two
block fillings when the outputs are confusable on all $m+w-1$
affected sites, including loops. This symmetric graph on $N=4^m$
vertices has independence number at most $\alpha_{m+w-1}$.
For its adjacency K maximize total row entropy of a doubly
stochastic matrix supported on K. An optimizer is positive on
every allowed entry since averaging identity and edge transpositions
gives a feasible matrix positive there, and entropy has infinite
inward derivative at zero. Strict concavity gives symmetry.
Lagrange multipliers for row and column sums then give
$B_{ij}=d_i K_{ij}d_j$ with $d_i>0$ (take geometric means of
the two scaling factors). By simplex elimination
$N=d^\top Kd\ge(\sum d_i)^2/\alpha_{m+w-1}$. Thus average row
entropy satisfies
$$
 -\frac2N\sum_i\log d_i\ge\log(N/\alpha_{m+w-1}).
$$
Implement B as a random permutation. Indeed the support of a
doubly stochastic matrix satisfies Hall's condition by row and
column sums. Subtract a minimum-weight multiple of a supported
permutation and normalize the remainder, repeating until finished.

To make this a finite local rule, assign every site the index of
the minimum iid continuous priority within distance R (ties left).
Use the assigned index as grid origin with stride $m+2w$. Use
a grid cell only when all its sites have the same assigned index.
Such cells are disjoint. In each cell apply the random permutation
to the middle m sites using the unchanged boundary as context and
an independent seed at the cell start. Leave everything else fixed.
Affected output intervals are disjoint. Conditional on priorities
and exterior symbols the interiors are uniform independent and
remain so, even for fixed permutation seeds. The inverse reads
the same context and inverts each permutation.

A site lies in a used cell with probability tending to one as
$R\to\infty$ with m fixed. Indeed a change of assigned index
across neighboring sites has probability $2/(2R+2)$ by the
minimum in the union of their two windows. Union bound over
one stride on each side. By stationarity the density of cell starts
is the covered fraction divided by the stride. Condition on the
entire X and priorities, retaining independent permutation seeds.
Complete cells contribute their average row entropies in expectation
because selection is independent of X. Dropping boundary cells and
taking first the entropy rate, then $R\to\infty$, gives at least
$$
 \frac{m\log4-\log\alpha_{m+w-1}}{m+2w}
$$
for the supremum. Let m grow. This proves the formula, including
the local inverse requirement. No one-sided causality is claimed.

A construction giving for every f a local resampling of rate at
least $\log(4/U)-\epsilon$ for every positive epsilon would prove
$L\le U$. The displayed derivation uses the unknown independence
numbers. To improve theta the resampling guarantee must beat
$\log(4/T)$ uniformly over w without assuming that improvement
as input. Conversely a family with maximal alternative growth
tending to $4/T$ would establish equality. No finite rule attains
that target.
