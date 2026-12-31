# Mixed returns with a retained phase

## A construction at any depth

Use a root joined to seven active states inducing the complement
of the physical cycle. Confusable states are equal or joined.
A table assigns words of length d+1 to sources, d positive.
Distinct occurrences with confusable sources must have separated
words (some coordinate differs by 2 or 3 up to sign modulo 7).
Count occurrences by final digit in a root row P and seven active
rows M. Emit the first d digits and enter that final active state.
In addition each active i may emit i and return to root in one step.

To allow different durations, store pending suffixes of lengths
d down to 2 in separate levels. Join different levels completely,
including to root and active states. Within a level join distinct
suffixes if physically separated. Emit the first digit and drop it.
Confusable starts and confusable emissions of distinct transitions
force distinct joined targets. For two table entries this follows
from separation in the remaining suffix. For two returns it follows
from separation of joined active digits. Transitions landing in
different levels satisfy it automatically. Thus paths from one
start to one end give separated physical words by following the
first divergence. Fixing both endpoints costs at most the square
of the finite state count, independent of path length.

First returns of length d+1+qd have counts $PM^q\mathbf1$. Thus
a rate greater than t follows from
$$
 \rho(M)>t^d\quad\text{or}\quad
 \sum_{q\ge0}PM^q\mathbf1/t^{d+1+qd}>1.
$$
The first test uses active-only paths. In the second a finite
partial sum still exceeds one at a slightly larger t, so concatenating
returns makes the corresponding path series diverge. For
$\rho(M)<t^d$ use $P(I-M/t^d)^{-1}\mathbf1>t^{d+1}$.
A reachable critical component also forces divergence at equality.
For a distribution on tables of the same depth use mean P and M.
Draw one common independent table per time. The expected product
equals the product of means and some schedule achieves at least
the mean count at each length.

## Exact result for one support

Take the [mixed square](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BINOMIAL.md).
The first digit is the retained digit here. Rows are root then 0 to 6.

    03 11 24 32
    40 60
    30 51
    26 52
    16 53
    05 44
    45 65
    56

Allow either axis, independent dihedral relabelings of digits and
sources, and every legal source assignment occupying **all 17**
positions, with repeated positions allowed across sources. Keep
the active returns. Change the table globally at every time if desired.
The largest exponential path growth is the root R in
$(3.16424793,3.16424794)$ of
$$
 R^4-R^3-6R^2-3R+1=0.
$$
It exceeds $\sqrt{10}$ and falls short of the Ocean construction.
No claim covers arbitrary subsets with deleted positions or other supports.

**Normalization.** Join touching positions (both digits confusable).
The four root positions are isolated. Each other position must
have a single active source since a neighbor needs a source
consecutive to every source there, and the cycle has no triangle.
The connected component colors by consecutive active digits.
Normalize 40 and 30 to 0 and 1. [Enumeration](../scripts/scan.py)
branches on every compatible color of a touching unassigned vertex
and verifies the unique coloring displayed. Each isolated position
may use root or at most two consecutive active sources. Complete
singletons to pairs for upper bounds. For a fixed matrix conjugate
by the source relabeling, leaving 28 destination choices and
$8^4$ isolated choices. All 114688 pass the separate integer
upper test. Positive leading Bareiss pivots of $xI-M_{full}$ up
to positive scaling give nonpositive off-diagonals throughout
elimination, hence nonnegative inverse by triangular solves.
Applying the inverse to ones gives a positive strict supersolution.

**Forward domination.** For nonnegative rows $(u,a)$ use the cone
$a_i+a_{i+1}\le u,\ \sum a_i\ge3u$. Its generators are
$(1,1_{024})$ and rotations, and $(2,\mathbf1)$. Indeed each
triple has just one unit adjacent slack. Subtract the corresponding
triples with coefficients equal to the seven slacks. They sum to
$7u-2\sum a_i\le u$. Zero remaining slacks force the residual
active entries to equal half the residual root by oddness.
On this cone root gives at least the mass of any isolated choice.
The all-root choice preserves the cone by testing the generators.
Start with $(2,\mathbf1)$ dominating each unit start and induct
on the dominating trajectory by nonnegativity.

**Backward bound.** For the displayed full matrix the positive column
$$
 v=(1,A,B,B,B,B,A,C),\quad
 A=(R^2-R-3)/(R+2),\ B=(1+R)/(R+2),\ C=(R^2-1)/(R(R+2))
$$
satisfies $M_{full}v=Rv$, proving attainability. For the upper
bound multiply this column backwards by arbitrary all-root tables.
After d steps discard z whenever some dihedral image v' satisfies
$wz\le R^d wv'$ on all eight generators. This comparison survives
every earlier prefix by cone invariance. The orbit of z suffices
since the next backward table absorbs any permutation from this
group in its destination labels. Source permutations permute the
result and fix the return column. Both the test and initial cone
are invariant under this group.

[Exact replay](../checks/switch_exact.py) leaves respectively
7, 105, 859, 977, 1306, 732, 48, 0 unresolved orbits. Thus every
long product admits a terminal comparison of length at most eight.
Restart on the shorter prefix with the new v'. A remaining prefix
of length below eight costs a bounded factor since v is positive.
This proves an $O(R^n)$ bound for every schedule. The checker scales
v by $R(R+2)$, packs four multiplicities in base $2^{32}$ and
reduces polynomials modulo the quartic. No digit exceeds $9\cdot4^8$.
Signed interval evaluation certifies only sufficient comparisons.

Run with Python 3.10 or later from this campaign directory.

    python3 -I -B -W error scripts/scan.py
    python3 -I -B -W error checks/switch_exact.py
