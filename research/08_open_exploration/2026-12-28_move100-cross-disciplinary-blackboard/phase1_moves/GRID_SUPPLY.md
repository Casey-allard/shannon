# Arbitrary removal can pass on almost all axes at capacity

[Previous removal test](SUPPLY.md) · [G225](../G225.md) · [Integer controls](../checks/grid_supply.py)

The previous example depended on a rare set of suppliers. Here the
supply is distributed by a permutation of equally sized sets of
words. [Stage 26](../../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE3_COMMUTING_TRANSPORTS.md)
asked for commuting matchings on all translations. We need a
weighted transition for each tested translation separately. The
new point is that even after arbitrary fractional removal, a
violation need not occur on typical axes at high rate.

## Statement

For any fixed nonempty separated code F on m letters and $n=mr$
with r tending to infinity, construct separated codes on $N=n+o(n)$
letters of size $|F|^r\exp(o(n))$. Write $b=\lfloor n^{1/7}\rfloor$.
For all $0.56\le s\le0.57$ the uniform code law passes the
[quadratic removal inequality](SUPPLY.md#how-exact-globality-detects-this-failure-on-the-main-axes)
for every fractional deletion and simultaneously every translation
changing between 1 and b main letters arbitrarily and up to b
auxiliary letters by ±1. The zero translation also passes.
First choosing F close to capacity and then taking r sufficiently
large yields a sequence approaching capacity with zero mismatch.
The exponent is a convenient sufficient choice. The construction
works for $1\le b$ with $b^3\log n=o(\sqrt n)$.

## The weighted matching criterion

Let M be code size, $W=(I+sA)^{\otimes N}$ and $R_{xy}=W(x+d,y)$
on the code. If $R\ge P$ entrywise for a doubly stochastic P,
then for $0\le a=Mv\le1$ the post-removal deficits satisfy
$$
 (1-R(1-a))_+\le Pa,\qquad
 M^{-1}\|(1-R(1-a))_+\|_2^2\le M^{-1}\|a\|_2^2=v^TWv/E.
$$
This is Jensen and separation, with $E=1/M$. At zero displacement
take the identity. The pentagon diagonal at its PSD threshold has
the same criterion for a unit shift by combining the identity of
weight s and the shifted matching of weight $s^2=1-s$. For a
general graph this criterion only needs nonnegative entries and
identity on the code. It assumes no correctness of a cycle model
for a different graph.

## A grid that changes one cell by two

Use arithmetic modulo seven. For a group of positions make a square
of side k, rounding the square root of its size up. Fill unused
cells with padding. A state consists of two independent vectors
$u,v\in\mathbb Z_7^k$. Add $u_i+v_j$ to cell (i,j). For the padding
write that sum as a separate auxiliary coordinate. Also write

* the vectors u and v themselves,
* $8k$ linear checks per vector with coefficients in $\{0,±1\}$,
* $g=3(\sum u+\sum v)$ and $\sum u-\sum v$.

The checks can detect every difference with entries in $\{0,±1\}$
having at least two nonzero entries, meaning some check changes by
more than one cyclic step. Condition a random ternary row on all
but two nonzero positions. The remaining two have sum multiplicities
1,2,3,2,1 so at most 7 of 9 outcomes are confusable. Use
$7^k(7/9)^{8k}<1$ and fix good checks.

Consequently if every auxiliary coordinate listed so far is
confusable, either the state is unchanged or the difference is
$(σe_i,σe_j)$ for a sign σ and a real cell (i,j). Indeed a lone
change is detected by g and opposite signs by the other sum.
A padded intersection is detected by its sum. A real intersection
changes by $2σ$, the rest of its row and column by σ, and g by
$-σ$. Conversely such a move is confusable on all these checks.

## Several simultaneous shifts

Choose $H=\lceil16 b\log_2(n+1)\rceil$ partitions into at most
$b^2$ groups such that every set of up to b sites lies in distinct
groups in more than $2b$ partitions. Random independent colors
succeed on a fixed b-set with probability at least one half by
the pair union bound. The probability any b-set has at most $2b$
successes is at most $n^b H^{2b}2^{-(H-2b)}=o(1)$ by choosing
$2b$ exceptional partitions. Smaller sets extend to b-sets.

Use a separate grid in every nonempty group of every partition,
adding the offsets over partitions on the same n main positions.
Let $K=\lceil\sqrt n\rceil$. There are $L\le Hb^2=o(K)$ grids.
For every pair of grids in different partitions write both the
sum and the difference of their g values as auxiliary symbols.
Confusable auxiliary differences now permit changed grids only in
one partition since two active g changes are each ±1. Thus at
most $2b^2K=o(r)$ main positions are affected.

Take outer centers in $F^r$ at block distance greater than $2b^2K$
by greedy deletion as in [Supply](SUPPLY.md). This loses only
$\exp(o(r))$ in size for fixed F. Use all centers and all states.
Different centers have a differing untouched block whenever the
checks are confusable. For equal centers, a changed grid has a
separating real intersection, unaffected by the other active grids
in that partition.

## Paying for the changes

Use the [two type classes](SUPPLY.md#two-tails-with-many-contacts)
A,B of length 1760 with the same size and a regular bipartite
relation of degree J, all paired symbols differing by one,
$J(14/25)^{1760}>9$. Encode each grid's g in three binary digits.
For each bit append $t=12K$ independent copies of A for zero
or B for one, allowing all words. Each center and state has the
same number of extensions. Equal centers and states with distinct
tails are separated by the fixed-type alphabet. All auxiliary
lengths together are $O(LK+L^2)=o(n)$, including the tails.
The state and tail choices likewise contribute only $o(n)$ log size.

Fix a translation as in the statement. Each affected auxiliary
letter belongs to at most two partitions. Pick an injective
partition avoiding all these partitions. In each targeted cell
move its row and column with the sign of the displacement's
representative in $\{-3,\ldots,3\}$. This is a permutation of
states, independent of the center. A displacement of magnitude
1, 2 or 3 leaves a residual of magnitude at most one. The rest
of each moved row and column also differs by at most one. All
perturbed auxiliary positions are outside the changed grids and
their pair checks.

Between the source and target extensions take identical tails
for unchanged bits and the uniform regular relation on every
copy of a changed bit. The resulting transition P is doubly
stochastic: the underlying map permutes the equally sized groups
and each rectangular array of transitions between matched groups
has row and column sums one.

For j active grids, the number of non-tail differences plus any
perturbed unchanged tail letters is at most
$j(20K+3+2L)+b\le26Kj$ eventually. Per active grid count at
most $2K$ main letters, $16K$ checks, $2K$ padding symbols,
two copied entries, g, and $2L$ pair checks. At least j bits
change. If q bits change, every positive entry of P is $J^{-tq}$.
At such an entry
$$
 R_{xy}/P_{xy}\ge (14/25)^{26Kj}
 (J(14/25)^{1760})^{tq}
 > ((14/25)^{26}9^{12})^{Kj}>1.
$$
This proves the criterion. Moreover the random test that shifts
any fixed number up to b of uniformly chosen distinct positions
by unit steps misses a main site altogether with probability at
most $(N-n)/N$ for nonempty shifts. Only in that exceptional
case can this test find a removal violation.

## What still fails

For a unit shift on one tail position alone the normalized field
at every shifted word is exactly s. Other centers or states
already separate outside the tails, and within the same state
a changed tail word differs at two or more positions by its
fixed counts and by at least two steps at each. Thus the removal
inequality fails even with v zero. These laws are not stationary.
No bound is proved for a translation of unrestricted weight, for
a shift selected separately by each word, or for a joint competitor
using several translations of the code at once.

The construction retains the rate it starts from. It neither
raises the lower bound nor proves that exact low-mismatch minima
exist. It shows why even robust tests on almost every local
direction can miss the global obstruction. The auxiliary positions
provide an explicit place to test whether the exceptional set
itself can be eliminated without introducing another one.
