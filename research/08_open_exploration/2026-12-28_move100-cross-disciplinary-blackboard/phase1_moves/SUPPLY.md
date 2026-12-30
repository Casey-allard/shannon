# High weighted contact counts can cost zero asymptotic rate

[Previous line test](FLOCK_COST.md) · [Model challenge](../G224.md) · [Integer checks](../checks/supply.py)

For a separated code C let a signed contact of x in direction (i,σ)
be a word y with $y_i-x_i=2σ$ modulo seven and other differences
in $\{0,±1\}$. Define supply D as the sum of $s^{d_H(x,y)}$
over these y, including the factor s at i. Throughout,
$0.56\le s\le0.57$. For the uniform law, $U(x+σe_i)=s+D$,
since any other contributing word must separate precisely at i.
Each ordered pair pays at most one signed demand. Stationarity
requires $D\ge1-s$ everywhere.

The failed premise in the aggregate test of G224 was a limited
total supply per word from this uniqueness. The following are
**actual separated codes**. The control is on their contact sums,
not a construction increasing capacity.

## Two tails with many contacts

Set $(a,b,c)=(240,400,480)$ and $h=2a+2b+c=1760$.
Take A to consist of all words with multiplicities $(a,b+c,b+a)$
on $(0,2,4)$ and B their reflections under $j\mapsto5-j$.
Both are separated and have the same size. For each A word, form
B words by assigning paired-letter counts, with columns 1,3,5,
$$
\begin{pmatrix} a&0&0\\ b&c&0\\0&b&a\end{pmatrix}.
$$
Every coordinate changes by one. Each side has exactly
$J=\binom{b+c}{b}\binom{a+b}{a}$ partners under this rule
by independent choices in the rows or columns. The integer check
gives $J(14/25)^h>9$. Repeating the tail t times gives cross
weight above $9^t$ **for every word**. These counts exploit the
same six consecutive pitches as the earlier exchange. At the
PSD threshold such amplification is impossible for equal-sized
separated sets by Cauchy–Schwarz on their two indicator vectors
in the tensor Gram matrix. This also applies to the pentagon at
its own threshold and any graph with the corresponding PSD kernel.

## All directional means diverge at any attainable rate

Given any nonempty length n code C, take $t=\lceil 2\log_2(n+2)\rceil$,
$k=6\lceil\log_2(n+2)\rceil$, $N=n+ht+k+1$.
For sufficiently large n assign N distinct length k tags over 0,2
of Hamming distance at least four. Greedy deletion gives at least
$2^k/\sum_{j=0}^3\binom{k}{j}$ tags.

For every position i make one group. Fix the first k positions
to its tag except i itself. If i is a tag position, fix one
additional non-tag position to 0. Of the remaining positions
other than i use n for C and ht for tails. At i use 0 with
$A^t$ or 2 with $B^t$, taking all combinations with C.
Within one group the switch separates opposite sides and each
side is separated. Between groups at least two differing tag
positions persist even with both switches free. Hence there are
no cross-group contacts.

The union has size $2N|C||A|^t$, so its normalized log size
differs from that of C by $o(1)$. In direction (i,+), half
of group i gains more than $s9^t$ by holding the C word fixed.
The reverse sign works on the other half. Consequently **each**
direction has mean above $s9^t/(2N)$, tending to infinity.
Yet at any tag axis at least $1-1/N$ of words have no supply
in either direction. This defeats even separate tests on all
directional means. It preserves zero mismatch and would preserve
theta rate if attained asymptotically. It fails stationarity.

## What if we cap the contribution at each word?

Take any fixed length m code F. In $F^r$ label its blocks with
distinct integers per possible block value, using the same
bijection to residues modulo $|F|$ everywhere. Sum labels modulo
$|F|$. Any contact changes exactly one block by separation, so
changes this checksum. Encode it in binary and attach t copies
of A or B per bit according to the bit value, all choices allowed.
Each original word has the same number of extensions. Separation
persists. Every original contact lifts at each extended word
with total weight at least $s^m9^t$ by matching identical tails
on equal bits and using the table on changed bits. Missing
original contacts stay missing. The tails have fixed length
independent of r, and one may take $0.56^m9^t>1$.

Thus if F has both contacts at every word and axis, **every**
word passes the signed test on all but a vanishing fraction of
axes at unchanged limiting rate. A concrete such F consists of
$(b,a,a+b,2a+4b)$ for all residues a,b modulo seven. The checker
verifies all 49 words. Its root is only $\sqrt7$. The tails
themselves lack contacts because any separating pair with the
same original word must stay in a fixed type in each tail, which
cannot differ in just one place.

## Stronger result at every attainable rate

The requirement on F can be removed. Even the full cost of moving
any amount of primary mass into the following positions can be
blocked. Start with **any** fixed nonempty separated length m code F.
Repeat r times. Fix any $1\le b=o(r)$. We construct a separated
code of length $mr+o(r)$ and log size $r\log |F|+o(r)$, with
a primary subset of fraction $1-o(1)$. For **each** primary word,
every nonzero change of at most b of the first mr letters has
potential tending uniformly to infinity from the other subset alone.

1. Greedily select C in $F^r$ at block Hamming distance at least
   $b+1$. Each selected word precludes at most
   $\sum_{j=0}^b\binom rj(|F|-1)^j=\exp(o(r))$ words by the
   binomial bound. Thus C has the required log size.
2. List the M displacements δ of the mr letters of weight at most
   b having at least one entry ±2 or ±3. Then $2^b\le M$ by using
   signs of 2 on b fixed sites, and $\log M=o(r)$ by the same
   binomial bound. Put $k=\lceil\log_2 M\rceil$ and
   $t=\lceil 2\log_2(rM)\rceil$. Assign distinct k-letter
   tags from $\{-1,1\}^k$ to the displacements.
3. Select $S\subseteq B^t$ of size at most $2|B|^t/(rM)$ such
   that each tail in $A^t$ has at least $J^t/(2rM)$ table partners
   in S. Retain each candidate independently with probability
   $1/(rM)$. By Markov for size and the binomial lower-tail bound,
   failure probability is at most
   $1/2+|A|^t\exp(-J^t/(8rM))<1$ for large r since $J>9$.
4. Use all primaries $(x,0^k,u)$ with $x\in C,u\in A^t$.
   Add every $(x+δ,\mathrm{tag}(δ),v)$ with $x\in C,v\in S$.
   Within each family separation follows from C and the tail
   code. Different displacements have opposite signs somewhere
   in the tag. Against a primary with the same x use the far
   entry of δ, and against a different x use a differing untouched
   block. The ratio of added words to primaries is at most $2/r$.
   Since $k+ht=o(r)$ this proves the rate assertion.
5. Given a nonzero probe d on at most b main letters, take δ=d
   if it has a far entry. Otherwise use $δ=2d_i e_i$ at one
   changed letter. In either case the residual changes at most b
   letters by one. From the added words of this single displacement
   and x, the potential at $(x+d,0^k,u)$ exceeds
   $9^t(0.56)^{b+k}/(2rM)\to\infty$ since $b\le k$.
   This proves the assertion using the same S throughout.

For the full exchange calculation use unnormalized unit masses,
so the original field on each word is one. Keep the added words
fixed. Allow arbitrary redistribution of the primary total over
primaries and the probes just described. The primary submatrix is
identity. If mass L goes to probes, the primary sum of squares
drops by at most 2L by the tangent bound at one. The probe interaction
with the fixed added words alone costs more than 2L for L positive.
All other new terms are nonnegative, and primary interactions with
the added words were zero. Thus even coordinated moves in this
class cannot win. Normalizing both laws divides by the same squared
total mass.

By first choosing F arbitrarily close to capacity and then r large,
these families approach capacity. In particular the mean signed
shortfall $\mathbb E(1-s-D)_+$ over words, signs and axes tends
to zero along a capacity sequence. A vanishing fraction of exceptional
axes or words is enough to defeat an argument using those tests.

**Exact failure.** At any primary, changing only a single tag by ±1
gives U=s. Other primaries are separated in main letters or tail,
and every added word remains separated in the main letters.
Moving an infinitesimal mass here improves energy. This family is
not stationary. The test leaves out both moves on the added
coordinates and withdrawal of the small population supplying
the large fields. A global argument must survive both exceptions.

## How exact globality detects this failure on the main axes

[Shared helpers](SHARED_HELPERS.md) supplied the underlying
block and tag idea for an occupied-span test. That version gives
just one helper per center and displacement, with sublinear but
growing tag distance. It does not give the diverging weighted
field above. Transfer [the deletion comparison](COLOR_PRESSURE.md#what-deleting-suppliers-costs)
from orthogonal representations to the quadratic energy. This time
the comparison allows **positive mismatch** and uses no coloring.

Let p be an exact global minimizer, $E=p^TWp$. For any $0\le v\le p$
and any permutation g preserving W define
$$
d_x=\left(1-\frac{[W(p-v)]_{g(x)}}E\right)_+.
$$
Then
$$
\sum_x p_x d_x^2\ \le\ v^TWv/E\ \le\ \sum_x v_x.
$$
Indeed $F(z)=z^TWz/E-2\sum z_x$ on the nonnegative cone is
minimized by p, by normalizing z and completing a scalar square.
Stationarity gives $F(p-v)-F(p)=v^TWv/E$ and the right inequality
by nonnegativity. Insert $w_{g(x)}=p_xd_x$ at p−v. The linear
term is $-2\sum p_xd_x^2$ and the quadratic term is at most
$\sum p_xd_x^2$ by $2d_xd_y\le d_x^2+d_y^2$, invariance and
the two marginals of $p_x W(x,y)p_y/E$. This proves the comparison.

For the constructed uniform law remove all added words and use
one fixed unit shift of a main letter. Every primary sees field
exactly s in units of E after removal, since another center
differs on an untouched block and another primary tail separates.
The left side is at least $(1-s)^2/(1+2/r)$ while the right side
is at most $2/r$. Thus this test detects the family without probing
even one tag axis. The calculation explicitly gives an improving
law by normalizing $p-v+w$ for large r. At the pentagon threshold
the diagonal and keyed codes are global by PSD and their sizes, so
the inequality holds for every deletion. The proof works for any
symmetric nonnegative kernel with positive minimum, including the
graph controls, without asserting that a particular benchmark law
is optimal.

The remaining need is an independent estimate: can low mismatch
force a removal and a common displacement violating this inequality,
or can the required contributions be distributed over substantial
mass? The displayed inequality alone supplies no such estimate.
