# Simultaneous prediction in opposite orders

The [one-order construction](TRIANGULAR_COLORS.md) transports
parity information in one direction. Bucket 174 rules out an
induction on arbitrary induced suffix graphs. Here the suffixes
live in the full physical power and satisfy a **common reverse
prediction rule**. The rule survives deleting the forward root.
This changes which conflicts can witness the [causal
test](CAUSAL.md).

## Two different prescribed observations

Let $q=5$ or $7$, $Q=q^m$, $A_m=\alpha(C_q^{\boxtimes m})$ and
$1\le K\le Q$. Arrange $L^2$ blocks of $m$ letters in $L$ layers
and $L$ columns. At each block prescribe two arbitrary maps $F,G$
of that block to $\mathbb Z/K$. These maps can differ from block
to block. Require $F$ to be determined by strictly earlier columns
and $G$ by strictly later columns. Call the minimum over prescribed
maps of the largest separated size $B(m,L,K)$.

For $K^{1/m}\to\lambda$ as $m\to\infty$, with $L\to\infty$,
$$
 \boxed{B(m,L,K)^{1/(mL^2)}\longrightarrow
 \min\{\Theta(C_q),q/\lambda\}.}
$$
Indeed balanced $F$ with fibers of size at most $\lceil Q/K\rceil$
gives that many choices per block when exposing columns from
the left. The other upper bound is ordinary capacity.

For the lower bound use the [balanced pool](SUFFIX_COLORS.md)
idea. Take $K$ disjoint separated sets indexed by $\mathbb Z/K$,
each of size $s=\max(1,\lfloor\min(A_m,Q/K)/2\rfloor)$. Singletons
are immediate. Otherwise, while fewer than $K$ sets have been
chosen, less than half the space is used. A uniform translate
of a maximum code has more than $A_m/2$ unused words in expectation.
Trim and continue. Different sets need only be disjoint.

Let $X_{j,i}$ denote a block in layer $j$, column $i$. In the
first layer choose each block freely in set zero. In each later
layer choose it freely in the set indexed by
$$
 t_{j+1,i}=F_{j,i+1}(X_{j,i+1})+G_{j,i-1}(X_{j,i-1})\pmod K
$$
using zero outside the columns. Two arrays first differing in
layer $j$ have identical set indices there. Any differing block
in that layer separates them. There are $s^{L^2}$ arrays.

Each block reveals its own index by disjointness. Therefore
$F_{j,i}$ is read from $t_{j+1,i-1}$ by subtracting the known
$G$ value two columns to the left. In reverse, $G_{j,i}$ is read
from $t_{j+1,i+1}$ by subtracting the known $F$ value two columns
to the right. Keep a largest cell fixing the missing $F$ values
in column one, the missing $G$ values in column $L$, and both
values throughout the final layer. This loses a factor at most
$K^{4L}$, proving the limit. The decoding uses at most two other
blocks per target in each direction.

In particular at $\lambda=7/T$, $T=\vartheta(C_7)$, the rate is
exactly capacity for **any** prescribed maps. The alphabet can
carry all parities and the exact letters at a fraction
$\delta<\log((7/T)/2)/\log(7/2)$ of sites per block, since
$7^r2^{m-r}$ suffices for $r=\lfloor\delta m\rfloor$ such sites.
This does not give single-input prediction as in the
[one-letter obstruction](SINGLE_PREDICTION.md).

## Common parity rules for multiple orders

For parity use binary vectors and XOR. Given any separated
base $A$, the sets $A+v$, $v\in\{0,1\}^m$, are disjoint by
separation, so $s=|A|$ works without trimming. Read the grid
column by column. Every coordinate parity is predictable from
strict predecessors in both the forward and reversed orders.
For fixed $m$ pad to arbitrary length $n$ using
$L=\lfloor\sqrt{n/m}\rfloor$ and constant remaining symbols.
The lower rate tends to at least $|A|^{1/m}$. Take the supremum
over bases.

More generally, prescribe $r=r(n)\ge1$ permutations of the sites
with $2^{r-1}=o(\log n)$. There are separated sets of capacity
rate satisfying parity prediction for **all** these orders at
once. On any remaining $N$ sites one may find at least
$N^{1/2^{r-1}}$ sites on which every order agrees with the first
or its reversal. Repeatedly take a monotone subsequence in the
next order. The increasing and decreasing subsequence lengths
ending at a point form distinct pairs, proving the square-root
bound at each step. Remove such groups while $N\ge\sqrt n$.
Their minimum size tends to infinity. Use independent two-order
codes on the groups and constants elsewhere. The earlier sites
of the same group suffice in every order. Separation holds by
products and the rate loss tends to zero uniformly.

There is a limit to this statement. The $n$ cyclic shifts force
every parity constant because each coordinate occurs first.
Each parity class of letters partitions into at most
$(q-1)/2$ cliques, with equality achievable in independence.
Thus those orders give exactly $((q-1)/2)^n$ words at best.

## The five-edge test inside a single reverse tree

Use the forward [causal norm](CAUSAL.md) at $g=1/3$, $p=3/2$.
Write $B_n$ for the maximum of $N(S)$ over separated sets on
seven letters for which each parity is determined by the strictly
later symbols. Take $B_0=1$. The two-order result implies
$$
 B_n^{1/n}\to\Theta(C_7)
$$
since a simultaneous code has $N(S)=|S|$ and $B_n\le A_n$.

For **any** such $S$ of length $n+1$, all suffixes together obey
a single reverse rule because no later parity prediction uses the
first symbol. Any separated subset of the suffix union therefore
has norm at most $B_n$. This is precisely the shorter-length
hypothesis needed for the [five-edge and overlap proofs](CAUSAL.md#three-consecutive-edges-at-the-same-prefix).
In those proofs replace $e^{M_n}$ by $B_n$ and $M_n$ by $\log B_n$.
In particular if $N(S)>3.317B_n$, at least five edges have
$a_i+a_{i+1}>1.01$ for $a_i=N(S_i)/B_n$, and
$R=\sum_i r_i>3.08$ for $r_i=a_i^p$. The same suffix law is
used on both comparisons of a row.

### Forced matches with a specified last difference

Give each row word $w$ capacity $r_i\mu_i(w)$ with $\mu_i$ the
forward optimizing law. Join rows only on equal or confusable
suffixes. Each of the following bipartite comparisons admits
a fractional matching of mass **greater than 0.054** separately.

| Left roots | Right roots | Remaining adjacent groups |
|---|---|---|
| 6 | 1 | Put 0 with 6 and 1, then use 23 and 45 |
| 0 | 5 | Put 6 with 0 and 5, then use 12 and 34 |
| 6 and 0 | 3 | Use 12 and 45 |

Every matched pair has different root parity. Identical suffixes
would force identical root parity by the reverse rule. At their
last differing suffix site, the common later symbols force equal
parity. The pair is confusable, so the differing letters have to
be **0 and 6**. In particular the flow in each comparison genuinely
uses wrap edges. No common choice of matching across comparisons
is asserted.

To prove the mass bound delete a minimum weighted vertex cover
of one comparison, costing $D$ by bipartite flow duality.
The indicated grouping now has three separated suffix unions,
since every unchecked pair within a group has adjacent roots.
Let $J$ be the three-root group and $s=\sum_{i\in J}r_i$.
The remaining adjacent groups have mass at most one each, so
$s\ge R-2>1.08$. Let $d_i$ be the deleted mass from row $i$.
The subset inequality and superadditivity from
[Causal parity](CAUSAL.md#the-same-word-is-needed-on-both-sides)
give, omitting empty rows,
$$
 1\ge\sum_{i\in J} r_i(1-d_i/r_i)^p\ge s(1-D/s)^p.
$$
Hence $D\ge s-s^{1/3}>0.054$ by monotonicity for $s\ge1$
and $1.026^3>1.08$. The same argument applies to every
triple of consecutive roots versus the two leftover adjacent
pairs, but the last-difference conclusion requires different
root parities.

**Implication.** A universal eventual upper bound of 0.054 on
the smallest of the three specified matching masses for maximizing
sets would give $B_{n+1}\le3.317 B_n$ eventually and hence
$\Theta(C_7)\le3.317$. A bound on three weak edges still suffices
as before. These are separate sufficient targets. The new
restriction puts every witness inside one common reverse tree
without any loss in asymptotic rate. We have no proof that the
required mass is impossible there.

The grid applies also to pentagon codes, including nonlinear
keyed products. The numerical implications use seven-letter
constants only. Nothing here invokes multiplicativity for the
W32.3 trade or the Haemers graph.

[Finite checks](../checks/bidirectional.py) test three-by-three grids
with both parity and distinct observations, the rationals, and the
three groupings. The rate and extraction arguments are analytic.
