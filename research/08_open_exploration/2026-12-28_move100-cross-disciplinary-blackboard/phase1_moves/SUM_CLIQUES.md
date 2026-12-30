# Five universal classes and the physical sum construction

## When 17 occurrences use 12 classes

Use the [weighted square](WEIGHTED_SQUARE.md) compatibility rule.
A physical class is a separated set on ten sites giving a bijection
under each [paired reading](PAIRED_INPUTS.md). Different occurrences
must be compatible (disjoint with separated union) if their labels
coincide or are nonadjacent in the seven-cycle.

An identical class can occur twice only on adjacent labels, and
cannot occur three times. Every doubled class is compatible with
every other distinct one since no label is adjacent to both ends
of an edge. Suppose nine mutually compatible classes are unavailable
(otherwise those nine already beat the target). With d doubled
classes, each separated triple of labels contains at most $8-d$
single occurrences. Sum over the seven triples to obtain
$3(17-2d)\le7(8-d)$, hence $d\le5$. At equality each triple
has three singles. Subtract the equations for triples starting at
i and $i+2$ with step two. The seven single counts coincide.

Thus 12 distinct classes suffice for the target exactly when there
are five universal classes compatible with each other and with a
seven-class ring. In the ring nonconsecutive distinct indices
must be compatible. Conversely assign the five universal classes
to the five extra edges in a successful weight profile, once at
each end, allowing repeated edges. This uses $a_i=1+e_{i-1}+e_i$
from Weighted square.

**Conditional gain.** For k blocks choose j ring positions and
fill the rest independently with the five universal classes. Use
a maximum length-j code on the indices in the ring positions.
Different choices of positions are mutually compatible. Therefore
$$
 D_{5k}\ge\sum_{j=0}^k\binom kj5^{k-j}A_j,\qquad
 R^{10}\ge7^5(5+R)
$$
where $A_0=1$ and $R=\Theta(C_7)$. Use $D_m^{1/m}\to R^2/7$
and $A_j\ge c(R-\epsilon)^j$ for some positive c and all j.
This would give $R>3.268054$ by substitution and monotonicity
of $x^{10}/(5+x)$. The physical existence assumption is open.

## Exact completion counts for the 343 construction

Let C be the kernel of the parity matrix with columns
$(1,0),(0,1),(1,2),(1,4),(3,1)$ over the seven residues. Use
m positive copies. Split $C^m$ by the sum of the fifth symbols.
Each class has $7^{3m-1}$ words. Retain all classes except the
sums in a set S. Among **all** additional separated words compatible
with the retained set, the exact maximum is
$$
 |S|7^{3m-1}
$$
whenever $1\le |S|\le3$ except possibly three consecutive residues.
The omitted classes attain it. At m=2 no five standard classes can
be the universal classes above since three nonconsecutive ring
indices would require three more classes. Moreover the clique
cover below works under products.

Write $a(x)$ for the two-component syndrome of a block. Let
$J_a$ be the possible fifth entries of ternary errors of syndrome a.
The [checker](../checks/sum_cliques.py) verifies $J_0=\{0\}$
and $|J_a|\ge2$ otherwise. Only the zero error has syndrome zero
(by the check on $J_0$ and the first four columns, or the 343
code's separation). For a target with syndromes $a_i$ and total
fifth sum t, the original sums it conflicts with are exactly
$t-\sum_i J_{a_i}$ by subtracting errors independently. To be
available this must lie in S. At most two syndromes can be nonzero
since adding a set with two distinct elements grows every nonempty
proper subset by at least one until saturation.

For each omitted sum s choose signs $\epsilon_s\in\{\pm1\}^5$.
Around **every** original center of sum s put the clique obtained
by independently adding zero or the indicated sign at each position,
repeating the signs on all blocks. The following rows in order of
the sums suffice, up to translating and negating S. Translations
of the sum come from translation by a codeword of prescribed fifth
symbol, and negation is a physical symmetry.

| S | Signs |
|---|---|
| 0 | +++++ |
| 0,1 | --+-+ and --++- |
| 0,2 | ++-++ and ++--- |
| 0,3 | +++++ and +++++ |
| 0,1,3 | --+-- and --++- and --+-- |
| 0,1,4 | --+-- and --++- and ----- |
| 0,2,4 | ----- and --+-- and --+-- |

To check coverage use only the at most two nonzero syndromes,
padding by zero if necessary. For each eligible triple $(a,b,t)$
the script finds a common row s and two errors with the specified
signs, syndromes a,b and fifth entries summing to $t-s$.
Every other error can be zero. Subtract these errors to find
the original center. This proves coverage for all m, including
one block. The sign search used small numerical linear programs
for two omissions. The proof checks the displayed signs directly
with integers and has no solver dependency.

With four retained classes the only remaining omitted pattern up
to symmetry is $\{0,1,2\}$. It allows a single unrestricted syndrome
at fifth sum one since $1-\{-1,0,1\}$ is exactly that triple.
This eligibility is not a construction of mutually compatible classes.
