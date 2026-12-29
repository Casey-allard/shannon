# Affine triangles without symmetry

[Moment criterion](MIXING.md#fourier-criterion) · [Sharp example](FOURTH.md) · [Enumeration](../checks/asymmetric.py) · [Integer check](../checks/asymmetric.cpp)

B114 used equal center forms and interchangeable leaves. Here all six endpoint forms can be chosen independently, nonzero on their own board. We use ordinary theta on the graph of three attached letters over three complete boards. Affine shifts cancel.

## Coverage

Take coordinatewise Lee magnitudes of an edge and sort its two endpoint tuples by board axis reflections and a board exchange. Of the 120 unordered pairs of nonzero tuples we retain 47. For every omission the [one-edge test](MIXING.md) certifies an extra contribution at zero or a strict integer separator. A strict loss on one edge persists by bounding the triangle by the strong product of that one-edge graph, the third board and the other two letters.

Every permutation of three edges comes from a permutation of the vertices. Sort the three edge types and try both orientations of each independently. Around the resulting directed cycle make each incoming form coordinatewise nonnegative by reflecting board axes. On axes where the incoming coordinate vanishes make the outgoing coordinate nonnegative. At vertices zero and one also require the first nonzero outgoing coordinate to be positive. Indeed we can reflect the outgoing letter to achieve this, compensating on free axes. At the next vertex compensate for that reflection by reflecting both board axes, changing outgoing signs there. Starting with the last letter fixed, do this in order at vertices zero and one and allow either overall sign at vertex two.

This gives 1,492,010 cases, with duplicates. At each vertex make a 125-bit mask indexed by the letter multipliers in $S^3$. Mark each bit if the weighted sum of the two incident forms belongs to $A$. An intersection larger than the singleton zero gives strict loss. Exactly 294,504 cases remain.

## A common separating test

Take $E,L,p$ from [the four-coordinate test](FOURTH.md), with the candidate's own three rows. The required mass at zero is $p=(T^4/343)^3$. Condition a putative law on a nonzero frequency. It must average each of the following rows to zero
$$
M_{d,z}=\cos(2\pi d\cdot z/7)+p/(1-p),\qquad
d\in E\setminus\{0\},\quad |\operatorname{supp}d|\le4,\quad z\in L\setminus\{0\}.
$$
Support counts scalar entries in the six original board coordinates. Inversion permits retaining the first nonzero digit in $\{1,2,3\}$ for both indices. In a base-seven pair the first nonzero pair therefore has index 1 through 3 or 7 through 27. A bit intersection tests membership in $W$ by subtracting each weighted sum from the frequency before checking $A$.

Cyclic projections onto halfspaces propose a row combination. The integer verifier rounds its coefficients and checks strict positivity in **every** column. At scale $10^6$ the entry error is bounded by 3 using the cubic cosine brackets and origin interval. For coefficient norm at most $10^{12}$ the sum of absolute products is at most $1.1\cdot10^{18}$, within signed 64-bit range. Require every score to exceed three times the norm. Unresolved cases pass to a separate linear program using the original array enumeration, with error at most 4 at scale $10^9$ and norm at most $10^9$. Neither search failure nor a floating-point status certifies a loss.

## The last two cases need five

The complete replay gives 293,988 integer certificates in the first pass and 514 more at support at most four by linear programming. The two remaining entries are one example
$$
H=\begin{pmatrix}
1&-1&2&2&0&0\\
0&0&1&-1&2&2\\
2&2&0&0&3&-3
\end{pmatrix}
$$
and its image under reversing the board order, negating the second coordinate of each board and swapping the first two letters. The vertex incident to magnitude tuples (2,2) and (3,3) is unique, and its two incidences cannot be exchanged. No permutation symmetry of the triangle was used.

Here $L$ has 1,929 sign representatives including zero. There are 245 nonzero moment rows through four scalar entries. Fix the origin mass and include normalization. The [stored basis](../checks/fifth.txt) supplies 246 columns, indexed from zero among **nonzero** representatives. On the uncentered cosine matrix solve $Mx=e_0-p\mathbf 1$. The [checker](../checks/fifth.py) bounds a rounded inverse's residual as in [B114](FOURTH.md), proving every entry of the exact solution strictly positive. Thus even prescribing the correct origin mass leaves the order-four relaxation feasible.

At five entries the 408 nonzero rows have a strict separator using the centered formula above. The second line of the stored file contains its integer coefficients. This proves **five is sharp** for the worst case among triangles retained after the single-edge and zero tests, with this support restriction in this basis and the full spectral support constraint. It does not assert that arbitrary projections of dimension four are insufficient.

## Consequence for the equality route

Every affine triangle with nonzero endpoint forms loses ordinary theta strictly. There are only finitely many labeled choices, so a linear vertex-disjoint packing gives exponential loss by the [product argument](MIXING.md#network-consequence). Even unrestricted additional letters cannot restore the target. A maximal disjoint packing covers all triangles by its vertices. At the target this cover has sublinear size, so [unary prediction with advice](UNARY.md) makes the number of incident outputs sublinear too. After treating these as repairs, the [short cycle count](NETWORK.md) still forces linearly many disjoint cycles of lengths **4 through 15**. No conclusion here excludes all such cycles or applies to general quotient codes.
