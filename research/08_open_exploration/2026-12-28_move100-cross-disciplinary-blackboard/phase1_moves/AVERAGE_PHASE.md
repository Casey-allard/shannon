# One phase matrix gives a linear-cost converse

The [weak product](WEAK_MATRIX.md) used small local contrasts and a trace tail. There is a simpler option. Average the **single-site** polar correlations before applying the conflict mask. This keeps constant contrast and linear rank at once. The price is that the mask still reads every coordinate.

## Test and extraction

Use either ordinary words or a fixed table on [schedules](FULL_SCHEDULES.md). On n sites let $q_i$ be the number of addresses, one for ordinary words, at most four for schedules. G joins distinct messages with no separating common slot. Write J for all ones. Define the real Gram
$$
 U_{xy}=\frac1{nc}\sum_{i:x_i=y_i}\cos\Big(\frac{2\pi(f_i(x)-f_i(y))}{7}\Big),
 \qquad c=\cos(\pi/7).
$$
Here $x_i$ denotes the address, with constant address for ordinary words. U uses a cosine and sine plane per slot, so $\operatorname{rank} U\le d=2\sum q_i$. It is the mean of the rescaled single-site H of [cut law](CUT_LAW.md) after subtracting the common handle. Define **one** symmetric matrix
$$
 F_{xy}=\begin{cases}-1& xy\in E(G),\\ U_{xy}&\text{otherwise}.\end{cases}
$$
Call a group admissible if its principal F satisfies $F\succeq-I/2$. Genuine groups satisfy even $F\succeq0$. A pair of confusable messages passes by itself, as its eigenvalues are $1/c\pm1$.

**Every admissible group can be split into at most $2d+1$ genuine groups without changing any labels.**

* Three mutually confusable vertices would give eigenvalue $1/c-2<-1/2$. Thus G is triangle-free within the group.
* On an induced matching of size m, restrict to its endpoints. The difference $U-F$ consists of disjoint edges weighted $1+U_{xy}\ge1$, because all common gaps are zero or one. On the span of the m pair sums its quadratic form is at least the identity. Consequently U is at least half the identity there in quadratic form and $m\le d$.
* Take any maximal induced matching, obtainable greedily. The open neighborhood of each endpoint is independent by triangle-freeness. These neighborhoods cover the endpoints themselves by their partners. Assign overlapping vertices to just one neighborhood. All remaining vertices form an independent set, since an edge between them would extend the matching. They need not be isolated in G. This proves the bound.

The proof also gives short certificates whenever this coloring procedure needs too many groups. A triangle or an induced matching of size $d+1$ already rejects the test on at most $2d+2$ vertices. Other failures of the matrix condition need not have such witnesses.

## Direct rate statements

For ordinary length n let $L_n$ be the largest order of a principal submatrix of F on the entire word space with least eigenvalue at least $-1/2$. Then
$$
 A_n\le L_n\le (4n+1)A_n,\qquad
 \boxed{\Theta(C_7)=\lim_n L_n^{1/n}.}
$$
A witness of size L constructs an ordinary code of size at least $\lceil L/(4n+1)\rceil$ via the proof. A sharper instance bound uses the actual number of edges selected greedily. For schedules the minimum number of admissible groups is within a factor $16n+1$ of genuine tag cost for **every fixed table**, hence also after minimizing over tables. This contrasts with the [scalar counterexample](CUT_TRANSPORT.md), which is rejected even after polynomial regrouping.

The same extraction holds if we replace the eigenvalue condition by **just** forbidding triangles and induced matchings of size $d+1$ inside each proposed group. This permits an entirely combinatorial test. A single large induced matching inside a table does not force high chromatic number. It is the need to partition the entire table that matters.

## What remains difficult

The matrix entries retain the global conflict predicate. Optimizing over principal subsets is unresolved. The full eigenvalue list alone is weak: for ordinary words write $C=I+A(C_7)$, $V_{ab}=\cos(2\pi(a-b)/7)/c$. Then
$$
 F=U-C^{\otimes n}-\frac1n\sum_i C^{\otimes(i-1)}\otimes (C\circ V)\otimes C^{\otimes(n-i)}
 +(1+1/c)I .
$$
This follows entry by entry, including the diagonal correction. The matrices are circulant in every coordinate. On a nonconstant product character with at least two nonzero frequencies, U vanishes. If every frequency is $\pm2$ or $\pm3$, all C eigenvalues have magnitude strictly below one, so the tensor and averaged correction decay uniformly. Already these $4^n$ modes pass the eigenvalue threshold for large n. Interlacing alone therefore cannot improve theta. The open step is to use the **coordinate support** restriction on the positive subspaces, or to construct large principal subsets. There is no multiplicativity assertion for the test.

The coloring proof works with any bounded-dimensional local Gram positive on conflicts and diagonal below $3/2$. It respects the pentagon and nonlinear keyed controls and does not assert a new multiplicative bound on W32.3 or Haemers. It changes the test from the original fixed tensor. Whether that tensor alone suffices remains open.

## Additive extraction at the actual rates

Discarding the endpoint neighborhoods can be much cheaper than coloring. For ordinary words each neighborhood is an independent subset of a product of cyclic triples. Each triple is covered by two adjacent pairs, so at most $2^n$ neighbors are present. Thus
$$
 \boxed{A_n\le L_n\le A_n+4n\,2^n.}
$$
In particular even the product benchmark $3^n$ dwarfs the loss. For a set of ordinary words with triangle-free conflicts the same proof extracts at least $M-2m\,2^n$ genuine messages given **any** maximal induced matching of size m. This tolerates exponentially many matching edges.

For the full schedules and a fixed center x, count the independent neighbors with fewer than $.15n$ common addresses. With $z=.36$ their number is at most
$$
 z^{-.15n}\prod_i(q_i-1+z)\le3.08^n
$$
by the floor proportions and address injectivity. For the rest use a common handle at each site. In the address of x all neighbor labels lie in a cyclic triple. Assign orthogonal units to the two endpoints, their normalized sum as handle, and that same handle to the middle. In other addresses use the ordinary physical representation, aligning handles. At any common separator the resulting vectors are orthogonal. Bessel on the tensor gives
$$
 \sum_y T^{-n}(T/2)^{|\{i:x_i=y_i\}|}\le1 .
$$
Hence the remaining count is at most $T^n(2/T)^{.15n}<3.08^n$. Each passing group thus becomes genuine after deletion of at most $32n\,3.08^n$ messages. The same bound with $4m$ in place of $32n$ holds for the purely combinatorial test given a maximal induced matching of size m.

This leads to a quantitative construction target without any eigenvalue requirement. A triangle-free ordinary family of rate R with maximal induced matching size at most $b^{n+o(n)}$ and $2b<R$ witnesses capacity at least R. For schedules replace 2 by 3.08. A genuine code has no edges, so necessity is immediate if one permits zero matching size. What is missing is a way to construct these relaxed families at a competitive new rate or prove their nonexistence uniformly.
