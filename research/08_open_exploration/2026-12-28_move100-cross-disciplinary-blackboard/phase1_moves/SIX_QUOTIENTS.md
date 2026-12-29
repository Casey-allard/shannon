# Six physical letters and three free directions

[Encoder deletion](RESIDUAL.md) · [Exhaustive checker](../checks/six_quotients.py) · [Two kernel certificates](../checks/six_quotients.txt)

The affine encoder argument fixes a particular board representation. Here the three directions may be arbitrary in the six physical positions. This also gives a test on nonlinear independent sets.

Let $J=\{0,\pm1\}$, $T=\vartheta(C_7)$ and $H\colon\mathbb F_7^6\to\mathbb F_7^3$ be surjective with $\ker H\cap J^6=\{0\}$. Put $W=H(J^6)$. The graph on the 343 syndromes with closed differences $W$ has
$$\boxed{\vartheta(W)<3.389<T^6/343.}$$
The kernel hypothesis is essential. A projection onto the first three positions violates it and has quotient theta $T^3$.

## Enumeration

Choose three independent columns as a basis and use invertible output coordinates to put them at the identity. The other columns are nonzero and distinct up to sign, even relative to the identity columns. Permuting columns and reversing individual signs leaves the image of the ternary cube unchanged. Choose among the last three columns the least sorted Lee magnitude tuple, then permute and reflect the axes so this column is that nonnegative sorted tuple. Restore the identity columns by a signed permutation. Put the other two in lexicographic order after normalizing signs. Ties may recur.

When inserting each column, exclude it exactly when it lies in the ternary sumset of earlier columns. This is equivalent to creating a nonzero ternary kernel element by taking the last nonzero coefficient to be $-1$. The checker has 35,642 normalized cases including duplicates.

For 35,604 cases some nonzero form $u$ has $u^{-1}(J)\subset W$. The smaller closed difference set gives a graph of seven cliques joined around the heptagon, with theta $T$. The remaining cases reduce to the two rows below. Each three-digit string is a column.

| Columns after the identity | Cases | Size of $W$ | Certified theta upper |
|---|---:|---:|---:|
| 012, 210, 343 | 24 | 299 | $343034300/101247049$ |
| 012, 213, 345 | 14 | 307 | $343034300/113782951$ |

For each representative the checker tries all ordered column bases, changes to those coordinates using modular cofactors and tries all axis signs. Each remaining case is identified by its sorted set of columns up to individual signs. Output basis changes are graph isomorphisms. For both representatives the [translation kernel check](RESIDUAL.md#the-two-exceptions) verifies strict positivity at every frequency with integer enclosures.

## A test on arbitrary independent sets

Fix $r$ disjoint six-position blocks in $n$ physical coordinates, each with its own rank-three map. Keep every other position unchanged. A joint fiber has size $343^r$. For **any** independent set $C$ let $C_+$ contain the words whose fiber contains more than half its possible words in $C$.

If a block has a nonzero ternary kernel vector, no joint fiber can be more than half occupied. Translating its occupied points by that vector gives a disjoint set of equal size. Otherwise
$$
|C_+|\le T^n\left(\frac{343\cdot3.389}{T^6}\right)^r.
$$
Indeed the more-than-half occupied fibers project to an independent set in the product of the quotient graphs and the untouched channel positions. If two different projected words conflicted, a physical ternary translation between their fibers would exist block by block. By counting, the translated occupied set must meet the second occupied set. This gives a forbidden physical pair. Apply the product theta bound and multiply by the fiber size. The factor is less than $0.873$ per block.

For linear codes, a subcode of dimension three supported on six positions supplies full fibers using that subcode as kernel. A near-theta sequence therefore has only $o(n)$ disjoint such supports. Removing the union of a maximal disjoint family and shortening the code there costs $o(n)$ dimensions and leaves no three-dimensional subcode supported on six or fewer positions (for large remaining length). The same packing restriction applies to any code invariant under these translations. The nonlinear statement uses **joint** occupancy and fixed maps. Individual dense marginals do not imply its hypothesis.
