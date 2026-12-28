# Review of G05

Gemini returned an independent response to [G05](G05.md) via agy at source revision `c14c0cb0a`. It identified the saturation constraint, derived the directional necessity and proposed looking for a missing directed cycle or a nonconstant transversal admitting a single change. It left a concrete heptagon counterexample unresolved. [M99.12](MASKS.md) supplies both the negative answer and a witness with **every** directional graph strongly connected. No search for a punctured linear example is needed for this question.

## What verified

* In a saturated representation $K\succeq J/q$, any pair has $K_{ab}\ge 2/q-1$ by testing the sum of the two basis vectors. Thus perfect anticorrelation is impossible. If no pair is forced equal, averaging finitely many separating witnesses, one per pair, gives simultaneous strict separation. Pairs in different boxes are already separated by the elementary box matrix.
* The proposed naive lift of a cycle permutation to all masks fails. An off-axis drift of one can be increased to two by the two bits on that axis, which makes a pair assigned the same vector nonconfusable. A directed cycle cannot have zero drift at every step on every other axis, since three steps of size two on the heptagon give a near pair.
* On the optimal pentagon diagonal there are exactly four full binary assignments and only the elementary saturated 0-1 matrix. The [exhaustive check](checks/grids.py) tests all $4^5$ assignments, then permutations for each mask. A 0-1 Gram representation is a union of orthonormal classes. The common vector sum over transversals forces the same five classes in each constant mask, so fixing the zero-mask classes loses nothing. The physical tensor kernel nevertheless strictly separates all different options. This excludes averaging admissible 0-1 solutions as a general construction.

## Correction to the physical-kernel argument

A strict inequality $q<T^d$ shows only that the ambient constant-mode bound is too weak. Restricting the matrix could improve the constant. To exclude saturation of the **restricted physical kernel**, use [the archived shell polynomial dichotomy, A3.1](../../01_spectral_and_upper_atlas/c7_new_math/cycle3/algebra/cycle3_algebra.md). Saturation forces the same vector sum on every constant mask. Pair this sum with the physical vector of $y=x+e_i$ on a nonzero constant mask. Its inner product is one, so the sum on the original code would have to give
$$
\sum_{z\in B:\ z\sim y}u^{d_H(z,y)}=1.
$$
But $y\notin B$. The sum has positive powers only and nonnegative integer coefficients. If it takes value one at $u$, it must do so at the larger positive root of the same irreducible cubic $X^3-2X^2-X+1$, impossible by strict monotonicity. This repairs the conclusion for that kernel. It does not exclude other kernels.
