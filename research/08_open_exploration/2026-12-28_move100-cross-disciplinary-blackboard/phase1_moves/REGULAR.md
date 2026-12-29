# A connected family that passes the local tests but fails globally

[Overlap criterion](OVERLAPS.md) · [Exact checks](../checks/regular.py) · [Single-output bases](../checks/regular_basis.txt)

The two private incidences of the first degree-four example limit its use. Instead take
$$Q=(22,25,31,36)$$
at every board, meaning the forms $(2,2),(2,-2),(3,1),(3,-1)$. Direct enumeration shows that **every nonzero difference in $D$ is nonternary on at least two of the four forms**. No incidence is private.

For every fixed support size $b$, there are connected affine networks with all board degrees four, output widths two and three, and rates tending to $\rho$ that pass all the following tests.

* Every nonzero assignment of board differences in $D$ on at most $b$ boards has a nonternary output.
* The ordinary theta test for attaching any **single output** to its full incident boards is tight.
* Deleting any **one or two boards** gives full ordinary theta in the joint residual test.
* The extra-zero multiplier test on every fixed-size incidence forest passes.

Yet every network has a nonzero missed assignment. The rates can even tend to $11/6<\rho$, which the global product bound forbids for valid encoders. These are controls for testing proposed proofs. No lower bound is claimed.

## Incidences

Start with $m=2n$ boards $L_i,R_i$ indexed modulo $n\ge4$. For offsets $j=1,2,3$ connect $L_i$ to $R_{i+j}$ using the $(j+1)$st form on both ends. For the first form take $p$ disjoint triples of the first $3p$ indices on each side separately, using identical consecutive partitions. Pair the remaining $L_i,R_i$ of the same index. Each output is the sum of the specified incidences.

The first two shifted matchings alone connect all boards by alternating steps. No pair shares two outputs. There are $k=4n-p$ letters, hence $k/m=2-p/(2n)$. Take $p=\lfloor 2n(2-\rho)\rfloor$ for the target, or $p=\lfloor n/3\rfloor$ for $11/6$.

Assign $(1,-1)$ to every left board and its negative to every right board. Both are in $D$. The first form vanishes and each shifted matching cancels. This is an explicit global collision.

## Forcing arbitrary finite support tests to pass

Use the bipartite incidence graph of boards and outputs. For a nonzero missed difference take **all incidences from the changed boards to every output that receives at least one nonternary contribution**. Each such output must touch at least two changed boards, since one nonternary value with all others zero cannot be ternary. Every changed board still has degree at least two. There is a cycle containing at most as many boards as changed inputs. Thus girth greater than $2b$ suffices.

For completeness a finite cover can achieve this girth. Give each incidence edge its own basis vector in a binary vector space. Lift vertices with a vector label and add that edge's vector on each traversal. A shortest cycle in the base cannot lift closed since it uses each of its edges once. A cycle in the cover projects to a nonbacktracking closed walk, so one of length at most the base girth would have to project to a shortest simple cycle. Taking a connected component therefore strictly increases the girth. The cover has a constant fiber size over the connected base. Repeat as necessary. All local row types, the rate and the left/right collision lift unchanged.

For the extra-zero test take any nonempty set of rows with nonzero multipliers in $S$. Include all their incident boards. If this incidence graph is a forest, some board is a leaf because every row has degree at least two. No form of $Q$ multiplied by a nonzero member of $S$ belongs to $A$. Hence there is no extra contribution at zero. This is only the first test in [MIXING](MIXING.md).

## Theta certificates

Single outputs reduce by reflecting the second axis to two copies of 22, two copies of 31 or three copies of 22. Symmetrize under inversion and all permutations of the incident boards. The verifier uses the [positive basis method](MIXING.md) with 65, 65 and 499 orbit weights respectively.

Two boards sharing a row share exactly one, of the same type at both ends. The same axis reflection on both boards interchanges rows 22 and 25 and rows 31 and 36. Thus only 22 with 22 and 31 with 31 need verification. Both attain the full ceiling by the [Gram correction](OVERLAPS.md#exact-positive-certificates-on-823543-positions), with 2,385 and 2,388 frequency orbits respectively.

To see that a single board must then be tight, suppose its graph had a better theta kernel. For a translation graph an optimal unit-diagonal positive semidefinite kernel supported on closed differences exists by the translation-invariant theta dual. Equivalently use $\vartheta(G)\vartheta(\bar G)=|V|$ for vertex-transitive graphs and take a translation-averaged primal on the complement. Tensor the improved kernel with the other board's kernel and its three unshared channel kernels. Push forward by adding the second board's contributions to the shared and unshared offsets. The diagonal remains one by joint local separation, and the row sum is the product of row sums. This would strictly improve the pair bound, a contradiction. Disjoint pairs use multiplicativity.

**Implication.** Local separation, these theta checks and arbitrarily large girth are jointly insufficient to certify a candidate or force a rate gap by themselves. The example does not establish compatibility of all larger residual graphs. A stronger test should detect its global collision or impose a new constraint that is forced in all valid networks.
