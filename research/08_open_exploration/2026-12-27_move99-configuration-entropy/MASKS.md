# Why two masks cannot test collective freedom

The [partition test](SPLITTING.md) permits a separate binary vector for each word. B59 already rules out inferring the count from initial contacts. Here even testing **every pair of masks** can miss a positive asymptotic entropy. This is also an obstruction to proving rigidity using only separate optimal Gram matrices. The [older jammed-core audit](../2026-12-23_move7b-s4-jammed-core-d6-packing/README.md) tested swaps around a fixed packing. We ask about swaps after a simultaneous reassignment inside the same boxes.

## The graph on alternatives

Let $B$ be a length-$d$ code of size $q\ge2$. Let $H$ be the confusability graph of the words $x+a$ for $x\in B$ and $a\in\{0,1\}^d$. The disjoint boxes indexed by $x$ are cliques. Any constant mask gives an independent transversal. Consequently in power $k$ the independence number is exactly $q^k$ by the product partition and the product transversal. Full simultaneous assignments on $B^k$ are in bijection with independent $q^k$-sets in $H^{\boxtimes k}$. Partial assignments on a subset of $B^k$ give the partial transversals.

Call a matrix separating here if it is real PSD, has unit diagonal, vanishes on distinct nonconfusable pairs, dominates $J/q$ in PSD order and has all off-diagonal absolute values strictly below one. By [the configuration profile](PROFILE.md#an-equivalent-test-using-regular-induced-graphs) such a matrix forces $C(H)=0$, including for partial transversals of root size $q$. The elementary matrix with entry one inside each box and zero elsewhere satisfies all but the strictness requirement.

## A complete criterion for two alternatives

Restrict to any two distinct masks $a,b$. Draw an arc $x\to y$ for distinct labels when $x+a$ and $y+b$ are confusable. The two-mask graph admits a separating matrix **if and only if every vertex lies on a directed cycle**.

* A legal choice of $a$ on a set and $b$ elsewhere is equivalent to the set being upward closed. If $x$ is on no cycle, its strict successors form such a set with or without $x$. This gives two independent transversals differing only at $x$.
* For any admissible Gram representation with vectors $v_z$, the sum of the vectors on any independent transversal is the same. Indeed write $v_z=q^{-1/2}e+w_z$ using $K-J/q\succeq0$ and a common unit direction $e$ orthogonal to all $w_z$. A transversal has squared sum norm $q$, already attained in direction $e$. Thus single-word alternatives in the preceding bullet have identical vectors.
* Conversely take the average $P$ of the identity permutation matrix and the permutations following one directed cycle per vertex, fixing the other labels in each permutation. Then
$$K=\begin{pmatrix}I&P\\P^\top&I\end{pmatrix}$$
has the required support and unit diagonal. It is PSD by contraction, with eigenvalue two on constants. Subtracting $J/q$ kills just that constant direction. Every entry of $P$ is strictly below one since each label both stays and moves in the average.

The same criterion applies to masks differing in many coordinates. For one axis this couples the two phases by a circulation, without assuming a spectral gap for a seven-step matching operator. In particular strong connectivity is sufficient for each individual test.

## Failure of simultaneous separation in three coordinates

Use orbit 467 of the [33-word cube catalog](../../../search/upper/c7_cube_33_orbits.txt), ordering words by ordinary lexicographic order. The [verifier](checks/masks.py) checks every nonzero difference in $\{-1,0,1\}^3$ up to reversal. All thirteen directed graphs are strongly connected. Thus every pair of masks allows only the two constant choices, and admits a separating matrix. Moreover only constant masks occur if movement is confined to any two of the three axes, using the catalog for completeness of this latter count.

Nevertheless label the eight masks by the integers 0 through 7 in ordinary binary order. Start with this assignment in word order:

```text
000400000000600006265111016000000
```

In the three **zero-based** positions 4, 8, 12 independently permit the additional digits 4, 4, 7 respectively. All eight assignments are valid. This certificate checks directly without any enumeration assumption. In particular the Gram vectors must coincide at each of the three pairs.

There is a stronger obstruction. For each box connect two masks if some valid transversal can change from one to the other at that word alone. Although the witnessing transversals can differ, equality of Gram vectors is transitive. The verifier finds a connected graph on all eight masks **in every box** of 467. Hence the only possible saturated Gram matrix on the full alphabet is the elementary box matrix. Indeed all vectors in each box coincide and the constant-mask transversals force orthogonality between boxes.

| Base orbit | Assignments using one axis, by bit 1, 2, 4 | Using pairs 3, 5, 6 | All three | Boxes with connected switch graph | Largest product of simultaneous list sizes |
|---|---|---|---:|---:|---:|
| 467 | 2, 2, 2 | 4, 4, 4 | 5638 | 33 | 8 |
| 928 | 3, 8, 3 | 24, 9, 24 | 845 | 1 | 8 |

The search intersects all signed permutations and translations of the catalog with the union of boxes. It verifies every reported transversal directly. For the last column, fix one transversal, collect all legal single-word alternatives and maximize the product over subsets compatible across boxes. Every simultaneous list system contains a transversal, so this covers them all **conditional on catalog completeness**. The positive witnesses and the collapse at 467 use only the directly verified subsets. The different single-word witnesses cannot be assumed simultaneous.

The [367-word bundle](../../../external/c7_proof_bundle/certificates/witness_k5_367.json) also separates sequential from simultaneous movement. All five one-axis graphs are strongly connected. Yet replacing word 289, $(5,3,1,3,4)$, by $(5,3,2,3,5)$ works. Five signed directions up to reversal fail strong connectivity, all of weight two. This refines the [earlier one-swap survey](../2026-12-23_move7b-s4-jammed-core-d6-packing/README.md) using the actual binary masks. On products, even the persistent single-axis locking in [B59](ACTIVATION.md) does not justify a claim about full block assignments.

## Exact collision equality tensorizes for the box graph

For each label $x$ take a nonempty list $L_x$ of vertices from its box. Require that all choices from different lists are nonconfusable. Define
$$
s(H)=\frac1q\log\max\prod_x |L_x|.
$$
More generally this definition applies to any graph with a specified partition into $q$ cliques admitting an independent transversal. For every $k$,
$$
\max_{p:\ E(p)=q^{-k}} H(p)=k(\log q+s(H))
$$
for laws on $H^{\boxtimes k}$, using [closed confusability](PROFILE.md).

**Proof.** The label distribution on the $q^k$ boxes has collision probability at least $q^{-k}$, and equality in the displayed constraint forces uniform labels and no confusable pairs between supports of different labels. Write the supported lists as $A_z$ for label strings $z$. In a line varying only label $j$, their projections to coordinate $j$ form $q$ mutually separated lists. Indeed, in all other positions the corresponding choices lie in the same cliques. Average $\log |A_z|\le\sum_j\log|\pi_j A_z|$ over uniform labels and apply the one-letter bound on each line. The conditional entropy is at most $ks(H)$. Uniform choices within optimal lists, independently over coordinates, attain equality.

For a full array with $k$ blocks, one can independently choose an output for every string $z$ from $\prod_j L_{z_j}$. This gives $\exp(kq^k s(H))$ different independent transversals. In particular orbit 467 has at least $\log 8/33$ nats per word per three-coordinate block in every power. Every fixed **two-mask** restriction instead has vanishing normalized entropy by the two-mask test. This gap persists despite the absence of any elementary movement at the original 467 packing. The pentagon diagonal and nonlinear optimal pentagon fourth power have a separating matrix on all masks by restricting their physical product kernel, so these positive examples do not transfer there.

## The remaining asymptotic distinction

For full transversals, let $a_k=\log N_k(q^k)/(kq^k)$ for $H$. Then
$$
s(H)\le \lim_k a_k=\inf_k a_k\le C(H).
$$
Indeed $(k+l)a_{k+l}\le k a_k+l a_l$: project a full assignment onto the first $k$ outputs for each fixed suffix of input labels, then onto the last $l$ outputs for each fixed prefix. Each projection is valid by the clique argument, and together they recover the assignment. For the cube example the upper bound $a_1=\log(5638)/33$ is much larger than $s(H)$. Neither this projection nor the exact collision proof controls a partial transversal missing every full line. A single checksum costs only a factor $q$ and removes all full lines.

For the original heptagon, on $kd$ coordinates both full and near-rate partial transversals are actual codes. Hence for every $B$
$$
\frac{s(H)}d \le \frac{C(H)}d \le
z+f(\min(z/b,v_*)),\qquad z=\log T-\frac{\log q}d,
$$
by [the count at prescribed deficit](SPLITTING.md#counting-at-a-prescribed-deficit). The three-coordinate examples have positive deficit. No rate conclusion follows from their positive entropy alone. The open question is how much the partial-transversal count can exceed the simultaneous list entropy, especially for bases of small deficit.

## Private cells after a joint move

Assume Lovász equality and take the state $D$ of [M99.10](SPLITTING.md#a-necessary-condition-at-the-lovász-rate) for fixed $0<\tau<1/2$. Delete any $\delta m$ words from its $m$ words, leaving $U$, and use any $r$ untouched axes $J$ in the range of that theorem. Consider **any** valid assignment $a_x$ on $U$. Inside the fixed union of the disjoint boxes $x+\{0,1\}^J$, call a cell private if it is confusable with exactly one of the assigned words. Here masks are zero outside $J$ and we count closed confusability.

Every cell is confusable with its own box's assigned word, and the assigned words themselves are private. Thus
$$
W=\#\{\text{private cells}\}-|U|
$$
counts precisely the pairs $(x,b)$ with $b\ne a_x$ for which changing just $x+a_x$ to $x+b$ is legal. For any **common target** $b$, every subset of these changes is compatible. Changed words are translates of distinct original words, while all interactions with unchanged words are safe by the individual tests. Some target therefore gives at least $W/2^r$ independent switches. Applying M99.10 to the retained and deleted parts, omitting any empty part, gives
$$
\frac{W\log 2}{2^r}\le\log F_J(U)\le m[A h(\delta)+3\tau r],
\qquad A=1+\frac{2\log(1/\tau)+\log2}{-\log u}.
$$
This holds simultaneously over deletions, blocks and assignments at the **same** state. The starting code need not itself be that state.

For example take $\tau=10^{-4}$, $r=3$, $\delta\le10^{-6}$. Then $\Delta(D)\le3\cdot10^{-8}$ and fewer than $n/10000$ axes are set aside. Since $A<34$ and $h(\delta)\le15\cdot10^{-6}$, [rational bounds](checks/profile.py) give
$$
W < m/60.
$$
In contrast, on a whole three-axis factor of a product of copies of 467, the explicit assignment above repeated in every fiber gives $W/m\ge3/33$ without deletion. Distinct fibers are separated outside the block. This tests the counting step at a lower rate. On an optimal pentagon product a single legal change would force identical vectors in a separating representation, so $W=0$ without deletion.

**Original geometric question, superseded by [B61](GRIDS.md).** For every sufficiently long heptagon code satisfying the displayed deficit bound and every allowed set of reserved axes, can one find a deletion, untouched triple and valid assignment exposing at least $m/60$ extra private cells? A yes would contradict equality. The numerical test is one sufficient target within a family. A proof has to account for cells covered from other boxes even after reassignment. A gap of three in any original coordinate prevents interaction under all binary masks on that coordinate, whereas a gap of two requires specific opposing bits if the coordinate is moved. A count based only on separate pairs of masks misses the effect at 467.
