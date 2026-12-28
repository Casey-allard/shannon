# Long odd cycles on real words after deleting a vanishing edge fraction

[The abstract translations](LIFTS.md) mix too rapidly on an entire letter slice. Here an auxiliary label is shared across the tested axes but the averaging acts **inside** fibers with identical exterior. This keeps all exterior correlations from [SPECTRUM](SPECTRUM.md). [Move 97](../2026-12-27_move97-localized-extraction/EXPANSION.md#a-construction-that-defeats-the-proposed-margin) hid a large expansion in a small component. Here the large-odd-girth graphs involve essentially all vertices of their slices. The cost is in the **number of pairs** one must omit.

## Statement

Assume $\Theta(C_7)=T$. Fix $0<\xi<1$. There are physical codes of size $M=T^n e^{-o(k)}$ with $k\to\infty$ and $k=o(n)$, and full exterior-first assignments on a prefix of length $k$, with these properties on $\xi k-o(k)$ axes.

* Deleting at most $M((94/49)^j-1)/2$ edges **in total** across those axes removes every odd cycle of length through $L=\Omega(k)$ in the specified triples $A_i=\{0,2,4\}$. Here $j=\lfloor\xi k\rfloor$. The deletion count includes only edges inside these three-letter induced graphs.
* On each tested axis the fraction of edges removed from its triple graph is at most $e^{-\Omega(k)}$. Every letter pair on each such axis still has a simultaneous PSD certificate with total row error $o(M)$ per axis, supported on surviving edges. The surviving matrices satisfy the physical spectral tests. They can be chosen with exponentially small off-diagonal entries.

Thus even physical graphs with all the stated matrix properties need not have short odd cycles if one measures exceptions as an exponentially small **fraction** of their edges. This does **not** refute the original prediction with $Mk e^{o(k)}$ exceptions. The exponent per $k$ in this result can be made arbitrarily small by choosing a small fixed $\xi$. It cannot be sent to zero in that argument while preserving a fixed positive fraction of tested axes.

## Words and auxiliary labels

Use independent product factors, maximum codes $B$ of length $j$, $H$ of length $k-j$ and $F$ of exterior length $m\gg k$ chosen by the [slow diagonal argument](SUFFIX.md). Each deficit is $o(k)$. Restrict $H$ to a power of two $N$ between $|H|/2$ and $|H|$, identify these words with $\mathbb Z_N$, and call their index the label. Thus $\log N=\Theta(k)$. The words are $(x,z,f)\in B\times\mathbb Z_N\times F$ with $z$ encoded by its actual word of $H$. Distinct exterior words are separated, distinct labels are separated, and the log deficit is still $o(k)$.

By component balance with uniform weights on $B$, on all but $o(k)$ of its $j$ sites the seven letter slices have sizes $|B|/7+o(|B|)$ with a uniform vanishing relative error. Use those sites as the tested axes.

Split the label into $z=(z_1,z_2)$ in two cyclic groups of power-of-two orders $N_1,N_2$ with $N_1N_2=N$ and exponents as equal as possible. In each group choose symmetric step sets $S_{i,l}$ for each tested site $i$ and group $l=1,2$, disjoint across sites within each group. The following refinements to the [translation construction](LIFTS.md) and to the deletion estimate come from independent review.

Set $D_l=\lceil20000\log N_l\rceil$, require size $2D_l$, no zero step, nonconstant eigenvalues of absolute value at most $0.02$, and no odd return of length through $L=\lfloor0.01\log\min(N_1,N_2)\rfloor$. Collisions across sites cost $O(k^2 D_l^2/N_l)$, and each spectral failure costs at most $2N_l^{-3}$ by the same Hoeffding estimate. Count **multisets** of signed steps since each group is abelian. Through length $L$ there are at most $\binom{2D_l+L}{L}\le N_l^{0.17}$ eventually, by $\binom ab\le(ea/b)^b$ and monotonicity in the length. Each odd multiset has an odd coefficient, hence invertible modulo $N_l$, so its return costs $1/N_l$. The union bound over all sites tends to zero.

## Assignment and the parity of projected walks

Assign pairs with different exteriors to the exterior. For fixed exterior and **different** labels, use the following two disjoint rules whenever $x_i,y_i$ are separated.

1. For the two pairs $\{0,4\},\{2,4\}$ use site $i$ when $z_1$ agrees and the second label difference lies in $S_{i,2}$.
2. For all other separated letter pairs, including $\{0,2\}$, use site $i$ when the first label difference lies in $S_{i,1}$, with no restriction on the second.

Disjointness makes the site unique. Assign remaining different-label pairs in the label coordinates.

For the same exterior and same label choose any separation that is outside the tested sites or uses letters other than the unordered pair $\{0,2\}$ at its site, whenever possible. If impossible assign any separation and mark this edge for deletion.

At a fixed base word $x$, any partner $y$ on a marked edge has $y_i\in\{x_i-1,x_i,x_i+1\}$ except that at tested sites with $x_i=0$ or $2$ we also permit the other letter of that pair. Either way all allowed letters lie in a union of two cycle edges since the extra letter is at distance two. Thus the candidates lie in $2^j$ products of cliques, each containing at most one base word. One candidate is $x$ itself. This already gives the weaker base two.

For the sharper bound let $u_i=e_{i-1}+e_i$ except that from $u_1$ subtract $(2/7)(1,1,-1,1,-1,1,-1)$. Let $S$ exchange basis positions 0 and 1. The Gram matrix of these vectors is $P_*=2I+A-(4/7)e_1 e_1^\top$ with $A$ cycle adjacency. The matrix $\langle u_a,S u_b\rangle$ is $P_*-(e_0-e_2)(e_0-e_2)^\top$, entrywise nonnegative and at least one on equal and adjacent letters and the chord $\{0,2\}$. For $U=\sum_{x\in B}\bigotimes_i u_{x_i}$ the number of ordered marked pairs **including the diagonal** is bounded by
$$
 \langle U,S^{\otimes j} U\rangle\le\|U\|^2
 =\sum_{x\in B}\prod_i (2-(4/7)\mathbf1_{x_i=1}),
$$
using code orthogonality. Rotate each coordinate of $B$ independently by a uniform shift before the construction. The mean right side is $|B|(94/49)^j$. Choose rotations attaining at most the mean. The criterion for the tested sites and all slice size estimates are rotation invariant. Subtract the diagonal, divide by two and sum over labels and exteriors.

In the remaining triple graph, the edges incident to letter 4 leave $z_1$ unchanged. The other edges change $z_1$ by a step from $S_{i,1}$. On a closed walk the number of edges incident to 4 is even. Therefore an odd cycle of length at most $L$ would give a nonempty odd return of length at most $L$ in $S_{i,1}$, impossible.

For each tested site the edges of type 1 alone number at least a constant times $M D_2 |B|$ by equal slice sizes. Even the **total** deletion budget divided by this count is $e^{-\Omega(k)}$ since $\log |B|=j\log T-o(k)$ and $T>2$.

## A common matrix on all seven slices

Fix one tested site and a single exterior. In every letter slice of $B$ retain the same number $l=(1-o(1))|B|/7$ of base words, independently of the label. Those left out get identity rows in the full matrix. Use identity on each diagonal letter block. Between retained separated slices use $R_{ab}$ times the tensor product of the $l$-point uniform averaging matrix with the following label operator, writing $Q_1,Q_2$ for the normalized step operators and $J_2/N_2$ for uniform averaging on the second group.
$$
 \begin{cases}
 I_{N_1}\otimes Q_2 &\text{for type 1},\\
 Q_1\otimes(J_2/N_2) &\text{for type 2}.
 \end{cases}
$$
All other blocks are zero. The support is assigned, the diagonal is one and the target row sums hold exactly on the retained words. Every off-diagonal entry is bounded by $1/l$. It remains to check positivity.

On the orthogonal complement of the constant base mode within each slice we have identity. On constant base modes diagonalize the two label operators together.

* Both frequencies zero give $R\succeq0$.
* A nonconstant second frequency kills type 2, and the two type 1 weights are multiplied by a factor of magnitude at most $0.02$.
* A nonconstant first frequency with constant second frequency gives type 2 weights multiplied by a factor of magnitude at most $0.02$. The unperturbed type 1 matrix is identity plus the path through letter 4 with weights $s=R_{03}$ and $r=R_{02}$. Its least eigenvalue is $1-\sqrt{r^2+s^2}>0$ since $s=1-r^2$ and $0<r<1$. The perturbation norm is at most $0.02(T-1)<1-\sqrt{r^2+s^2}$ by absolute row sums and [the arithmetic checks](checks/balls.py).

Taking the direct sum across exteriors proves the claim with total deviation $o(M)$ per tested axis. The many identical exterior fibers also explain the singular-value multiplicities in [SPECTRUM](SPECTRUM.md). The graphs agree with the full assignment on every edge used by the matrices even after deletion.

## The remaining cost

For each fixed exterior and label there are necessarily many marked edges. Partition the tested letters into $\{0,1,2\},\{3,4\},\{5,6\}$ and fix the untested base letters. Inside each cell all distinct base words are joined by marked edges. There are at most $3^j(7/3)^{o(k)}$ cells. Cauchy–Schwarz gives at least
$$
 \frac M2\left((T/3)^j e^{-o(k)}-1\right)
$$
marked edges overall. In fact the cell index of a uniform base word has entropy at most $jH(3/7,2/7,2/7)+o(k)$ by marginal uniformity and subadditivity. Its collision probability is at least the exponential of minus that entropy by Jensen, improving the base $T/3$ to $T\,3^{3/7}2^{4/7}/7$.

Each marked edge would immediately complete a triangle on **any** permitted axis for that edge if restored while keeping the type 1 edges. Choose a word with letter 4 in that slice, unchanged first label component, and second label displaced by any step in $S_{i,2}$. It is a common assigned neighbor of both endpoints. Thus the omitted edges in this construction are exponentially more numerous than the allowed exceptions for every fixed $\xi>0$. The large-odd-girth part has all the required transports but cannot by itself cover the pairs inside a common label. A contradiction based on bounded odd cycles must exploit this global coverage or some other hypothesis absent after the deletion.
