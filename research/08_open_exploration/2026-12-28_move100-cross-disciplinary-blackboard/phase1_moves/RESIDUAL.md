# A rate gap for affine pair encoders

[Setup](MELODY.md#what-can-be-shared-between-phrases) · [Earlier deletion rule](../phase3_audit/G54.md) · [Integer verifier](../checks/residual.py) · [Physical extension](SIX_QUOTIENTS.md)

B116 froze the exterior of a region. We now keep it variable and replace the outputs touching a deleted board by their joint graph of confusable offsets. No cycle assumption is needed.

## Statement

Write $T=\vartheta(C_7)$, $t=T^3/7$ and $\rho=\log_T(49/t)=3\log_T7-3$. Let $m>0$ full input boards have closed differences
$$D=\{(a,b)\in\mathbb F_7^2:|a|\le2,\ |a|+|b|\le3\}$$
with Lee absolute values. An encoder appends $k$ affine letters. Validity means every nonzero difference in $D^m$ has an output outside $J=\{0,\pm1\}$. The degree of an input counts rows with a nonzero coefficient pair there. The width of a row counts inputs it uses.

**Theorem.** Let $N$ count boards of degree at most three. With arbitrary row widths,
$$k\ge \rho m+0.114 N.$$
If every row has width at most two, including repetitions, unary rows and constants, then
$$\boxed{k>1.8923m}.$$
Thus the full affine pair model cannot attain the required $\rho\approx1.867769507$. With arbitrary affine widths a target sequence has $N=o(m)$ and total incidence count at least $4m-o(m)$. The sum over rows of $(\mathrm{width}-2)_+$ is at least $(4-2\rho)m-o(m)$.

## Exact elimination

For one input write its $d$ incident outputs as $Px+z$ with $z$ a function of the other boards. Set $W=P(D)+J^d$. An exterior difference lifts to ternary values precisely when the offset difference belongs to $W$, by symmetry of $D$. Consequently replacing the $d$ letters by one symbol $z$ in the translation graph of closed differences $W$ leaves an independent code on all remaining boards. Any confusable exterior pair has a lift with the removed inputs confusable, and the exterior pair was already distinct. For several deleted boards with disjoint incident row sets these choices are independent.

No degree below two is valid. Every locally separating pair covers all 49 offsets, so delete both letters altogether. This is checked on the 12 unordered separating pairs up to sign.

At degree three a sufficient test to replace the three letters by one physical letter is
$$\{z:u\cdot z\in J\}\subseteq W\qquad (u\ne0).$$
Append $u\cdot z$ in place of the triple. Exterior functions remain affine. G54 discarded entire lists. A separate review suggested retaining an individual row. Allowing a linear combination is stronger.

The checker uses 24 forms up to sign, all 2,600 multisets of three and 171 choices of $u$ up to sign. Signs on the original outputs reflect $W$ and $u$ together. Of the 916 locally separating triples the counts are

| Minimum support of $u$ | Triples |
|---|---:|
| 1 | 560 |
| 2 | 277 |
| 3 | 77 |
| No such $u$ | 2 |

The exceptions are $((2,1),(2,2),(2,4))$ and $((2,3),(2,5),(2,6))$. Reflect the second input coordinate and reverse the row order to interchange them.

## The two exceptions

Two exceptional boards cannot share any row in a valid encoder. Normalize both by input reflection. For $r=1,2,3$ common rows take all permutations of both triples, placing the common rows first. Reflect outputs to normalize the first board and the unshared rows. Reversing the second input makes the first relative sign positive. For every remaining sign pattern the checker finds two nonzero differences in $D$, ternary on the unshared rows, whose signed sums on the common rows are all ternary. All other inputs are held fixed. This proof allows wider rows.

For an exceptional board $|W|=299$. The checker gives a translation kernel with diagonal $a=1000100$, weights $y_i/2$ on opposite nonzero pairs in $W$ and zero elsewhere. The 149 integer coefficients follow lexicographic order of the lesser sign representatives. Every eigenvalue
$$a+\sum_i y_i\cos(2\pi k\cdot w_i/7)$$
is positive. The least certified lower bound is $92980295930/10^9$, using the disjoint cubic root brackets of [MIXING](MIXING.md). Coefficients may be signed. Normalizing the diagonal to one and taking the constant direction as handle gives
$$\vartheta(W)\le343a/(a+\sum_i y_i)=343034300/101247049<3.389.$$

## Counting the loss

Repeatedly delete degree-two boards or replace eligible degree-three triples as above. Each move deletes one input and two outputs, spending $2-\rho>0.114$ of the slack $k-\rho m$. Degrees never increase since only a board losing an incidence can gain one. At termination all remaining degree-three boards are exceptional and have disjoint row sets. For $r$ such boards and current parameters $m',k'$, simultaneous replacement gives
$$49^{m'-r}\le t^{m'-r}T^{k'-3r}(3.389)^r.$$
Thus $k'-\rho m'\ge(3-\rho-\log_T3.389)r\ge0.114r$. Every originally counted board is either deleted or exceptional at the end. This proves the first assertion. All numerical inequalities use integer powers in the verifier.

For width at most two, first peel degree-two boards only. This preserves $4m-2k$ and the width bound. On the remainder the degree sum is at most twice the remaining letter count and the minimum degree is at least three when nonempty. Hence its cubic count is at least the original $4m-2k$. Apply the arbitrary-width result to this remainder and add back the nonnegative slack spent in peeling. We obtain
$$k-\rho m\ge0.114(4m-2k),\qquad k/m\ge(\rho+0.456)/1.228>1.8923.$$

## Scope

The same argument can leave a protected set of inputs alone if additional arbitrary output letters read only those inputs. Count these letters in $k$ and never delete a protected board. In the width-two argument the cubic count outside the protected set loses at most four per protected board by the same degree sum. A sublinear protected set therefore leaves the asymptotic gap intact. For a dense nonlinear repair a lifted pair could be distinguished by the repair even when its exterior representatives were not. The argument does not transfer automatically.

## Why degree four differs

Take $P$ with rows $(2,1),(2,2),(2,4),(1,1)$. This residual graph has theta **equal** to $tT^4/49$. Push the product of the normalized board and four channel kernels through $(x,j)\mapsto Px+j$ by summing over preimages. Its diagonal is one by local separation. Its row sum is $(49/t)(7/T)^4$. Its spectrum is positive exactly on
$$\{k\in S^4:P^\top k\in A\}$$
using [the board spectrum](MIXING.md). Thus the constant handle gives the claimed upper bound. The [Wick verifier](../checks/residual_four.py) establishes attainment. There are 104 nonzero sign representatives in this spectrum. On the origin and the complement there are 1,097 candidate columns. The [stored basis](../checks/residual_four.txt) gives 684 strictly positive weights by the rounded inverse bound, including normalization and every nonzero moment equation on $W$. The resulting translation primal pairs with the kernel only at zero in frequency space and on the diagonal in position space, proving equality. The example does not provide a global encoder.

## G57 boundary review

[Gemini's assignment](../G57.md) concerned the earlier method of freezing outside inputs. Two controls survive direct checking. Exits $(0,2),(2,1)$ already separate the board. Even with nontrivial remaining differences a cycle can pass the frozen test at any length. Use exits $(2,1),(2,-1)$, leaving just $x_i=(0,s_i)$ for $s_i\in J$. On edge $i$ use $(0,2\epsilon_i)$ on the source and $(1,-2)$ on its successor. A ternary value requires $s_{i+1}=\epsilon_i s_i$, since $2(\epsilon_i s_i-s_{i+1})$ is ternary only at zero. One negative sign around the cycle forces every $s_i=0$. This tests the frozen exterior only.

The review's claim that four separating pairs among four incidences require two identical copies of **each** of two forms fails for $(0,2),(0,2),(2,1),(2,3)$. Each copy of the first form separates with both of the others. We do not rely on the proposed global propagation of private claims. The rate proof above works without it.
