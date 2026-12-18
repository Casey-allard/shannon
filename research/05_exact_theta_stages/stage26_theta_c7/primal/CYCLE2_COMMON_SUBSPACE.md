# A matching obstruction for the common-subspace construction

Base revision `148ebd4aa26525532e29b6c2f797df23f8fcdcbe`. This tests the centered linear subspace proposal in [Option 4B](../integration/CYCLE2_BLACKBOARD.md). A witness with 1,198 words in dimension six or 12,721 words in dimension eight improves both the dimension-340 project bound and the reported Ahmed dimension-700 bound. No such witness was obtained here.

## The centered union theorem

Let distinct independent linear subspaces \(U_1,\ldots,U_K\) of \(\mathbb F_7^d\) have dimension \(k\), contain the same \((k-1)\)-dimensional subspace \(C_0\), and satisfy \(K\ge2\). Write \(D=\{-1,0,1\}^d\). If \(7^{k+1}>\vartheta(C_7)^d\), every independent set \(I\subseteq\bigcup_i U_i\) satisfies
\[
 |I|\le(1+5K)|C_0|.
\]

For each pair, \(W=U_i+U_j\) has dimension \(k+1\). If \(W\cap D=\{0\}\), then \(W\) is independent and has size larger than the Lovász bound, a contradiction. Choose \(0\ne z=u-v\in W\cap D\) with \(u\in U_i\) and \(v\in U_j\). Both residues modulo \(C_0\) are nonzero because otherwise one of the two independent subspaces contains \(z\). The pairs \((u+c,v+c)\) and \((-u+c,-v+c)\), for \(c\in C_0\), give \(2|C_0|\) disjoint edges between the two subspaces outside their intersection. Their endpoints are distinct since nonzero residues in characteristic seven differ from their negatives. Thus the numbers \(b_i=|(U_i\setminus C_0)\setminus I|\) satisfy \(b_i+b_j\ge2|C_0|\). Summation yields \(\sum b_i\ge K|C_0|\). The union has \((1+6K)|C_0|\) words, which proves the inequality.

Taking \(\vartheta(C_7)<10/3\) gives \(7^4>(10/3)^6\) and \(7^5>(10/3)^8\). In dimension six with \(k=3\), four or fewer centered subspaces give at most 1,029 words. In dimension eight with \(k=4\), seven or fewer give at most 12,348. The single-subspace sizes are 343 and 2,401. These inequalities allow arbitrary nonlinear subsets, including partial occupancy of cosets.

## Exhaustive finite test for five centered subspaces in dimension six

Fix one of the eight two-dimensional common planes in the verifier. They were selected by a seeded pilot run (Python seed 20261210). Each three-dimensional extension is one line in \(\mathbb F_7^6/C_0=\mathbb F_7^4\). The 400 projective directions list every such extension once. An extension is independent precisely when its six nonzero quotient residues miss the projection of \(D\) and \(C_0\cap D=\{0\}\).

Five distinct extensions supply 31 cosets. If the induced quotient graph contains a matching of seven edges between nonzero cosets, each quotient edge lifts to a matching of 49 physical edges by translation in \(C_0\). Every independent subset then has at most \((31-7)49=1,176<1,198\) words.

The verifier first prunes pairs of extensions whose matchings, together with a disjoint pair, supply seven edges. It enumerates every surviving five-element family in increasing order. For each it constructs seven vertex-disjoint quotient edges and verifies the projected ternary differences. A failed greedy matching would leave a family unresolved.

| Common plane in verifier order | Independent extensions | Five-extension families | Families requiring the final matching check |
| ---: | ---: | ---: | ---: |
| 1 | 138 | 387,610,812 | 704 |
| 2 | 151 | 611,860,305 | 672 |
| 3 | 141 | 432,295,143 | 1,002 |
| 4 | 138 | 387,610,812 | 1,357 |
| 5 | 138 | 387,610,812 | 798 |
| 6 | 153 | 654,045,930 | 2,822 |
| 7 | 149 | 571,880,029 | 290 |
| 8 | 136 | 359,933,112 | 734 |
| **Total** | | **3,792,846,955** | **8,379** |

Every final check succeeded. The totals count five-extension choices for these eight fixed planes. The conclusion holds for all independent subsets of their unions. Common planes outside this list, translated subspaces, larger families and other constructions remain open. For a prospective five-extension centered construction, search for a quotient family with maximum matching at most six before optimizing vertex occupancy.

Run the following from the repository root with standard Python. [Verifier](verify_common_subspace.py)

```sh
env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/verify_common_subspace.py
```
