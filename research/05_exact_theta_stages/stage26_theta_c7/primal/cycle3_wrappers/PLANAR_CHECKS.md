# Linear packings inside a seven-way checksum

The largest possible linear code with fixed zero sum in seven physical uses has exactly $7^4=2401$ words. Up to coordinate permutation and equivalent choices of check equations, there are four such codes. This gives a finite set of structured starting points for the two-layer nonlinear problem.

Indeed a four-dimensional kernel inside the sum-zero hyperplane has a parity matrix with first row all ones. Its other two rows specify seven points $p_i\in\mathbb F_7^2$. A confusable difference has entries $0,+1,-1$. Its nonzero positive and negative supports must either have equal size $k\le3$, or all seven entries must have the same sign. It follows that the kernel is independent exactly when all $k$-element subsets have different sums for each $k=1,2,3$, and $\sum_i p_i\ne0$. In the subset-sum criterion unequal sets with a common element cancel to a smaller balanced difference. Conversely any forbidden balanced difference gives two equal subset sums.

The planar points have full affine span since the parity matrix has rank three. Choose any ordered noncollinear triple and send it by an affine change of basis to $0,(0,1),(1,0)$. The affine change merely replaces the additional parity equations by equivalent ones combined with the first. Sorted point sets remove the choice of physical coordinate ordering. Beginning with this triple, the verifier extends a set by one point only when its pair sums and triple sums stay distinct. At seven points it checks the total. For each survivor, reanchoring at every ordered noncollinear triple and taking the least sorted image gives a canonical representative.

| Canonical points, encoded by $7x+y$ | Anchored sets |
|---|---:|
| 0, 1, 2, 7, 10, 19, 31 | 186 |
| 0, 1, 2, 4, 7, 14, 29 | 174 |
| 0, 1, 2, 4, 7, 15, 29 | 174 |
| 0, 1, 2, 4, 7, 15, 31 | 60 |

The four classes account for all 594 anchored candidates. The independent direct check applies each parity matrix to all 2186 nonzero ternary difference strings. Rank three gives 2401 physical words per kernel. A higher linear dimension would give at least $7^5$ words, exceeding the fixed-sum layer upper bound. [Reproducible planar enumeration](check_planar.py) · [Upper bound on the full checksum layer](SUM_LAYERS.md)

For a nonlinear extension, take a three-dimensional subcode of one of these kernels. There are $(7^4-1)/(7-1)=400$ such choices per parent. A translate carries 343 words. Twelve pairwise nonconfusable translates in two sum layers at distance three would give 4116 words and exceed the unrestricted lower-bound target. Eleven would give 3773 words, exceeding the archived 3686-word seven-coordinate finite construction. Testing conflicts between translates requires only the images of the ternary differences under the quotient map.

The quotient test is now complete for these 1,600 subspaces. The largest union in sums 0 and 3 has ten full cosets, giving a 3,430-word code with an injective projection on any six coordinates. The five successful subspaces also exclude eleven cosets after admitting a third sum. [Exact classification, physical witness and replays](COSET_PACKING.md)
