# Exactly 26 quiet words in three uses at weight 9/16

Let $q_3(a)$ denote the largest three-use heptagon code whose load is at most one at every observer. At $a=9/16$ the exact finite maximum is

$$q_3(9/16)=26.$$

A 26-word code attains the bound. Two exhaustive slice searches exclude every 27-word code. Since deleting words only decreases the observer readings, this also excludes larger codes. The fixed-weight formula gives $Q(9/16)=\min(\Theta(C_7),56/17)\ge\sqrt{10}$ from the ordinary ten-word square, while $26^{1/3}<\sqrt{10}$. The entire family of feasible three-use codes remains unchanged on the weight interval $(0.556693095\ldots,0.565197717\ldots]$, with endpoints specified by their defining polynomials. [Weight interval proof](CUBE_WEIGHT_INTERVAL.md) · [Fixed-weight capacity theorem](../cycle5_collective/README.md)

## A physical 26-word witness

Encode $(x,y,z)$ by $49x+7y+z$. Take the following labels.

```
7 23 39 60 83 107 111 120 123 135 140 144 203
207 219 223 228 231 240 243 303 306 315 319 331 336
```

Using denominator $16^3=4096$, a visible word at Hamming distance $h$ contributes $9^h16^{3-h}$. At every one of the 26 occupied points the load numerator is exactly 4096. At every other point it is at most 4050. This checks all 343 observers directly.

The witness has no nonzero additive translation period. In fact a quiet cube code with any such period has at most 21 words. Across the 57 one-dimensional translation subgroups, the respective maxima are zero for 13 directions, 14 for eight, and 21 for 36. Three complete orbits in direction $(0,1,2)$ attain 21. [Translation-period census](check_periodic.py)

## Why adjacent pairs of slices cannot both have nine words

Write $S_i$ for the set of square projections in first-coordinate slice $i$, with $i$ read modulo seven. Quietness implies physical independence. Consequently $S_i$ and $S_{i+1}$ are disjoint and their union is an independent set in the strong heptagon square, whose independence number is ten. For a square set $S$, let $A(S)$ be the vector of its 49 observer loads with denominator $16^2$. At the two observer slices of a consecutive pair $S,T$, their contributions have numerators $16A(S)+9A(T)$ and $9A(S)+16A(T)$. Remaining slices can only increase these readings.

Enumerate square row masks with no consecutive occupied sites. Adjacent row masks must avoid the preceding row and its one-step horizontal shifts, including at the cyclic closure. There are 980 independent sets of size ten in three physical symmetry classes, and 81,095 sets of size nine in 219 classes. For each ten-word representative, test every assignment of its words to the two slices. In each class the least possible greatest numerator on the two observer slices is **4,329**, already larger than 4,096. Thus each adjacent sum is at most nine.

For nine-word representatives, retain every assignment passing both slice tests. Take all 392 coordinate permutations, reflections and translations of the square to record every possible outer slice for each middle slice. Up to symmetry of the middle, 316 ordered outer-slice pairs remain across all middle sizes. Every pair fails the center constraint

$$9A(S_{i-1})+16A(S_i)+9A(S_{i+1})\le4096$$

in at least one square position. Hence consecutive adjacent sums cannot both equal nine. The seven-cycle has at most three nonconsecutive edges of this kind. Summing the seven adjacent sums gives $2|C|\le 3\cdot9+4\cdot8=59$, so $|C|\le29$.

## Exhausting both types of 27-word code

If an adjacent pair of slices contains nine words, rotate it to the first pair. Its seven cyclic adjacent sums total $2\cdot27=54$, each is at most nine, and the preceding argument excludes consecutive nines. Since the cycle length is odd, the alternating sum of these seven counts gives twice the size of the first slice, determining the entire size sequence. The 219 square orbits admit 88 assignments of the nine words to two slices consistent with their own loads. Matching the assignments to the size sequences gives 7,272 starts. For each start, the verifier enumerates the later slices in order, discarding a partial set only if adding further words cannot complete the required slice or an observer already exceeds 4,096. It checks all 343 observers, including across the cyclic closure. There are 708,749 complete-slice states and zero seven-slice completions. [Nine-word adjacent-pair check](check_nine_anchor.py) · [Integer extension search](extend_cube_slices.cpp)

If every adjacent sum is at most eight, its seven deficits from eight sum to $56-54=2$. Listing the positions of these two units and solving for the slice sizes leaves four sequences up to cyclic rotations and reflection. A largest slice has four or five words. There are 94 orbits of quiet four-word square slices and 155 of quiet five-word square slices. Starting with representatives in the four respective size sequences gives 559 starts, 3,492 complete-slice states and zero completions. This exhausts the second case. A separate local check also excludes four consecutive four-word slices, which occur in two of these sequences. [No-nine-word-pair check](check_quiet27_no_nine.py) · [Independent four-slice check](check_four_slices.py)

A standalone exhaustive verifier also starts from the largest single slice and allows every adjacent sum up to the ordinary square bound of ten. It directly enumerates quiet first slices, finding 94, 155, 123, 33 and 3 symmetry classes of sizes four through eight, and none of size nine. Among all 2,349 possible seven-slice size profiles up to rotation and reflection, all 141,008 starting configurations fail to extend using only nonnegative load pruning and cardinality. This independently verifies the ceiling of 26 without assuming the nine-band classification. [Standalone upper verifier and command](../../synth/cycle5_review/README.md#independent-three-use-upper-check)

As a separate comparison with the unrestricted physical optimum, all 1,016 archived orbits of 33-word packings overload at this weight. Each representative has between 78 and 118 overloaded observers. [Physical orbit catalog](../../../../../search/upper/c7_cube_33_orbits.txt)

Run the witness and both exclusion checks from this directory with Python, NumPy and a C++17 compiler.

```sh
export OPENBLAS_NUM_THREADS=1
python -B check_rational.py
python -B check_nine_anchor.py
python -B check_quiet27_no_nine.py
```
