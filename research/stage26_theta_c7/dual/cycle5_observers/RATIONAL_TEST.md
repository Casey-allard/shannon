# Three uses at observer weight 9/16

Let $q_3(a)$ denote the largest three-use heptagon code whose load is at most one at every observer. At $a=9/16$ the finite bounds are

$$25\le q_3(9/16)\le29.$$

The upper bound applies to every quiet code. The exact three-use maximum remains open in this check. Three uses already distinguish the finite and asymptotic questions. The fixed-weight formula gives $Q(9/16)=\min(\Theta(C_7),56/17)\ge\sqrt{10}$ from the ordinary ten-word square, whereas $29^{1/3}<\sqrt{10}$. [Integer verifier](check_rational.py) · [Fixed-weight capacity theorem](../cycle5_collective/README.md)

## A physical 25-word witness

Encode $(x,y,z)$ by $49x+7y+z$. Take the following labels.

```
7 23 39 60 107 111 120 123 132 135 140 144 198
203 207 219 223 228 244 303 306 315 319 331 336
```

Using denominator $16^3=4096$, a visible word at Hamming distance $h$ contributes $9^h16^{3-h}$. At every one of the 25 occupied points the load numerator is exactly 4096. At every other point it is at most 4050. This checks all 343 observers directly.

## Why adjacent pairs of slices cannot both have nine words

Write $S_i$ for the set of square projections in first-coordinate slice $i$, with $i$ read modulo seven. Quietness implies physical independence. Consequently $S_i$ and $S_{i+1}$ are disjoint and their union is an independent set in the strong heptagon square, whose independence number is ten. For a square set $S$, let $A(S)$ be the vector of its 49 observer loads with denominator $16^2$. At the two observer slices of a consecutive pair $S,T$, their contributions have numerators $16A(S)+9A(T)$ and $9A(S)+16A(T)$. Remaining slices can only increase these readings.

Enumerate square row masks with no consecutive occupied sites. Adjacent row masks must avoid the preceding row and its one-step horizontal shifts, including at the cyclic closure. There are 980 independent sets of size ten in three physical symmetry classes, and 81,095 sets of size nine in 219 classes. For each ten-word representative, test every assignment of its words to the two slices. In each class the least possible greatest numerator on the two observer slices is **4,329**, already larger than 4,096. Thus each adjacent sum is at most nine.

For nine-word representatives, retain every assignment passing both slice tests. Take all 392 coordinate permutations, reflections and translations of the square to record every possible outer slice for each middle slice. Up to symmetry of the middle, 316 ordered outer-slice pairs remain across all middle sizes. Every pair fails the center constraint

$$9A(S_{i-1})+16A(S_i)+9A(S_{i+1})\le4096$$

in at least one square position. Hence consecutive adjacent sums cannot both equal nine. The seven-cycle has at most three nonconsecutive edges of this kind. Summing the seven adjacent sums gives $2|C|\le 3\cdot9+4\cdot8=59$, so $|C|\le29$.

As a separate comparison with the unrestricted physical optimum, all 1,016 archived orbits of 33-word packings overload at this weight. Each representative has between 78 and 118 overloaded observers. [Physical orbit catalog](../../../../search/upper/c7_cube_33_orbits.txt)

Run the check from this directory with Python and NumPy.

```sh
OPENBLAS_NUM_THREADS=1 python -B check_rational.py
```
