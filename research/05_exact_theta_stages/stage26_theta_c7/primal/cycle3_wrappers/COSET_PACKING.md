# A sharp 3,430-word systematic packing in two sum layers

Inside the seven-use heptagon channel, fix sums $0,3$ and choose a three-dimensional subspace $B$ inside any four-dimensional independent linear code with fixed sum zero. The largest independent code made of **full translates of $B$ in those two layers** has exactly $10\cdot 7^3=3430$ words. The archived 3,686-word seven-use code uses a wider construction family. The unrestricted lower-bound target requires at least 3,904 seven-use words. [Planar parent classification](PLANAR_CHECKS.md) · [Existing constructions and comparisons](ARCHIVE.md)

## Explicit physical words

Put $A$ equal to the following matrix over $\mathbb F_7$ and $B=\ker A$.

```
1 1 1 1 1 1 1
0 0 0 0 1 2 4
0 1 2 4 0 0 1
0 0 0 1 0 0 0
```

For a syndrome label $j$ in the list below, write it as $(343\ell+49x+7y+z)$ with $\ell\in\{0,1\}$ and $x,y,z\in\{0,\ldots,6\}$. Take every physical word $w$ with $Aw=(3\ell,x,y,z)$ for one of these ten labels.

```
0 578 32 677 177 276 653 482 202 554
```

There are 1,715 words at each sum. Projection onto **any six** coordinates is injective, so any one coordinate can serve as a deterministic check symbol on the 3,430 supported payloads. This assertion concerns injectivity. Physical decoding uses all seven coordinates. The independent verifier checks rank four by elimination, constructs the words by matching partial syndromes of the first three and last four coordinates, checks all seven projections, and marks all $3430\cdot 2^7=439040$ disjoint physical cells. The row-file SHA-256 is `b12ef3dc4403d1e4eaf024e70d1095a69a919d21b160eb9d34719184ca0dbdc0`. [All 3,430 words](coset_3430.txt) · [Physical verifier and generator](check_coset_packing.py)

## Why the full-coset optimum is exact

The four planar parents have check rows $\mathbf 1,p_x,p_y$. A hyperplane in a parent adds a row $e$ modulo the span of those three rows and nonzero scalar multiplication. Set $e$ to zero on three columns forming an affine basis of the planar points, then normalize its first nonzero remaining entry to one. This enumerates exactly $(7^4-1)/(7-1)=400$ choices per parent. The new matrix has rank four by construction. All 1,600 kernels were tested for nonzero ternary kernel vectors.

The two prescribed sum layers contain 686 possible syndromes. Two distinct translates $A^{-1}(s),A^{-1}(t)$ are incompatible precisely when $s-t$ is the image under $A$ of a ternary vector in $\{0,1,-1\}^7$. The quotient conflict test is exact: such a difference turns any word of one coset into a confusable word of the other. A full-coset code is thus a clique of the compatibility graph. One rooted search suffices in two layers, since translations in the last three syndrome coordinates and the map $s\mapsto(3,0,0,0)-s$ act transitively. A proper coloring bounds the size of every clique in a candidate set. The compiled search branches on each vertex in reverse coloring order and stops a branch once its attainable clique size is too small.

| Planar points, encoded as $7x+y$ | Hyperplanes tested | Admit 10 cosets | Admit 11 cosets |
| --- | ---: | ---: | ---: |
| 0, 1, 2, 4, 7, 14, 29 | 400 | 1 | 0 |
| 0, 1, 2, 4, 7, 15, 29 | 400 | 1 | 0 |
| 0, 1, 2, 4, 7, 15, 31 | 400 | 0 | 0 |
| 0, 1, 2, 7, 10, 19, 31 | 400 | 3 | 0 |

Forty-four hyperplanes admit nine cosets. An independent implementation in Python fixes the rightmost affine basis and normalizes the last nonzero free entry. Its separate search excluded eleven cosets in every case. [Compiled verifier](check_planar_cosets.cpp) · [Independent audit](../../synth/cycle3_cosets/README.md)

## Allowing a third sum

For the five hyperplanes that attain ten, the full quotient search also allows an extra sum $t\notin\{0,3\}$. Reflection $s\mapsto(3,0,0,0)-s$ reduces the possibilities to $t=1,4,5$. The check covers each possible anchor layer in each of those graphs. **None of the five hyperplanes admits eleven cosets in any of the tested three-layer unions**, even after changing all ten initial cosets.

Consequently each of the two-layer ten-coset packings is insertion-maximal in the **entire** physical seven-use graph. If an additional word $w$ could be inserted, then all of $w+B$ could be inserted: the original code is invariant under translation by $B$ and $B$ itself is independent. These eleven cosets would use at most three sum layers, which the preceding check excludes. A construction using only parts of cosets can still rearrange the packing. The three-layer exclusion in this section covers the five successful hyperplanes and configurations permitting the specified sums $0,3,t$.

The replay commands from the repository root are

```sh
g++ -std=c++20 -O3 research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/check_planar_cosets.cpp -o /tmp/c7-planar-cosets
/tmp/c7-planar-cosets
python3 -B research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/check_coset_packing.py
```
