# Rolling cubic sections and the five-book exception

A 33-word maximum independent set of the physical heptagon cube cannot be rolled by a nonzero constant step to build more than **98** four-coordinate words. The bound is attained. For every 112-word packing invariant under a nonzero translation, each 32-word adjacent band on a moving coordinate would have to be inclusion-maximal and differ from every 33-word cube by at least five words in symmetric difference.

A different restriction applies to arbitrary seven-row packings. Complete each adjacent band to a suffix independent set, called a **book**. On any axis of a four-dimensional packing of size greater than 99, every such description needs at least five distinct books. With exactly five, the cyclic order must be `AAABCDE` up to isometry and relabeling. This exceptional construction reduces exactly to a packing with a pentagon in its first coordinate.

## The physical lower-bound target

Vesel and Žerovnik's 2002 construction has 108 words in four heptagon coordinates. Polak and Schrijver's Table 1 records the historical interval 108–115. The current repository distinguishes its Lean-kernel interval 108–114 from the later finite computational interval 108–112. This note supplies new restricted ceilings and explicit tests. The unrestricted value remains open. [Polak and Schrijver](https://arxiv.org/abs/1808.07438) · [Repository evidence tiers](../../../../../docs/notes/RESEARCH_BREAKTHROUGHS.md)

An earlier search found 486 inequivalent 108-word packings. None had a 33-word adjacent band on any axis. Their largest band had size 31 in 155 examples and 32 in 331. Thirty-two exact local neighborhoods yielded no 109-word packing. Those searches concern those particular examples and neighborhoods. [Archived search](../../../../01_spectral_and_upper_atlas/discovery_v5_archive/stage1_quad_report.md)

## A nonzero translation of one maximum cubic book

Let the row at time $i$ be $R_i\subseteq H=C_7^{\boxtimes3}$, with indices in $\mathbb Z/7$. The code is independent precisely when adjacent rows are disjoint and each $R_i\cup R_{i+1}$ is independent in $H$. An independent book $Y_i$ contains that union. A suffix $x$ placed in row $i$ consumes the two neighboring book positions $i-1,i$. Hence its maximum multiplicity is the maximum number of disjoint dominoes in its seven cyclic membership positions. The choices for distinct suffixes are independent because two occurrences with confusable row coordinates always share an independent book. Write $F_7$ for the sum of these maxima. The same identity defines $F_5$ for five cyclic rows. [Archived gluing identity](../../dual/cycle3_box_gluing/README.md)

Fix $Y_i=Y+iv$ for a 33-word cube $Y$ and a nonzero suffix vector $v$. Each affine line parallel to $v$ contains seven suffixes. Their seven-position membership sets are rotations of the reflection of the occupied positions $Y$ on that line. They therefore all have the same maximum domino count. Summing over the 49 lines gives

$$
 F_7(Y,Y+v,\ldots,Y+6v)=7\nu_v(Y),
$$

where $\nu_v(Y)$ is the maximum number of disjoint pairs $\{x,x+v\}$ in $Y$. For $v=0$ the separate value is $3|Y|=99$.

The checker sweeps the archived 1,016 physical-symmetry representatives of all 33-word cubes and all 171 nonzero directions up to reversal. On each of the 49 lines it maximizes the number of disjoint dominoes by checking the 128 seven-bit masks. Physical translations, axis permutations and coordinate reflections preserve this complete test. The result is $\max\nu_v(Y)=14$. There are 123 representative/direction pairs attaining 14. Orbit 215 with $v=(1,2,6)$ supplies 14 disjoint pairs. Translating the 14 starting points in each of seven rows produces a 98-word code, which the checker separately verifies by direct pairwise physical differences. [Checker](check_rolling.py) · [Census data](../../../../../search/upper/c7_cube_33_orbits.txt) · [Independent census implementation](../../../../../search/upper/u2_refute_n115.cpp)

| Largest matching over all directions for a given representative | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Number of representatives | 4 | 19 | 132 | 228 | 291 | 253 | 89 |

**Periodic 112-word obstruction.** If a nonzero physical period has a zero component, the slices in that component have sizes divisible by seven. Their adjacent-band sizes are at most 33 and divisible by seven, hence at most 28. Summing seven adjacent bands bounds the whole packing by 98. For a 112-word periodic packing all four period components must therefore be nonzero. Taking a generator whose chosen first component is 1 makes the rows $S+i v$ with $|S|=16$. An adjacent band has 32 words in 16 disjoint $v$-pairs. Intersecting it with any maximum cube must break at least two pairs because the maximum cube has matching number at most 14. The intersection has size at most 30, giving symmetric difference at least $32+33-60=5$. Since $\alpha(H)=33$, the band is inclusion-maximal. More generally, a 105-word packing with such a period has 15 pairs per band and no band can be contained in a 33-word cube. Irregular four-dimensional packings and rolling 32-word bands outside the maximum cubes remain possible.

## How many distinct books an arbitrary packing needs

Let the distinct books be indexed by $1,\ldots,k$, and give each used suffix $x$ its nonempty membership set $S(x)$. On the used suffixes form a graph $D$ joining distinct vertices precisely when their membership sets are disjoint. Every actual suffix edge is an edge of $D$. The original code stays independent in $C_7\boxtimes D$ because confusable row positions witness a common book for any two distinct suffixes occurring there. In particular $\alpha(D)\le\alpha(H)$.

If $k\le4$, the complement of $D$ is an intersection graph whose edges are covered by at most four cliques, one per book. A hole of length $r\ge5$ needs at least $r$ cliques to cover its edges. An odd antihole on $2s+1\ge5$ vertices has $(2s+1)(s-1)$ edges and clique number $s$, more edges than four cliques could cover. The strong perfect graph theorem therefore implies that the complement of $D$ is perfect. Consequently $D$ partitions into $\alpha(D)$ cliques, and each such clique accounts for at most three codewords in $C_7\boxtimes D$. This proves $|I|\le3\alpha(H)$, including for repeated membership types. [Strong perfect graph theorem](https://doi.org/10.4007/annals.2006.164.51)

There is a useful local test even if six books are distinct. If two books at cyclic separation three coincide, write the pattern as $A,B,C,A,D,E,F$. For each suffix the domino count is bounded by its total membership in the following three independent sets:

$$
 A,\qquad \mathrm{maj}(A,B,C),\qquad \mathrm{maj}(D,E,F),
$$

where membership in the majority requires at least two of the three sets. Majority sets are independent because two of their elements must have a common book. The checker tests the displayed inequality on all 64 membership masks. Thus a packing larger than $3\alpha(H)$ forces the union of the actual adjacent bands with offsets $i$ and $i+3$ to contain two distinct confusable suffixes for every $i$. Otherwise one could choose a common book for those two bands.

## The exact five-book classification

There are 140 set partitions of seven cyclic positions into five labeled-by-first-appearance classes. Dihedral symmetry gives 16 layouts. For each layout and each nonempty membership mask $s\subseteq[5]$, compute its domino count $\nu(s)$. An intersecting family $\mathcal F$ of masks yields an independent set of all suffixes with membership in $\mathcal F$. Thus three intersecting families whose combined multiplicity dominates $\nu(s)$ for every $s$ certify $F_7\le3\alpha(H)$.

Fifteen layouts have such explicit integral certificates. The checker reconstructs them from the 81 maximal intersecting families on five labels and verifies every one of the 31 inequalities. Its printed certificates encode a family by a single integer whose bit $s$ records whether it contains membership mask $s$. The only exception is $A,A,A,B,C,D,E$. [Certificates and physical control](check_books.py)

For this exception there is the exact identity

$$
 F_7(A,A,A,B,C,D,E)=|A|+F_5(A,B,C,D,E).
$$

Deleting two consecutive copies of $A$ removes two consecutive occupied positions from one cyclic run exactly for suffixes in $A$. Its domino count then drops by one, also when the entire cycle is occupied. For suffixes outside $A$ the deleted positions are vacant and one vacant $A$ remains, so no runs merge.

The exception is physically real. For $j\in\mathbb Z/5$ define a three-coordinate word $f(j)$, whose coordinate $i=0,1,2$ equals 0 for $j=i$, 2 for $j=i\pm2\pmod 5$, and 1 otherwise. These five points induce a pentagon inside the heptagon cube. Its independence number is 2. The seven physically independent words $(r,f(2r\bmod 5))$, $r=0,\ldots,6$, have precisely the exceptional five-book order if their actual adjacent bands are used. Their size is $7>3\cdot2$, attaining the general ratio $7/2$ on this induced suffix graph.

**What a better construction would require.** A 109-word exceptional packing requires at least 76 words in the corresponding $C_5\boxtimes C_7^{\boxtimes3}$ lift, and 112 requires at least 79. Conversely, given any $M$-word pentagon lift, a largest adjacent band has at least $\lceil 2M/5\rceil$ suffixes. Taking it as $A$ and duplicating $A$ twice constructs at least $\lceil 7M/5\rceil$ words in four heptagons. A 78-word lift guarantees 110 four-dimensional words, 80 guarantees 112, and 79 with a 33-word book at the repeated position suffices for 112. This comparison and the repository's 112 upper endpoint give a conditional-on-that-tier mixed upper of 80. Using the Lean-kernel endpoint 114 instead gives 81. The archive already contains a physically verified 74-word mixed witness. [Archived 74-word code](../../../../02_discovery_stages/stage20/engines/witness_c2_c5_c7_d3_std_M74.json)

Run both checks from this directory with standard Python:

```sh
python3 check_books.py
python3 check_rolling.py
```
