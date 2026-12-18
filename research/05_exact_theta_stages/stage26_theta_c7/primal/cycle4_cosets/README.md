# Exact maximum for unrestricted translates of the classified subcodes

The largest independent union of complete cosets in this family has **3,430 physical words**, even when the cosets use all seven checksum layers. The family consists of a single three-dimensional subspace $B$ of a four-dimensional independent, zero-sum linear code in $\mathbb F_7^7$, together with any choice of translates of $B$. Coordinate permutations and sign changes preserve the result. Eleven cosets would give 3,773 words. The earlier 3,430-word construction attains ten, and the archived 3,686-word construction lies outside this family. [Parent classification](../cycle3_wrappers/PLANAR_CHECKS.md) · [Ten cosets and physical verifier](../cycle3_wrappers/COSET_PACKING.md) · [Archived seven-use witnesses](../cycle3_wrappers/ARCHIVE.md)

## Exact quotient

Each of the four zero-sum parents has $(7^4-1)/(7-1)=400$ hyperplanes $B$. Write $B=\ker H$ with $H$ of rank four. The 2,401 cosets are labeled by $s=Hx$. Two distinct cosets can both be used completely exactly when their syndrome difference is outside $H\{-1,0,1\}^7$. Indeed, any ternary preimage of $s-t$ pairs every physical point of one coset with a confusable point in the other. The program also checks that the zero ternary vector is the only such preimage of zero.

A generator matrix of $B$ has seven columns in $\mathbb F_7^3$. Normalize every ordered basis of three columns to the standard basis, try all signs of those columns up to simultaneous negation, canonicalize each remaining column modulo sign, and sort the seven entries. The least list is a complete invariant for coordinate permutations and sign changes. Any physical equivalence takes the ordered bases and their sign choices bijectively to each other. Conversely, common normalized columns give an explicit signed permutation after changing generator basis. This reduces the 1,600 labeled cases to 1,087 physical classes. Their numbers of nonzero forbidden quotient differences range from 848 to 1,794. [Canonicalization](survey.py) · [Class representatives and multiplicities](classes.json)

The search looks for an eleven-clique in the compatibility graph. Translation fixes the first vertex at zero. At each recursive node, a greedy proper coloring bounds clique size in each prefix of the remaining order. Branching on the last selected vertex of the clique therefore covers every possibility. A search reaching its node limit records its graph as unresolved.

For the hardest classes, order the eligible unoriented differences $\{d,-d\}$ by increasing common-neighborhood size with a fixed label tie break. Each prospective eleven-clique has a first difference class in this order. Translate and orient an attaining pair to $0,d$. Search the common neighborhood of the pair with all preceding differences forbidden, including between every two remaining vertices. After completing this search, delete every edge of difference $\pm d$ before proceeding. A chart closes only when every requisite pair search finishes. An independent reviewer checked this partition and the coloring bound. [Decision code](exact.cpp) · [Search counts](checkpoint.json)

| Pass | Classes entered | Newly excluded | Classes remaining |
|---|---:|---:|---:|
| One fixed vertex, 20,000 nodes per class | 1,087 | 514 | 573 |
| One fixed vertex, 500,000 nodes per class | 573 | 525 | 48 |
| One fixed pair, 100,000 nodes per pair type | 48 | 45 | 3 |
| One fixed pair, 5,000,000 nodes per pair type | 3 | 3 | 0 |

The final classes 15, 16 and 23 required 5,412,746, 3,892,238 and 8,312,265 nodes respectively across all their pair types. The joint bound over every class is sharp. The enumeration does not determine the individual optimum of every class.

## Physical partial-coset repairs

A bounded exchange search also produced 154 eleven-syndrome configurations with one conflicting pair across the 1,087 charts. Deleting either endpoint yields 308 labeled ten-coset seeds. For every one of their 3,080 single-site removals, **arbitrary physical replacements still give at most 3,430 words** when the other nine cosets are kept complete. [Exchange search](search.cpp) · [Physical test](triangles.py) · [Counts](triangles.json)

To check a site, keep the nine retained cosets and collect all other quotient vertices compatible with every retained coset. As long as a conflicting retained coset is used completely, its perfect matching prevents adding even a single point of the other coset. Every candidate pool in the experiment fits inside one translate of $H\{0,1\}^7$. Choose corresponding corners of that translated physical cube, one per candidate syndrome. These corners form a clique, and the 343 translates of the clique by $B$ partition all physical words in the candidate pool. Its independent subsets thus have size at most 343. This argument covered 1,380 external candidate incidences and all 403 private triangle incidences across the seeds. Among the 63 one-conflict charts initially unresolved, all 9,828 compatible triples of their near-witnesses were also exhaustively tested for extension to eleven quotient vertices. [Exact replay](replay.py)

**Continuation.** For any fixed $B$ above, let $f_s$ be the proportion of its coset $s$ used by a partial packing. Every quotient conflict edge $st$ gives $f_s+f_t\le1$ by the physical matching. If the induced conflict graph on the occupied cosets is bipartite, the bipartite stable-set polytope gives $\sum_s f_s\le\alpha\le10$. An improvement thus needs an odd cycle in its support. For the 308 seeds above, releasing two entire sites can improve the size only if at least one newly occupied coset conflicts with both removed sites. Otherwise, its candidates split between the two single-site pools, each of which costs at most 343. An exact next problem is to keep eight full cosets, enumerate the common candidate pool, then test pairs of physical binary-cube images for a cover of that pool. Such a cover again proves a 686-word cap for the released sites. Uncovered pools are the candidates for search over independent physical rows. Another escape is a three-dimensional independent period outside all four classified zero-sum parents and their signed coordinate images.

## Secondary geometric check

Every class has 2,850 linear two-planes in syndrome space. Translation covers every affine plane. For 3,097,944 of 3,097,950 class/plane pairs, the forbidden differences contain either a complete punctured line or a linear image of the four antipodal directions defining the strong square of the heptagon. Parallel line cliques bound the independence number in the first case by seven. The independence number of the heptagon square is ten, also replayed directly on 49 vertices. For the six exceptional masks, direct enumeration gives three optima of eight and three of nine. This shorter check excludes eleven points of affine span at most two independently of the full-graph coloring computation. [Plane verifier](planes.py) · [Six masks and attaining sets](plane_results.json)

Stage 22 already sampled 400,000 unrestricted linear seven-use candidates, tested selected 2,401-vertex quotients, and reported ten cosets and an eleven-coset attempt with one conflict. The present finite theorem exhausts the four zero-sum-parent charts. Linear subspaces outside this classification and packings with smaller periods or varying coset occupancies require separate work. [Stage 22 experiments, section 5](../../../../02_discovery_stages/stage22/cycle1/wedge_b_c1.md)

## Replay

Run these commands from this directory with NumPy, a C++20 compiler and the GNU standard library used by the exchange search. The exact decision search itself uses integer arithmetic and no external solver. The replay builds programs inside a temporary directory and checks the stored counts.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B survey.py | cmp - classes.json
python -B planes.py | cmp - plane_results.json
python -B replay.py
python -B ../cycle3_wrappers/check_coset_packing.py
```
