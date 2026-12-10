# Releasing two cosets still gives exactly 3,430 words

For each of the 308 labeled ten-coset packings from Cycle 4, retaining any eight complete cosets limits the resulting seven-use packing to **3,430 physical words**. The original ten cosets attain the bound in each case. The replacement words can be chosen individually in all seven checksum layers. All 13,860 choices of two released cosets have a certificate. [Seed construction](../cycle4_cosets/README.md) · [Cover certificates](covers.jsonl) · [Independent verifier](verify.py)

Write $B=\ker H\subset\mathbb F_7^7$ for the chosen period, with $|B|=343$. Each coset has a syndrome $s\in\mathbb F_7^4$. Let $D=H\{-1,0,1\}^7$. If $s-r\in D$, each physical word of syndrome $s$ has a confusable word in syndrome $r$. Thus the entire pool of admissible replacement syndromes is the complement of $\bigcup_{r\text{ retained}}(r+D)$. It contains the two released syndromes. The search checks this full pool, including every syndrome that conflicts with both released sites. Such joint candidates occur in 5,857 cases. Pool sizes range from two to fourteen. [Counts and largest pool](results.json)

In every case, the pool is contained in two translates of $H\{0,1\}^7$. To lift a covering translate, choose a physical preimage of its center and add the binary cube. Its corners form a physical clique. Assign each covered syndrome to one cover, choose a corner representing it there, and translate those corners by each $b\in B$. These 343 cliques cover every physical word of the assigned syndromes. The two covers therefore supply at most 686 replacement words. Including the eight retained cosets gives $8\cdot343+686=3430$.

For example, chart 61 with seed word 1093 omitted has a unique fourteen-syndrome pool when sites 850 and 2349 are released. Two cube centers, 342 and 986, cover that pool. Each label is the base-seven encoding of its four syndrome coordinates. [Chart matrices](../cycle4_cosets/classes.json) · [Fourteen syndromes](results.json)

Consequently a construction reaching either the archived 3,686-word packing or the targeted 3,904 words can retain at most seven full cosets of any of these 308 seeds. The three-released-site problem and other ten-coset seeds remain open in this experiment. The bound applies to these finite neighborhoods of physical packings.

## Replay

From this directory, the standard-library verifier takes the 154 one-conflict inputs, independently reconstructs the two ten-coset seeds in each, and verifies the two explicit centers for every pair. A certificate line gives the chart, the omitted endpoint and the 45 center pairs, in lexicographic order of the released positions in the remaining seed sequence. It checks the stored pool-size and joint-candidate histograms using integer bit sets. [Seeds](seeds.json) · [Verifier](verify.py)

```sh
python -B verify.py
```

The search independently rediscovers the centers from the stored seeds with NumPy. For two distinct released syndromes, no single cube can contain both since their cosets are compatible. Hence one covering cube may be anchored at each released syndrome. Each anchor lies in exactly 128 syndrome cube translates. The search constructs their intersections with the candidate pool and tests unions. The `--generate-seeds` option also regenerates the stored inputs using the previous deterministic C++20 exchange search. [Cover search](check.py) · [Cycle 4 exchange search](../cycle4_cosets/search.cpp)

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B check.py
```
