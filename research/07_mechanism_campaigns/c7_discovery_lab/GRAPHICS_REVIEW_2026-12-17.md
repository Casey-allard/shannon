# GRAPHICS REVIEW — 2026-12-17

Attachments reviewed. None changes the corridor; none supplies a new bound. Two contain exact finite objects; two are geometric analogies.

## 1. Cube viewed along its diagonal / confusable pairs in one use of C7

SHA-256 `c48c5210f92146ae378698c741ccab1b4312445e12c2b22fe5689b56a74789a8` (1203×611).

- The projection of the 3-cube along the 000–111 diagonal collapses two antipodal vertices to the centre and leaves the six remaining vertices on a hexagon. If the centre is taken as one vertex after identifying 000 and 111, the resulting graph has the six-cycle rim plus a hub adjacent to every rim vertex: the wheel W7, not C7.
- Degrees: W7 has one degree-6 vertex and six degree-3 vertices; C7 is 2-regular. They are not isomorphic. Cube edges after quotient also carry differences ±1, ±2, ±4 in Z7, not C7's ±1 alone.
- The right-hand diagram is a correct C7 with its seven ±1-edge pairs. But no map between the two graphs is displayed or exists as an isomorphism. **6→7 is produced by identifying an antipodal pair, which adds six hub edges — not a C7 witness.**
- The one useful structural fact: the six words around the crossed diagonal are the cross-polytope 0,±e1,±e2,±e3 in C7^3 (see panel 3). It is a confusability-rich object, not an independent set.

## 2. Six neighbours in a plane / six neighbours on three axes / middle slice / central cell

SHA-256 `6f27dcdde2dc1ed62fd4dda7bbf603d545f154a2fdecc93be6a5121bda8111a8` (1817×525).

- The geometry is correct: six equal circles in 2D can touch a central equal circle; the six spheres at ±e_i in 3D leave an octahedral hole with radius (√2−1)R = 0.41421356…R; the six perpendicular bisectors x_i=±R/2 bound a cube (the Voronoi cell of the octahedral six).
- This is **Euclidean L2 sphere-packing geometry**. The exact continuous model of Θ(C7) is packing unit **L∞ cubes** in (R/3.5Z)^n (Lean-verified torus equivalence). The 0.414 number is not an upper-bound parameter for C7 and no map from the nine/8 sectors to a code or spectral point is supplied.
- The useful bubble translation is only structural: six local neighbours on three axes + centre is the seven-word cross-polytope object below. In C7^3 that set has independence number 2; the full closed neighbourhood of 0 in C7^3 is much larger (26 neighbours), so these six are only the axis neighbours, not all confusable neighbours.

## 3. Ten disjoint squares on the torus; seven words in three coordinates

SHA-256 `091c31d32bea34df2559ea0c8ee7825cfe1530d157248fe0393c8b1d9f145a6b` (1836×875; duplicate `download.png` has the same hash).

### Ten squares
- The ten labeled 2×2 blocks are disjoint on the 7×7 torus and cover 40/49 cells, leaving 9 gaps. Each 2×2 block is a 4-clique in C7^2 (any two cells differ by ≤1 in both coordinates), so a block contains at most one independent point — but 10 cliques covering 40 cells plus 9 uncovered cells is **not** an upper bound of 10 by itself.
- Taking integer representatives (shift one centre of each block by (−1/2,−1/2)) gives the set {(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)} — I checked all 45 pair differences: zero confusable pairs. Thus it is a valid 10-code; since α(C7²)=10 is already exact this is a visualization of the known optimum, not a new lower bound.
- No construction of an 11th block/signal is present. The leftover 9 cells would have to be handled for an upper-bound argument; no such argument is given.

### Seven words in three coordinates
- The words are 0, ±e1, ±e2, ±e3. Their displayed confusability graph is exactly K7 minus the three antipodal edges: all pairs except (+e_i,−e_i) are confusable (centre 0 is confusable with all six). The graph has α=2 (one antipodal pair) and ω=4 (e.g. {0,e1,e2,e3}), so this set is **not** an independent 7-set or a code. It is the root/cross-polytope configuration, not a lower-bound witness.
- It is not isomorphic to the C7 cycle either (degree sequence 6,3,…,3 vs. 2,…,2).

## 4. Three squares slide together (download.gif)

SHA-256 `5a5f885587554473f4e356edc32b5c2c437d031db4fcd419324b5223e46c453e` (normalized preview 456×446; original `/Users/casey.allard/Downloads/download.gif` 112,961 bytes, 34 frames).

- Extracted all 34 frames with ImageIO. The only moving parts are the orange squares B,E,H. At frame 0 their x-bounding boxes are [43–147], [150–254], [257–361]; at frame 20 they are [85–189], [192–296], [299–403] (a rigid +42 px horizontal shift, same shapes and same relative positions); at frame 33 they return to the frame-0 values. The other squares are static.
- So it is a rigid horizontal glide of three selected 2×2 squares on the torus (an animation of a translation/reconfiguration), not a deformation, not a clique that changes its overlap, and not an 11th square. It yields no new code or bound.
- If it is intended as a **reconfiguration** question — are all 10-codes connected by these slides? — that is a finite combinatorial question about optimal codes, but it cannot move Θ without an all-n lift.

## Bottom line

The graphics supply no new upper bound. Their correct finite content is: (i) the 7-word cross-polytope K7−3K2 has α=2; (ii) an alternate view of the known α(C7²)=10 code; (iii) exact Euclidean 3D octahedral-hole geometry (L2, not the L∞ torus model); (iv) a periodic rigid slide of three squares.

The bubble image survives only as a heuristic: 6+1=7 and the cube-diagonal quotient do produce a 7-vertex object (W7), but that object is not C7 and has extra hub edges. What would turn it into a mathematical object is a map/quotient/inequality that uses this 6→7 step and is sound for independent sets; the graphics do not yet supply one.

