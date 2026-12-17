# TEN-SQUARE → BELL-DIGIT QUOTIENT: FIRST COMPUTATION (2026-12-17)

Question tested: does the displayed ten-2×2-square layout on C7² admit an equitable 10-class quotient, and is that quotient the 10-vertex R1 digit graph L(K5)=complement Petersen?

## Reconstruction (validated)

Anchors (lower-left cell of each 2×2 block, coordinates mod 7):
`A(0,0) B(0,2) C(1,4) D(2,6) E(2,1) F(3,3) G(4,5) H(4,0) I(5,2) J(6,4)`; each block is anchor+{0,1}².
The ten blocks cover 40 of the 49 cells. The 9 holes are
`(0,6),(1,6),(2,3),(3,5),(4,2),(5,4),(6,0),(6,1),(6,6)`.
As a text grid (rows y=0..6, x=0..6):
```
AADDHH.
AAEEHH.
BBEE.II
BB.FFII
JCCFF.J
JCC.GGJ
..DDGG.
```
All blocks are K4 cliques in C7² (strong product of C7s: coordinate differences 0/±1, not both 0; degree 8). This agrees with the original 10-centre alpha(C7²)=10 code.

## What failed / what was learned

1. The ten blocks are NOT an equitable partition: their four cells have different outside neighbour-counts. Each block has 4 distinct count vectors among its four cells.
2. CP-SAT exact search (`ten_square_equitable_search.py`, OR-Tools CP-SAT on wick): can the nine holes be assigned to classes so that the resulting ten-class partition is equitable? **status INFEASIBLE** after the standard complete search.
3. The coarsest equitable refinement starting from (10 block colours + one hole colour) is discrete (49 colours after one WL round), confirming there is no hidden equitable coarsening.
4. The natural weighted block quotient W (10×10; W_ij = number of C7² edges from a cell of block i to cells of block j, diagonal included=12) has eigenvalues
   `1.298354, 5.655084, 7.0, 8.683628, 10.034549, 12.962048, 14.0, 16.587231, 17.779763, 25.999344`,
   row sums 23..29 (not 32). It is not L(K5); four-fold L(K5) spectrum would be 24, 4⁴, −8⁴.
5. The support graph (blocks adjacent iff at least one C7² edge joins them) is irregular (degrees 4 or 5), with spectrum
   `−3.325310, −2.246314, −1.618034, −0.618034, −0.531358, 0.346099, 0.618034, 1.309457, 1.618034, 4.447425`.
   Its top eigenvalue is 4.447, not 6=Δ(LK5).
6. A natural Voronoi assignment (torus L1 distance to the ten centres; 7 ties of size2 and 2 ties of size3) has class sizes 8,4,5,5,4,5,6,4,4,4 and also is not equitable; its weighted quotient has top eigenvalue 43.775.
7. The induced subgraph on the 40 covered cells has top spectrum (last values) `5.5108, 6.6840` and is not a 4-fold blow-up of L(K5).

## Reading of this result

The literal 'ten squares → ten Bell digits as an equitable quotient' does **not** exist for this displayed layout. This is an exact finite obstruction (CP-SAT + WL), not a numerical near-miss.

The remaining door from this same picture is a *weighted or defect-tolerant* quotient: use W with its non-uniform row sums as an LP/SDP quotient with error terms, or search a different maximum 10-code (the displayed one is one orbit representative) whose 10 associated blocks do admit an equitable partition. Either would need a new bound/operator; no corridor movement here.

Files: `checks/ten_square_quotient_explore.py`, `checks/ten_square_quotient_spectrum.py`, `checks/ten_square_equitable_search.py`.

## Follow-up: exhaustive maximum-code orbit search

- Enumerated all maximum independent sets of C7² (king graph on the 7×7 torus) by a cyclic row DP/backtrack: **980 sets** exactly (raw count 980).
- Under translations, coordinate reflections (±) and coordinate swap, they split into **3 orbits**: sizes **392, 392, 196**. The displayed ten-square code is the canonical rep of orbit 0 (the orbit of size 392).
- Tested the exact equitable-hole-completion CP-SAT on one representative of each orbit (`checks/ten_square_orbit_equitable_search.py`): **orbit0 INFEASIBLE, orbit1 INFEASIBLE, orbit2 INFEASIBLE** (all in <0.01 s presolve). Hence no maximum 10-code has a ten-block partition that can be made equitable by assigning the nine holes.
- This closes the literal `maximum ten-code → equitable 10-class quotient` route for all 10-codes up to the full symmetry group used. The weighted/defect quotient remains, but it is not a pure equitable quotient.

## Weighted / defect-tolerant quotient follow-up

- The block weighted quotient W (4-cell blocks, holes excluded): row sums D = [23,29,25,28,28,24,25,25,26,25] (equitable would need 32), eigenvalues `1.298354, 5.655084, 7.0, 8.683628, 10.034549, 12.962048, 14.0, 16.587231, 17.779763, 25.999344`.
- The natural coarse Markov chain P = D⁻¹W has eigenvalues `0.05007, 0.218317, 0.262908, 0.326285, 0.406178, 0.524741, 0.541845, 0.66482, 0.679049, 1.0`; several are not eigenvalues of the full C7² normalised adjacency `A/8`, so there is no exact lumping (as CP-SAT already proved).
- Natural threshold graphs from W (threshold 1,2,3,4) are all irregular; none is L(K5), whose spectrum is 6,1⁴,−2⁴. Off-diagonal W has top 13.9993, not 6.
- Defect-tolerant minimisation (`checks/ten_square_defect_opt.py`): after assigning the nine holes, minimise total over (block i, target class j) of max−min neighbour count across the class members. CP-SAT optimum is **99 (orbit0), 99 (orbit1), 93 (orbit2)**, all strictly >0. The minimiser can be unphysical in its class sizes (e.g. all holes into one class), so this is a diagnostic, not a bound.
- No exact weighted-lumping or clean threshold quotient emerged. A true next step would be an SDP with a defect budget rather than a plain quotient graph: do not replace the block by its average; use W only as a measure of the lack of equitability.

Files for this follow-up: `checks/ten_square_defect_opt.py` (also see `ten_square_quotient_spectrum.py` for W and eigenvalues).

