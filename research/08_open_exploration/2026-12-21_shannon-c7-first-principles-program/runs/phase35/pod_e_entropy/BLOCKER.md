# BLOCKER (Phase 35) — Grassmannian local search over n9 3D hitting K: no drop/negative; R2 .006290758767 and Rphi .429682791149 unchanged; both local minima under tested moves

**Task:** `task-173` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Best values unchanged; no drop or negative

**No R2≤0, no drop below n9 R2 `.006290758767`, no drop below global n9 Rphi
min `.429682791149`** across ~1,800+ distinct n9 hitting-subspace evaluations
(w1 179 feasible neighbors + hillclimbs; w2 1,075 unique evals; w4 465
evaluated; w3 geometry scans). Best R2 remains `+.006290758767103` (n9best
RREF rows `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]`,
D39, Rphi `.516431574789`, R_J `−.0208225701`, R_full `.003175785`).
Best Rphi remains `+.429682791149131` at n9 Rphi-min rows
`[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]` (D41, R2
`.261451487651`, R_J `.202629573138`, R_full `−.047144442521`).
`any_R2_le_0=false`, `any_Rphi_le_0=false`.

## 2. Local results

- **w1:** 535 unique neighbors of n9best, 179 feasible (free-entry72/19,
  pivot-free18/18, colswap36/36, shears274/76, genreplace135/30). Best R2
  feasible neighbor ties baseline `.006290758767103499` (different RREF same
  metrics); R2 hillclimb stops no strict improvement. Rphi hillclimb:
  `.516431575→.477095→.473728→.472757→.468056→.464076115061` local optimum
  (R2 `.136762120178`, D39, R_J `.086256899`, R_full `−.0298189`); above
  global `.429682791149`.
- **w2:** 22 seeds (n9best, n9Rphimin, 20 greedy covers); **1,075 unique n9
  hitting subspaces**; moves single free-entry ±1/±2, RREF pivot/free-column
  swap, column permutations, generator row replacement, functional shears;
  hillclimb max8 + SA160. n9best R2 hillclimb 0 steps, SA unchanged;
  n9best Rphi hillclimb `.480238686`, SA `.464045191`; n9Rphimin R2
  hillclimb `.016867747` (above n9best); n9Rphimin Rphi unchanged. No drop/
  negative.
- **w4:** proposed3000, rankfail0, hittingfail2535, evaluated465. Best R2
  `.006290758767102167` (RREF `[(1,0,1,2,4,0,2,4,1),(0,1,2,3,2,0,0,2,5),
  (0,0,0,0,0,1,5,3,0)]`, same n9best plane; 1.8e−15 float rounding not genuine
  drop); best Rphi `.429683371984` at Rphibest seed D41 (≈global `.429682791`,
  no below); Rphi hillclimb from n9best `.444148282` (D33); random seeds not
  successfully generated; coverage 2 deterministic seeds×2 objectives×750,
  nonexhaustive; no negative.
- **w3:** Gr(3,9)(F7) has84 RREF pivot charts; free-entry r histogram
  symmetric0..18 avg9; `Σ7^r=1,945,063,360,640,100=[9 choose3]_7`; pivot
  adjacency756 edges, degree18; both n9 optima RREF pivots[0,1,6],r14. Column
  permutations preserve hitting but NOT R2/Rphi/RJ/Rfull (sequence order
  matters; only H invariant); pivot-free swaps always hitting feasible; general
  edits may fail all342 words. Single-entry edits: n9bestR2 29/84 feasible,
  best local R2 `.135765961`/Rphi `.499167697` (above global); pivot-free
  swaps minR2 `.006290758767` (swap[6,4]), minRphi `.483032510` (swap[6,3]).
  n9bestRphi 43/84 feasible, best local R2 `.254781834`, minRphi
  `.429682791`; minR2 after swaps `.187479226` (swap[1,3]). **Both optima
  are local minima for their own objective under these moves, distinct
  basins, no one-step bridge.**

## 3. Missing / audit

Missing exhaustive/local-optimality proof over all 1.945e15 subspaces;
SA/multistart coverage nonexhaustive; random seeds not generated in w4; no
exact/global certificate; no uniform all-n proof; no R2/Rphi counterexample.
w1–w4 docs present (w4 after salvage); w5 PTC **PASS 3/3**, docs present, independently verified n9best/Rphi-min/w1–w4; all w1–w5 docs present. No invalid support-E L; R_J/R_full already refuted; H−L positive; no
H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
