# PHASE 35 RESULTS — Pod E: Grassmannian local search over n9 3D hitting subspaces; no improvement, R2 .006290758767 and Rphi .429682791149 unchanged

**Program:** Shannon C7 first-principles program · **Phase:** 35 (goal round 34)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-173`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **No R2≤0, no drop below n9 R2 `.006290758767`, no drop below global n9
   Rphi min `.429682791149`** among ~1,800+ distinct n9 hitting-subspace
   evaluations across w1/w2/w4 plus w3 geometry scans. Best R2 remains
   `+.006290758767103` (n9best RREF rows
   `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]`, D39,
   Rphi `.516431574789`, R_J `−.0208225701`, R_full `.003175785`).
   Best Rphi remains `+.429682791149131` at n9 Rphi-min rows
   `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]` (D41,
   R2 `.261451487651`, R_J `.202629573138`, R_full `−.047144442521`).
   `any_R2_le_0=false`, `any_Rphi_le_0=false`.
2. **w1 canonical RREF/hitting all342/D-trie baseline verified; 535 unique
   neighbors of n9best, 179 feasible** (free-entry edits72/19 feasible;
   pivot-free swaps18/18; column swaps36/36; shears274/76; generator
   replacements135/30). **Best R2 feasible neighbor ties baseline**
   `.006290758767103499` (different RREF same metrics); R2 hillclimb stops
   with no strict improvement. **Rphi hillclimb from n9best:**
   `.516431575→.477095→.473728→.472757→.468056→.464076115061` local optimum
   (R2 `.136762120178`, D39, R_J `.086256899`, R_full `−.0298189`); still
   ABOVE global n9 Rphi min `.429682791149`.
3. **w2 broad search: 22 seeds (n9best, n9Rphimin,20 greedy covers);
   `eval_count=1075` unique n9 hitting subspaces.** Moves single free-entry
   ±1/±2, RREF pivot/free-column swap, column permutations, generator row
   replacement, functional shears; hillclimb max8 steps + SA160 per
   start/objective. n9best R2 hillclimb 0 steps; SA best R2 unchanged;
   n9best Rphi hillclimb→`.480238686`, SA→`.464045191` (not below global);
   n9Rphimin R2 hillclimb→`.016867747` (above n9best R2); n9Rphimin Rphi
   unchanged. No drop/negative.
4. **w4 independent search: proposed3000, rankfail0, hittingfail2535,
   evaluated465.** Best R2 `.006290758767102167` (RREF
   `[(1,0,1,2,4,0,2,4,1),(0,1,2,3,2,0,0,2,5),(0,0,0,0,0,1,5,3,0)]`, same
   n9best plane/metric); best Rphi `.429683371984` (≈w2 `.429682791` same
   n9 Rphi-min class; minor float/RREF representation); Rphi hillclimb from
   n9best reached `.444148282237`; no below-baseline Rphi, no negative.
5. **w3 geometry/theory:** Gr(3,9)(F7) size Gaussian binomial
   `1,945,063,360,640,100`; pivot sets C(9,3)=84; RREF chart graph756 edges,
   chart degree18; free-entry count r distribution symmetric0..18 avg9.
   w3 own scans reported local behavior (see output); no proof of global
   optimality, no R2/Rphi counterexample. Hitting constraint makes most
   random moves infeasible (w4 hittingfail2535/3000); local Rphi improvements
   trade R2 upward; R2 fragile, Rphi robust.

## 1. Audit / missing

w1/w2/w3/w4 docs present (w4 after salvage); w5 PTC report **PASS 3/3**, docs present; independently verified n9best/Rphi-min/w1–w4 claims; all w1–w5 docs present. **Missing:** exhaustive/local-optimality proof over all
1.945e15 subspaces; SA/multistart coverage nonexhaustive; no exact/global
certificate; no uniform all-n proof; no R2/Rphi counterexample. No invalid
support-E L; R_J/R_full already refuted; H−L positive; no H−L/TRMI
refutation. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
