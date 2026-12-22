# LEDGER (Phase 35) — Pod E, task-173

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-35 results | Status |
| :--- | :--- | :--- | :--- |
| B1 | **Best R2/Rphi unchanged** | No R2≤0/no drop below n9 R2 .006290758767 or global n9 Rphi min .429682791149 across ~1800+ distinct n9 hitting evals. Best R2+.006290758767103 n9best rows[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)] D39,Rphi.516431574789,RJ−.0208225701,Rfull.003175785. Best Rphi+.429682791149131 rows[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)] D41,R2.261451487651,RJ.202629573138,Rfull−.047144442521. any_R2_le_0=false,any_Rphi_le_0=false | **no drop** |
| W1 | **neighbor/hillclimb w1** | 535 unique neighbors n9best,179 feasible(freeentry72/19,pivot_free18/18,colswap36/36,shear274/76,genreplace135/30). Best R2 neighbor ties .006290758767103499 (different RREF same metrics); R2 hillclimb stops. Rphi hillclimb .516431575→.477095→.473728→.472757→.468056→.464076115061 local optimum,R2.136762120178,D39,RJ.086256899,Rfull−.0298189; above global .429682791149 | **local optimum above global** |
| W2 | **broad search w2** | 22 seeds(n9best,n9Rphimin,20 greedy covers);1075 unique n9 hitting evals. Moves free-entry±1/±2,pivot/free swap,column perms,generator replacement,functional shears; hillclimb8+SA160. n9best R2 hillclimb0 steps/SA unchanged; n9best Rphi hillclimb.480238686/SA.464045191; n9Rphimin R2 hillclimb.016867747(above); Rphi unchanged. No drop/negative | **no improvement** |
| W4 | **independent search w4** | proposed3000,rankfail0,hittingfail2535,evaluated465. Best R2.006290758767102167 same n9best plane (RREF different;1.8e−15 rounding); best Rphi.429683371984 at Rphibest seed D41≈global .429682791 no below; Rphi hillclimb from n9best.444148282 D33; random seeds not successfully generated; coverage2 seeds×2 obj×750 nonexhaustive; no negative. Docs present | **no improvement; coverage limited** |
| W3 | **geometry/local moves w3** | Gr(3,9)(F7) size1,945,063,360,640,100=[9choose3]_7;84 pivot charts; r histogram0..18 symmetric avg9; adjacency756 edges degree18; both optima pivots[0,1,6],r14. Column perms preserve hitting but not R2/Rphi/RJ/Rfull (order matters); pivot-free swaps always feasible; general edits may fail. n9bestR2 29/84 edits feasible,best localR2.135765961/Rphi.499167697; swaps minR2.006290758767(swap[6,4]),minRphi.483032510(swap[6,3]). n9bestRphi43/84 feasible,best localR2.254781834,minRphi.429682791; minR2 after swaps.187479226(swap[1,3]). Both local minima for own objective under these moves, distinct basins,no one-step bridge. Docs present | **local minima; no global proof** |
| M1 | **Missing** | exhaustive/local-optimality proof over1.945e15 subspaces; SA/multistart coverage nonexhaustive; w4 random seeds not generated; no exact/global cert; no uniform all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |
| A1 | **Audit w5** | PTC PASS3/3 docs present (n9best.RREF_hitting_Dtrie; audit.phase35_member_claims; independent audit of w1–w4/minima); w1–w4 docs present | **audit PASS3/3** |

## Verdict

- **No R2≤0, no drop below n9 R2 `.006290758767` or global Rphi min
  `.429682791149`; both optima are local minima under tested RREF
  edits/pivot-free swaps and distinct basins; Rphi hillclimbs from n9best
  reach .464076 w1/.464045 SA w2/.444148 w4, still above global
  .429682791. w2 1075 evals, w4 465, w1 179 feasible neighbors; nonexhaustive,
  no global proof/counterexample. Not all-n proof; no unconditional Theta
  bound; corridor unchanged; EOH out of scope.**
