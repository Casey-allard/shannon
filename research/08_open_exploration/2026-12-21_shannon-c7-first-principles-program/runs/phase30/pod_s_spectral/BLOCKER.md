# Pod S — Phase 30 BLOCKER (task-159, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: take n9 R2=.006290758767 shear and locally optimize row
edits/shears/coordinate permutations preserving hitting; try to lower R2
toward zero or below; report best candidates. No finite-only Θ claim.

## VERIFIED RESULTS

1. **Baseline K9** rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],
   [0,0,0,0,0,0,1,2,3]]: dim3,|K|343,342 nonzero,hitting{3,4}0 bad,D39,
   uniform K⊥117649 exact P9. Ea2.801243955545724,target1.6495478150368095,
   C_full.1915275531742883,R_J−.020822570099730,R2**.006290758767102833**,
   R_phi.516431574789006,R_full+.003175784868794,H−L9.8821039061113574.
   EC[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1].
2. **w1 EXACT all9!=362880 coordinate permutations via subset DP:**
   **global min R2=.006290758767 at identity baseline — R2 cannot be lowered
   by any coordinate permutation; positive, no zero/negative.**
   min R_phi=.464045191372 at perm[6,1,0,2,3,4,5,7,8] (R_J.169364809,
   R2.261294197); baseline .516431575 lowered but still positive and above
   Phase28/w4 best .429682791. min R_J=−.020822570099733 (negative); max
   R_J=.437852308674 at [3,5,6,0,2,1,4,7,8] (R2.550231604,Rphi.764142151).
   R_full/Ea/target/Cfull order-invariant; R_full positive. All512
   independent coordinate sign flips give identical R2/Rphi/RJ (diff0.0),
   hitting preserved. Random5000 orders same minima consistent.
3. **w2 exhaustive single-entry row edits:**162 neighbors (all rank3);
   **hitting41/162**; best R2=baseline .006290758767 (no edit lowers R2, no
   R2≤0). Best single-entry R_phi=.477095115040 at edit[1,6,2] rows
   [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,2,1,1],[0,0,0,0,0,0,1,2,3]];
   R2.194811174010,RJ.121825993180,Rfull−.059853781244,Ea2.925996661699,D41.
   Most negative Rfull−.10720274702142274 at edit[0,6,6] rows
   [[4,5,0,2,5,1,6,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],Ea3.012328213,
   D45,R2.373786448771,Rphi.551721532522,RJ.270221946353. Best RJ=baseline.
   **R2 hillclimb:** best-improvement single-entry edits+random GL3 basis
   changes at stalls(up to30 bases)→local min at step0, evals5184, best
   baseline. **300 multiedit trials**0 improvements. Supplementary R_phi
   hillclimb best .472840297436 at rows[[0,0,0,0,0,0,3,6,2],
   [4,6,3,3,3,5,4,3,5],[6,4,5,0,2,0,2,3,3]],R2.213198690232,
   RJ.126981557527,Rfull−.124882544109,D43; still above w1 perm-min and w4
   best. All witnesses hitting true/rank3.
4. **w3 theory/local probes:** baseline K(φ;v1,v2,L), base v1=(4,5,0,2,5,1),
   v2=(5,3,4,5,5,6),L=(1,2,3),φ[[1,6],[0,1],[0,1]]. Hitting independent of
   φ: all7^6=117649 φ preserve hitting; any n6 hitting base/any hitting line/
   coordinate perms preserve. Prefix decomposition: Elog sum1.655838574,
   −lnEC sum1.628725245,target1.649547815,gaps.027113329; **R2=RJ+gaps=
   −.0208225701+.0271133289=.0062907588**; gaps mostly level3 .017281464 and
   level6 .006785899; EC levels5,7–9=1 deterministic. R2 near zero is
   delicate cancellation; no analytic lower bound R2>0. Probes:36
   single-entry φ neighbors all R2≥baseline (min neighbor .077958686, min
   Rphi .498438180) baseline strict single-entry φ local min;1000 random φ
   min R2=baseline (degenerate; e.g. φ[[4,6],[6,2],[2,2]]), min Rphi
   .477095115 (R2.194811174,RJ.121825993,Rfull−.059853781,D41);200 random
   orders min R2 .123570666,min Rphi .464045191;8 hitting lines L R2
   .006290759 for L=(1,2,3),(1,3,2),(1,4,5),(1,5,4),others .373786449/
   .384390103, Rphi .5388–.5517. No R2≤0/Rphi≤0.
5. **w4 independent strong search:****13,909 n9 evaluations** (6000 random
   coordinate perms;2400 random shears across60 n6 bases; greedy single-entry
   φ hillclimb top20 R2/top12 Rphi;2500+1500 simulated-annealing full3×9
   mutations). **Best R2 baseline .006290758767; negative_R2_count0;
   lower_than_baseline_R2_count0.** Best R_phi **+.429682791149** at rows
   [[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]] (shear
   random; base[0,2,4,0,1,0,6,3,2,4,4,2],φ[[6,2],[1,2],[3,4]]); D41,
   C_full.189889019428,Ea2.901287858254,target2.244909977708,
   RJ.202629573138,R2.261451487651,Rfull−.047144442521; same as Phase28 best
   R_phi, not lowered. No Rphi≤0.
6. **w5 final audit:**pass:true,audit_complete:true (early false superseded),
   discrepancies empty. Independently verified baseline; w1 min-Rphi order
   values (K343,bad0,D39,RJ.169364808792,R2.261294197358,Rphi.464045191372,
   Rfull.003175784869; did not rerun full362880 DP—exact coverage is w1
   subset-DP claim);w2 witnesses/hill values;w4 best Rphi candidate and
   counts;w3 baseline/random orders. Lowest R2 .006290758767 baseline across
   w1/w2/w4; lowest Rphi .429682791149 w4. All R2/Rphi positive tested;no
   nonpositive candidate; floats/DP only, no exact interval/rational cert.

## REMAINING BLOCKERS

### B1. R2 floor not lowered
Best R2 remains +.006290758767; no R2≤0. Exhaustive coordinate permutations
prove order cannot lower; single-entry edits/hillclimb/multiedits/random φ/
strong search all fail to lower. R2 near zero by cancellation
R_J(−.02082)+gaps(.02711); no analytic lower bound R2>0 or mechanism to push
below zero.

### B2. R_phi best unchanged; not ≤0
Best R_phi .429682791149 same as Phase28; w1 exact permutation min .464045191,
w2 single-edit/hill .477095/.472840; all positive. Lowering Rphi raises R2.
No Rphi≤0.

### B3. No rigorous global minimum/exact certificate
All float64 finite sums/DP; no interval/rational exact values. Exhaustive
coordinate order only for fixed baseline K; exhaustive single-entry edits
only original basis; no exhaustive all117,649 φ×all n6 bases×lines×orders; no
exhaustive all3D hitting K; w4 heuristic. No analytic positivity proof for
R2/Rphi all-n.

### B4. Broader deformations untested/analytic bounds absent
Non-shear 3D hitting planes, multi-entry structured φ, r2/r3 n9 families,
higher-n lifts unexhausted; R2≤0 requires gaps≤−R_J; no obstruction theorem;
R_J negative baseline; R_full can be negative at some Rphi/hill candidates
but +.003175785 baseline; H−L9=.882103906 positive. No finite-only Θ claim;
corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward
> **Local optimization did NOT lower R2 below .006290758767; no R2≤0/Rphi≤0.
> w1 exact all9! orders prove baseline is permutation global min R2 (cannot
> lower); w2 exhaustive162 single edits/41 hitting+R2 hillclimb5184 evals+300
> multiedits no improvement; w4 13,909 evaluations no lower/negative R2; w3
> R2=R_J−.02082257+gaps.02711333 delicate positive cancellation. Best Rphi
> stays .429682791149 (w4, same as Phase28); w1 perm min .464045191. All
> float64; no exhaustive all φ/bases/lines/orders or exact global min/analytic
> positivity proof.**
