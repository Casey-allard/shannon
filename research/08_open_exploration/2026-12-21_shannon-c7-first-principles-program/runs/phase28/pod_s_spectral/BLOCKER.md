# Pod S — Phase 28 BLOCKER (task-153, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: enumerate/construct 3D hitting subspaces K≤F7^9 and
evaluate R2/R_phi; explore structural families from n6 orbit5/6; report
exact/numeric minima. No finite-only Θ claim.

## VERIFIED RESULTS

1. **Direct sums K9=K6⊕L3, L3=<1,2,3>:** |K|=343 (342 nonzero), hitting
   {3,4} 0 bad, |K⊥|=7^6=117,649, exact P9, H−L9=6ln7−9lnθ=.882103906111.
   Block order (w1,w5): orbit6 lead K D39,Ea2.776535152101,target1.634997724655,
   C_full.191876770192,R_J.186899977988,R2.271504684115,Rphi.481310713513,
   R_full+.015904210271. Orbit5 K* D33,Ea2.534639520717,target1.492554432836,
   C.1975078882,RJ.060853091129,R2.111998319064,Rphi.480685241426,
   Rfull+.129422322167. Three lines D27 Ea2.292743889334,target1.350111141017,
   R2=RJ=Rfull.243753633266,Rphi.457471988861. All positive.
2. **w1 order-interleaving search (593 per base):** orbit6 min sampled
   R_J.103382989704,R2.140976276606,Rphi.479817881888; Rfull invariant
   .015904210271. Orbit5 min R_J.060853091129,R2.103206643314,
   Rphi.464653772400; Rfull invariant .129422322167. All positive; not
   exhaustive 9! orders.
3. **w2 exhaustive rank-1 shears:** 2401 cosets × (7 orbits+lead)=19,208,
   L=(1,2,3), fixed coordinate order, all hitting. Global min R_J.160265520280
   (orbit5), R2.243753633266 (orbit0/2), Rphi.457471988858 (orbit0/2); no
   nonpositive. Per key min R2/Rphi at u=0 direct sum; shears lower RJ
   slightly. L/signs/orders not exhaustive.
4. **w4 broad shear/hill-climb:** 3125 main +6000 local evaluations; no
   R2/Rphi≤0; 1874 had at least one R_J/R_full negative. **Best numeric R2
   +.006290758767** at K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],
   [0,0,0,0,0,0,1,2,3]]: D39,Ea2.801243955546,target1.649547815037,
   C.191527553174,R2+.006290758767,Rphi.516431574789,RJ−.020822570100,
   Rfull+.003175784869 (below n6 min R2 .021955432225, still positive).
   **Best numeric Rphi +.429682791149** at K rows [[6,4,4,4,2,1,3,6,0],
   [6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]: D41,Ea2.901287858254,
   target1.708459928276,C.189889019428,R2.261451487651,Rphi+.429682791149,
   RJ.202629573138,Rfull−.047144442521 (below w2 fixed-order .45747, above
   n6 min .29684740). w5 independently matched both exactly.
5. **w3 structure:** projection rank r∈{1,2,3}; K0 dim3−r hitting in F7^6;
   r1 any shear over hitting image line works (2401 per K6/line); r2 K0 1D
   hitting line + affine cosets v+K0 avoiding B6 over bad w in 2-plane W;
   r3 graph A:F7^3→F7^6 with At∉B6 all215 bad t; no r2/r3 example/no
   impossibility proof. Weight formulas N_a,Z,E,C_full,target,Rfull;
   product additivity splitting; shear coupling
   D9∩K⊥={(d6,d3)∈D6×D3:d6∈K0⊥,d3·w=−d6·u}. w3 sampled12 shears each
   orbit6/5 fixed order: R_full deepens negative orbit6 down −.204708,
   orbit5 −.077177; R2/Rphi larger than split there; no smaller R2/Rphi in
   those24 samples. w4 shows for other low-R2 n6 bases shears can lower R2
   below split/n6 min (best R2 .00629 vs base .044035).
6. **w5 final audit:** pass:true,audit_complete:true,discrepancies empty;
   independently verified direct sums, w1 order minima, w2 19208 shears,
   w4 best R2/Rphi exact matches; hitting exact on342 nonzero K; float64
   finite sums only.

## REMAINING BLOCKERS

### B1. No R2/Rphi≤0 counterexample
All tested n9 3D hitting planes R2 positive; min numeric R2 +.006290758767
>0; min numeric Rphi +.429682791149 >0. No proof of positivity. R_phi min
n9 remains above n6 min .29684740; R2 min n9 below n6 min .02195543 but
positive.

### B2. No rigorous global minima/exact certificate
All numeric float64 finite sums; no interval/rational exact values; no
exhaustive enumeration of all 3D hitting K≤F7^9 or all coordinate orders
(R2/Rphi order-dependent). w4 search heuristic, not exhaustive. Direct sums
give exact algebraic structure/additivity only.

### B3. Structural coverage gaps
r2 (kernel dim1) and r3 graph families no examples constructed/no
impossibility; r1 scans limited to hitting image lines L=(1,2,3) mostly;
non-hitting-image-line shears open; all 8 hitting lines ×2401 shears ×orders
not exhaustive. General random 3×9 hitting 0/3000 in Phase27; no general
search count here beyond w4 shears/hillclimb.

### B4. No all-n positivity proof; corridor unchanged
R_full and R_J positivity already refuted at P6; R2/Rphi remain live targets.
H−L positive .882103906111 at these crystals. No finite-only Θ claim;
corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward
> **No R2/Rphi≤0 at n9. New numeric minima: R2=+.006290758767 (below n6 min
> .02195543, still positive) at a sheared 3D hitting plane; Rphi
> +.429682791149 (above n6 min .29684740). Direct sums positive R2 .112–.272,
> Rphi .457–.481. w2 all19208 rank-1 shears fixed order positive; w4
> 3125+6000 local evals no R2/Rphi≤0. All float64, no exhaustive/or exact
> global minimum; r2/r3 families open. R2/Rphi positivity unproved.**
