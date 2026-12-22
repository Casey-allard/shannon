# Pod S — Phase 46 (`c7-pod-s`, task-207, tree-6be26c8968d658d3)

Focus: other K9 bestgap mutations/all343 shears starting from D171 record and
neighbours; R2/Rphi; seek further drop/counterexample. No finite-only Θ claim.

# HEADLINE: NUMERICAL R2<0 COUNTEREXAMPLE AT n12, CONFIRMED by w2,w1,lead,w5.
K12 rows [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],
[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]] (=Phase45 D171 record
swap columns6↔11). rank4; hitting all2400 nonzero bad0; D171,Z3.241831803464918,
Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863438; EC=
[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,.814984285,
.814480015,1,1,1,1]; Elog2.339236165694; **R2=−0.09165432488814851**
(direct3^12 enumeration −.0916543248881605; lead/w1/w5 reproduce); Rphi=
.63118416676578>0,RJ=−.15422032613440972,Rfull=−.20070418698672654. R2≤0
refuted numerically at n12; Rphi positive; H−L12=1.17613854148181>0 remains
positive. w5 semi-audit final pass:true,audit_complete:true independently
rebuilt D171/rank4/hitting2400/recomputed. Float64 only; no exact cert;
finite-n numerical counterexample does not alter corridor; no finite-only Θ.

OTHER NEGATIVE: w1 exhaustive288 edits/82 valid: edit[3,7]=5 → R2−.012314902275,
D149,Rphi.658238108061; w4 random3000 perms+2500 swaps best R2−.025739337032
at perm[0,1,3,4,9,11,6,7,8,5,10,2]; dense revalidation. Best local Rphi w4
.592597002804 still above known n12 best .573899143626; no Rphi≤0. w1/w2/w3/w4 docs
present; w3 independently confirmed secondary negative R2−.0123149022747651. Other K9 mutations×all343 shears not fully scanned.
Numeric float64; no all-n proof; corridor unchanged.

Read: PHASE46_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_D171_local/, w2_K9_mut_shears/, w3_structure/,
w4_independent_search/, w5_phase46_audit/.
