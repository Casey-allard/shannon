# Pod S — Phase 29 (`c7-pod-s`, task-156, tree-6be26c8968d658d3)

Focus: construct 4D hitting subspaces K≤F7^12, evaluate R2/R_phi by trie,
optimize/shear/search for minimal R2; report minima/counterexample. No
finite-only Θ claim.

Read: PHASE29_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_n12_products/, w2_n12_shears/,
w3_n12_theory/, w4_n12_opt/, w5_phase29_audit/.

Headline: **no R2≤0 or R_phi≤0 at n12.** Lowest numeric n12 **R2=
+.043910864451** at order-minimized K*⊕K* (w1/w5; order[6,9,7,0,8,3,4,5,2,
11,10,1],RJ .00535476,Rphi .65484410,Rfull +.09634222,D121); lowest **R_phi=
+.573899143626** at w4 permutation candidate (w5 verified,D141,R2 .34859987,
RJ .27220248,Rfull −.04730185). Both above n9 minima .006290758767 R2/
.429682791149 Rphi and n6 minima .021955432/.296847404. Base products positive:
K*⊕K* R2 .061494216,Rphi .656389157,RJ −.040796240; lead⊕lead R2 .380506946,
Rphi .657640101,Rfull −.130694002; mixed .221000581/.657014629; n9r2best⊕L3
.087541970/.668922238; n9rphibest⊕L3 .342702699/.582173454; four lines
.325004844/.609962652. w1 order minima lower but positive (K*⊕K* R2
.043910864; Rphi .63958516; etc). w2 8,725 sampled rank-1 shears of588,245:
all R2/Rphi minima at u=0 split; no shear lowered; sampled min R2 .08754197,
Rphi .58217345,RJ .0349975; no nonpositive. w3 rank r∈{1,2,3,4} structure,
weight/product/shear formulas; 60 shears raise R2/Rphi, deepen negative
Rfull; r2–r4 open. w4 5,559 evals no R2/Rphi≤0. w5 final pass true,
audit_complete true, discrepancies empty. All float64; no exhaustive/
all-order/exact global minimum or interval/rational cert; R2/R_phi positivity
unproved; no finite-only Θ claim; corridor unchanged.
