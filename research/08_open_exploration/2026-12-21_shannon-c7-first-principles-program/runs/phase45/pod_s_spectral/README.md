# Pod S — Phase 45 (`c7-pod-s`, task-204, tree-6be26c8968d658d3)

Focus: shears/local moves around n12 witness/K9 bestgap; permutation/order
optimization; R2/Rphi; seek drops/counterexample. No finite-only Θ claim.

**HEADLINE: TWO MORE n12 R2 drops; NEW RECORD R2=.013283064285307233,D171,
Rphi=.638258822403627,RJ−.059821711058423155,Rfull−.20070418698672698; rank4,
hitting all2400 nonzero bad0; independently verified w2, lead, w5.**
Derivation: Phase44 witness → swap coords3↔4 → R2 .019390791170133426,D149,
Rphi.6470151951431364 → then single-entry edit [3,6]=5 on swapped K → K12 rows
[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]. D171,Z3.241831803464918,
Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438. **R2
.013283 below Phase44 .0404289336 and semigroup2a .0439108645 (69.7% below2a),
below n6 a .021955432225; still ABOVE n9 b .006290758767 and n18 2b
.012581517534; Rphi .63826 above known n12 best .573899143626; no R2/Rphi≤0.**
w4 independent permutation R2 .01939079117 and best Rphi .5970109562787651
(R2 .164495309) above target; w2 best Rphi .6022507336945 (R2 .08900749954)
above target. w3: witness D149, rank first9=3,last3=2,dimK4 ⇒ MI=ln7;
split product D99 R2 .20654; all343 s min isolated s[4,2,2]/−s[3,5,5], next
best .08118, all26 neighbors R2≥.16223;500 random perms no better R2; Rphi
min over343 s[2,3,3] .6090599 (R2.20070). w5 semi-audit final pass:true,
audit_complete:true independently confirmed record and D171; other candidates
semi-audited; w1 order search complete: all66 swaps best swap[3,4] R2 .019390791170123656; random120 none beat; greedy swaps no further R2; best Rphi .597010956279 at R2 .164495308787; sign flips invariant; w5 audited. w1/w2/w3/w4/w5 docs present.
Numeric float64 only; no exact/interval cert; no all-n proof; corridor unchanged.

Read: PHASE45_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_order_opt/ (INCOMPLETE), w2_more_shears/,
w3_local_theory/, w4_local_search/, w5_phase45_audit/.
