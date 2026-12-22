# Pod S — Phase 42 (`c7-pod-s`, task-195, tree-6be26c8968d658d3)

Focus: P4/P5 face vertices (random LP objectives) and mixtures; R2/Rphi; seek
lower/counterexample. No finite-only Θ claim.

**FINAL: NO drop below known n4/n5 product minima and NO counterexample; NO P5
LP vertex obtained.** P4/P5 setup verified: A4 625×2401 rank625, A5 3125×16807
rank3125. Known n4 line L1230 baseline R2 .7848506218736/Rphi.8924235540346;
n5 line (1,2,3,0,0) R2 1.4884500326586/Rphi1.6323564451157. Prior product
baselines H×p1 n4 .345214237296/.480447595150; H×p2 n5 .392719957157/
.584176013899 (best tested, not proven global). **P4 LP vertices: w1 two +w2 24 own =26 total
all optimal support625; R2 .9067–1.042,Rphi1.1168–1.2254, all far above line/
product; w2 min R2 .9066738747201755 (trial19), min Rphi1.116781015249 (trial18); combined min R2 .904327573585 (w1 sparse).**
w1 two: Gaussian .948095114326/1.160974094287; sparse .904327573585/1.118161538302.
**P5: no LP vertex returned** (w1 Gaussian status−9 timeout; w2 time_limit25 status1 Time limit reached28.11s,no vertex;
only known line). w4 local/mixture optimization unfinished scripts-only/no
output; w5 flags unaudited. w3: all n4/n5 hitting-line crystals are NONvertices
of full P4/P5 (disjoint cosets≥12/≥336; all128/1360 lines), generic random
objective selects support625/3125 vertex not crystal; no full nonlinear minima.
w5 semi-audit final pass:true,audit_complete:true (semi-audit only). Numeric
float64; no exact cert; no all-n proof; corridor unchanged.

Read: PHASE42_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_P4P5_setup/, w2_vertex_sampling/, w3_P4P5_theory/,
w4_mixtures_opt/, w5_phase42_audit/.
