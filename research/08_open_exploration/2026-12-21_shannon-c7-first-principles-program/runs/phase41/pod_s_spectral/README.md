# Pod S — Phase 41 (`c7-pod-s`, task-192, tree-6be26c8968d658d3)

Focus: generate P6 face vertices (random LP objectives/structured) and local/
random mixtures; evaluate R2/Rphi; seek lower/counterexample. No finite-only
Θ claim.

**FINAL: NO drop below n6 minima and NO counterexample; NO random-objective P6
vertex returned within LP time limits.** P6 matrix verified A=Wsel^{⊗6}
**15625×117649,nnz11,390,625,rank15625**; known crystals feasible support2401.
True n6 minima remain separate: **R2 .021955432225414** (orbit5 R2-min,Rphi
.327422050195 there); **Rphi .296847404341358** (different orbit1,R2 .171954790
there). Lead `.030747107975/.296847404346` pairs different crystals—flagged.
K* .030747107975/.328194578473; leadK .190253473026/.328820050559.
LP: w2 HiGHS Gaussian time_limit25 status1 Time limit reached27.77s,no vertex;
w1 Gaussian/sparse time_limit90 running >2min at wrap,no output => **0 LP
vertices evaluated**. Need tensor/decomposition/warm-start/longer runtime.
w4 local coset scans:336 tests each orbit5/Rphi_min/K* plus56 random q each
orbit5/Rphi_min: **all baseline best delta0, no improvement**; distinct-K
mixture script running/no output. w3 proves all n6 crystals are vertices of
full P6; generic random objective returns support15625 vertex not crystal;
normal cone narrow; mixtures may dip in principle; no all-n proof. w5 early
audit pass:false predates outputs; re-audit requested,no confirmed final pass.
w1/w4 fallback docs; w2/w3 docs present. Numeric float64; no exact cert; no
all-n proof; corridor unchanged.

Read: PHASE41_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_LP_setup/, w2_vertex_sampling/, w3_P6_theory/,
w4_local_mixtures/, w5_phase41_audit/.
