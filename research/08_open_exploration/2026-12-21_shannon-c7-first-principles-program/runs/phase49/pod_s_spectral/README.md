# Pod S — Phase 49 (`c7-pod-s`, task-216, tree-6be26c8968d658d3)

Focus: weighted finite-state transition graph from observed conditional row
types; min cycle mean/non-closure; seek Rphi≤0/cycle counterexample. No
finite-only Θ claim.

**FINAL: Graph-level NEGATIVE min cycle mean/negative cycle EXISTS, but NOT a
realizable P_n Rphi≤0 counterexample. Actual crystal Rphi all positive; no
Rphi≤0/no new realizable R2≤0 in Phase49.** Cost h(R)=φ(C)−Pnonzero·L,
L=ln(1/u1)=.58886260576168; Rphi=Σ_i E[h]. w2:12 crystals,134 types,38845
edges,298 pairs, closure true; **min cycle mean −.5888626057616796 at observed
self-loop type0=(0,0,1) deterministic nonzero h=−ln7; 50 negative simple cycles
len≤12;29 negative-h types.** w3 C0 D39 graph V18,E51 min−.588862606 selfloop
id6; actual Rphi .516431575>0. w4 independent 85 types,212 edges,22 negative-h;
Karp min−.5888626057616761; cycles [6]−.5888626,[6,8]−.409860690658,
[6,4,31]−.175371320068,72→31→6−.016872202759. Realizability: trie acyclic; type
graph merges depths/crystals; type0 runs finite max4–10; self-edge occurrences
finite; path h sums negative (min n18−6.96) but probabilities give positive
Rphi all crystals .296847–1.032863. Negative cycle is abstract type-merging
artifact needing infinite forced nonzero zero-mass tail/incompatible suffix;
not physical; no consistent invariant Markov flow. w5 semi-audit final pass:true,
audit_complete:true (semi-audit; checked graph weights/cycles; flagged no
realizable Rphi≤0). w2/w3/w4 docs present; w1 script only/no outputs fallback.
Float64; no exact cert; no all-n proof; corridor unchanged.

Read: PHASE49_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_graph_n9/ (INCOMPLETE), w2_graph_large/,
w3_cycle_theory/, w4_independent_cycles/, w5_phase49_audit/.
