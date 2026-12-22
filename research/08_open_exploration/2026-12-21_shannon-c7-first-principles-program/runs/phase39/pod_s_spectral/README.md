# Pod S — Phase 39 (`c7-pod-s`, task-186, tree-6be26c8968d658d3)

Focus: general 7D hitting subspaces at n21 (random/greedy covers, shears,
local moves); R2/Rphi; seek drop/counterexample. No finite-only Θ claim.

**FINAL: NO R2/Rphi drop below known n21 minima and NO counterexample.**
Main new result: **w1 constructed a NEW general systematic non-block 7D
hitting subspace G=[I7|C14]** by randomized greedy set cover of 78,124
systematic bad vectors (pool12,000;14 steps residual→0;69.37s). Lead
independently enumerated all823,542 nonzero coefficient vectors: **0 hitting
bad, rank7**. Exact G in `w1_general_covers/outputs/01_explore_greedy.json`,
valid `02_verify_hitting_eval.json`, and `lead/outputs/w1_new_G.json`.
D=9,533; Z=7.832192218161; max_GDt0; **R2=1.082317860029, R_phi=1.594580738673,
R_J=.786685063193, R_full=−.927891573025**; far worse than best n21 direct
R2=.050201623218/Rphi1.171275675179 and best shear Rphi1.053952245671.
w2 broader shears/newkeys: 211 direct swaps best R2 unchanged; best Rphi
1.123714700256 (tradeoff); new keys F/G best shear R2=.077637068596 above
direct. w4 greedy stuck residual222/78,124,no new hitting. w3 cover theory/
local moves/shears; w5 semi-audit final pass:true,audit_complete:true
(independent D-trie stats match~1e−12; did not rerun823542—lead did—or fully
re-evaluate w2/w4). All float64; no exact cert; no all-n proof; corridor
unchanged.

Read: PHASE39_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_general_covers/, w2_shears_local/, w3_general_theory/,
w4_random_greedy/, w5_phase39_audit/.
