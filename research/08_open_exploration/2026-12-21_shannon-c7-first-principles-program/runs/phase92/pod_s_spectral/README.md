# Pod S — Phase 92 (`c7-pod-s`, timeline solve-phase92, tree-6be26c8968d658d3)

Focus: EXACT subset DP over coordinate orders for current n18 D2069 (2^18) and,
if feasible, n21 D7721 (2^21); seek lower Rphi; propagate if improved. No
finite-only Θ claim.

**FINAL honest scope: n18 exact all2^18 subset DP COMPLETE independently by
w1/w2—NO lower;baseline `.8201487036600299` order-optimal up to rounding;
identity optimal;ways362880=9!;ΔN=0;no N18-driven propagation. n21 exact
all2^21 subset DP NOT completed: w3 C++ implemented all2^21/22,020,096
transitions/collision masks2,002,367, but cost phase≈7.84e9 prefix-block evals
did not finish after~2min and was halted;no exact n21 min/tie certificate;
ΔM pending/unverified. SUPPLEMENTAL CROSS-POD: PodE closed-lattice exact n21 DP states108506/edges1391517 reports opt equals identity/baseline within rounding (−8.88e−16); pod_v audit classifies exact float tie baseline,no strict genuine lower; tiny decimal diffs ulp sign-unstable; no new n21 record/no propagation. Pod S w3 full2^21 did not complete;w4 invalid. Heuristic full-D order search2540 evals (210 swaps,420
insertions,210 reversals,200 random perms,1500 hillclimb) found no lower,
identity best,baseline `.9468978101681191`;not global proof. w4 independent
exact_dp verifier INVALID (wrong minRphi11.409/bestcost15.154 vs true4.56522),
withdrawn;wrong output/binary/temp removed;no trusted w4 result. w5 pass:true,
audit_complete:true with explicit discrepancies. No verified lowering⇒records
unchanged;no Rphi≤0;corridor unchanged. Conditional propagation:ΔN affects
n27,n39,n48,n60 etc;ΔM would affect n21,n30,n48,n51,n57,n60,n42 etc by
ΔM+ΔN (n48),2ΔM+ΔN(n60),ΔN+2ΔM(n69);none triggered.**

Read: PHASE92_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_n18_exact_order_dp/, w2_n18_dp_audit/,
w3_n21_exact_order_dp/, w4_dp_independent_audit/ (INVALID withdrawal),
w5_phase92_audit/.
