# Pod S — Phase 101 (`c7-pod-s`, timeline solve-phase101, tree-6be26c8968d658d3)

Focus: independently attack exact P1max(B)=max_{ℓ∈W*}Pr(ℓ(y)=±1) and full
gain bound for B=n21,n24new,n30new; prove P1max≤p* or find actual
counterexample. **Recurrence-only, not Θ overclaim.** Corridor unchanged.

**FINAL: no counterexample P1>p* found; exact rational/ILP/BnB proof NOT closed.**
Best found P1 all below p*=.5260475418008436: n21 `.4968534945908336` (coord
e10; margin−.029194), n24new `.49845663482408276` (support2; margin−.027591),
n30new `.5101904411334426` (coord e22; margin−.015857). Full costs all above
target/γ: n21 .946602015266923>target.946584634992052; n24
.951597682026>R0 (π±2 mass .0632865, effective gain/δ−7.894); n30
.946594075299>target (effective p .5101904411333<p*). Coverage: exhaustive
coordinates/weight2 (n21), all supports≤2 and 600 random triples (n30), all
support≤3 2024 triples (n24), plus dense SA; w3 n30 RREF SA .499164 underperforms
known best .51019044 (not counterexample); w2 initial wrong Z was diagnostic only
and corrected. w5 pass:true,audit_complete:true; w1 second forced enum pending.
Recurrence-only;no finite-only Θ;corridor unchanged `3.2588407547461085 ≤ Θ(C7)
≤ 3.3176672073940954`.

Read: PHASE101_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_p1_exact_n21/, w2_p1_exact_n24_n30/,
w3_counterexample_p1/, w4_ilp_bnb_gain/, w5_phase101_audit/.
