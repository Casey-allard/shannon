# Pod S — POD_REPORT (Phase 21)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-132` |
| Phase | 21 — assemble/solve 586-orbit degree-3 Handelman LP for Q_C0*≥0 on P3 |
| Write scope | `runs/phase21/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-21 complete |

## Verdict
**Full 586-orbit degree-3 orbit-sum Handelman LP is numerically INFEASIBLE** on sampled P3 points, independently w1 and w2; rank of 586 orbit-sum restrictions = **137** (449 dependencies). w1: M_train180 rank137, HiGHS Infeasible, Farkas b·y=−.002835554827<0, min Aᵀy≈−1.7e−18. w2 independent A140×586 rank137: raw q·y=−.001307884884<0,min Aᵀy≈−8.7e−19; **rounded y/1000** has q·y=−.001223983704<0 and **min Aᵀy=+1.184395e−9>0**, with interval tolerances eps_q<1.13053378e−5, eps_A<1.09396780e−11. **Max uniform slack t*=−.361498095487** for A c+t·1=q,c≥0; **minimax residual s*=2.181555022×10−5**; sign(y) fails. w5 re-audit **pass true, audit_complete true, discrepancies empty** with numerical-only caveat. No exact rational/algebraic/interval proof yet (float samples). **No Q_C0*<0 counterexample** (w3 min +.002224761133 at H/p_outer tie; H first-order min +2.5146266578; SLSQP all≥H). Degree≤3 symmetry-reduced Handelman certificate ruled out numerically; higher degree/other cert or Q<0 still open. No R_full≥0 proof; no finite-only Θ claim.

## Key results
- w4: all586 orbit data; counts[1,1,20,564], size sums[1,343,58996,6784540]; rank137 at600 points, svmax34.79262,svmin1.71e−19; coefficients nonunique mixed296 neg/290 pos, residual7.3e−14 not cert.
- w1: full586 LP infeasible; Farkas y length180 b·y=−.002835554826845,minAᵀy=−1.7347e−18,||y||2=11.825858,||y||1=149.4145; A,b not persisted. Restricted41(rank21) also infeasible superseded.
- w2: independent full586 infeasible; rounded rational y/1000 strict; error tolerance; slack t*=-.361498095487; underfit trivial1.2514463; overfit unbounded; minimax residual2.181555e−5; degree2 LP infeasible superseded.
- w3: no Q<0; known min H/p_outer .002224761133; H tangent LP min+2.5146266578>0; SLSQP H=.002224761, uniform=.856718, random vertex1→.270833>>H; 3 starts incomplete; p_t/Phase19 positive; no explicit separating p.
- w5: re-audit pass true; independently verified w2 raw/rounded Farkas and rank137 on saved A140,q; w1 signs consistent (matrix absent); w4 data consistent; w3 no negative; numerical-only caveat.
- Lead: independent minimax residual s*=2.181555e−5 from saved w2 A140,q140.

## Blockers
Exact rational/interval Farkas proof not completed (float samples; tolerances given but not rigorously bounded; w1 A absent); degree≤3 ansatz fails; degree4+/SDP/other cert not attempted; no explicit p∈P3 with Q<0/explicit point separation (Farkas separates sample value cone, not a point); full Hessian/global search incomplete; no finite-only Θ claim; corridor unchanged.

Files: PHASE21_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_handelman_assemble/, w2_gram_or_dual/,
w3_counterexample_check/, w4_orbit_assembly/, w5_phase21_audit/.
