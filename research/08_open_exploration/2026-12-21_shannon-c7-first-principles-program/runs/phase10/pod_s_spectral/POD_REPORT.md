# Pod S — POD_REPORT (Phase 10)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-97` |
| Phase | 10 — u1-face collision bound proof sprint |
| Write scope | `runs/phase10/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-10 complete |

## Verdict
No proof and no counterexample for strong collision `||p||²≤7^{-2n/3}`, weak
collision `||p||²≤θ^{-17n/16}`, or weak entropy gap `H≥(17/16)L_n` on
`P_n=ker R_n∩Δ` at u1. All known points pass weak targets; p_H n=3 saturates
strong collision `1/49`, H=2ln7. New structure: exactly 8 allowed Fourier
lines/0 planes ⇒ 56 hyperplane-coset minimizers spanning ≤55 of 218 face
dimensions; p_H isolated under single swaps (14,406 supports, 0 feasible);
max-atom LP n=3 is θ^{-3}=.027384>1/49 at support125 vertex H4.509; n=2
max-atom vertex H2.97446; max-atom fill entropy bound n=2 2.40165>L2 but
<17/16L2=2.54843. Corrected degree-2 copositive S+N SDP (minimize c) gives
c_min=θ^{-2}=.0908519723>target .0746797 (infeasible at target), too weak;
literal maximization of c is trivial/unbounded. No higher-degree SOS
certificate. No counterexample n≤4. w5 audit pass=True with two caveats.

## Key results
- w1: corrected copositive SDP c_min=θ^{-2} (SCS .0908519722814, CLARABEL
  .0908519729058), target infeasible; earlier unbounded was objective direction
  bug; higher-degree not completed; no counterexample.
- w2: 8 lines/0 planes/56 cosets; p_H single-swap isolation; max-atom LPs
  n2/n3; n3 collision ascent best p_H; n4 products pass; no counterexample.
- w3: max-atom fill entropy bound n2 2.40165>L2 by .003125 but
  <17/16L2=2.54843; 1500 vertices minH2.846534 maxcoll.06317316; relaxations
  ~.09085 too weak; no counterexample.
- w4: weak target ||p||²≤θ^{-17n/16}; margins n1 .230851<.279650, n2
  .063173<.078204, n3 .020408<.021870; max-atom obstruction; SOS kernel
  obstruction; no proof.
- w5: audit pass; target infeasible for copositive SDP; literal max c trivial
  unbounded (M=−λbb^T,S=0,N=−I+λ11^T gives c=λ); n3 p_H exact equality; no
  counterexample; two caveats flagged.

## Blockers
B1 strong collision/entropy floor all P_n; B2 weak entropy gap/weak collision;
B3 n=2 global cert; B4 n=3 support classification; B5 higher-degree normalized
copositive/SOS; B6 s>u1/Θ claim.

Files: PHASE10_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/(STATUS_NOTES.md,submission.md,README.md),
w1_copos_cert/, w2_counterexample_search/, w3_n2_cert/, w4_proof_structure/,
w5_phase10_audit/.
