# Pod S — POD_REPORT (Phase 18)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-124` |
| Phase | 18 — optimize R_J/R_full over P_n at u1 and n6 face |
| Write scope | `runs/phase18/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-18 complete |

## Verdict
**No point with R_J or R_full below H n3 (.081251211089) or ≤0 found.** H n3
R_J=R_full=R2=.081251211089; H×H n6 doubles .162502422177. All tested P3/n2
vertices/mixtures/lines and n6 products/ray/mixes positive and at/above
H/H×H. p_outer (support16807): R_J=2.239112263965, R_full=2.184750497754
(R_full<R_J<R2 here); p_t ray monotone increase with positive finite slopes:
t=.001 R_J/.R_full .164654/.162946; .01 .184076/.167109; .1 .383778/.225844;
.5 1.364236/.911102; 1 2.239112/2.184750; secant slopes positive. Theory:
R_J/R_full finite positive first slopes at H (no φ-type +∞ barrier); R_full
can be lower than R_J/R2 along mixture rays (more dangerous scalar target)
but still rises from H. **No global proof; sample limits only; no
counterexample.** w5 audit pass true, discrepancies empty. No finite-only Θ.

## Key results
- w1: n3 analytic gradients, SLSQP returns H (tiny below tolerance flagged);
  random vertices min R_J=.4849,R_full=.412435; H→uniform slopes +2.191/+1.186;
  H→12 vertices min +1.6407/+1.0447.
- w2: extended sparse n6 evaluator H×H0.93s,p_outer7.4s; H×H .162502422 both;
  p_outer2.239112263965/2.184750497754; p_t ray full table positive/monotone.
- w3: n3 12 vertices min R_J=.50921,R_full=.47428;60 mixtures min .57580/.49898;
  7 coset lines min H; n2 local above p2; n6 R_J ray/mixes above; R_full
  nonproduct n6 not computed by w3.
- w4: R_J/R_full values/rays; finite positive slopes no barrier; R_full
  below R_J/R2 along H→uniform ray but rises; H×H product-ray slopes double.
- w5: audit pass true; independent values/hierarchy; no genuine below/≤0;
  SLSQP below is tolerance; p_outer heavy R_full matches w2/w4.
- Lead: synthesis.

## Blockers
No below-H/R≤0 point; global lower bound/proof unproved; sample limits only;
R_full not ordered vs R_J/R2 (more dangerous along rays); finite slopes/no φ
barrier; need global C_full/EC_i analysis or counterexample; corridor unchanged.

Files: PHASE18_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n3_rj_rfull/, w2_n6_rj_rfull/,
w3_scan_rj_rfull/, w4_rj_rfull_theory/, w5_phase18_audit/.
