# Pod S — POD_REPORT (Phase 22)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-135` |
| Phase | 22 — broader global/multistart search for Q_C0*/R_full negativity |
| Write scope | `runs/phase22/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-22 complete |

## Verdict
**No Q_{C0*}<0 point, no R_full≤0 point, and no value below H baseline found** in broader P3/P6 multistart/extreme-point/hyperplane/product/mixture search. Best normalized Q remains **H n3** .002224737470 at C0*=.404881748688 (w4/w1/w2; p_outer .002224811229, H×H .150591726) or H/p_outer tie .002224761133 at w3 C0*=.404881769889. All **8 allowed P6 hyperplane-minimizer orbits** positive; min p_outer-like (1,1,2,2,3,3) L=.002224811229, next .0174585, product line .45537; weight sums Z=12.6035613368, counts81–105. P3 134 LP vertices min at H/support49; 100 mixtures min H; 60 H rays min .002429727>H; valid SLSQP all ≥H (invalid diverged negative-mass runs filtered); 40 random LP vertices support125 min Q=.40565; reweighted min .38060; 200 low-coset mixtures min .05630; 780 P3×P3 products positive (lowest .03989162 uniform×uniform); H×H→p_outer ray positive; second-K mixtures positive. w5 re-audit pass true, audit_complete true; discrepancies only invalid negative-mass SLSQP artifacts and resolved w4 support note. **Numeric only; no global proof; no counterexample; no finite-only Θ claim.**

## Key results
- w1: 134 vertices min H .002224737470/support49; 100 mixtures min H; H rays min .002429727; valid SLSQP uniform .856718, H_eps H-type .00222473744–.46, random vertices .25848–.30192; invalid diverged negative-mass excluded; best valid near-H .002224737436 p_min−1.12e−13 numerical.
- w2: 19608 lines→29 orbits→8 allowed K6 hyperplanes all positive; min p_outer .002224811229; ray .150687→.002224811; products780 positive lowest .03989162; second-K mixtures positive.
- w3: 56 coset supports size49 baseline; 40 LP vertices support125 min Q=.405652633; reweighted min .380595123; 200 mixtures min .05629744; n6 8×8 hyperplane products .150591718695; no negative.
- w4: 8 pattern table all positive min p_outer; P3 extremes; mixture/product identities; no counterexample.
- w5: re-audit pass true audit_complete true; invalid SLSQP artifacts/w4 note flags; no genuine below baseline.
- Lead: independent K6 class enumeration/ray L values; synthesis.

## Blockers
No counterexample; global Q≥0/R_full≥0 proof/certificate open (Phase21 full586 Handelman numerically infeasible); search nonexhaustive (min-support vertex not proven, general nonproduct P6 mixtures C_full gap); numeric only; invalid SLSQP artifacts filtered; no finite-only Θ claim; corridor unchanged.

Files: PHASE22_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_p3_multistart/, w2_p6_search/,
w3_extreme_faces/, w4_theory_structured/, w5_phase22_audit/.
