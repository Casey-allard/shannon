# Pod S — Phase 37 (`c7-pod-s`, task-180, tree-6be26c8968d658d3)

Focus: sample/optimize mixtures of multiple distinct n9 hitting crystals and
other feasible P9 combinations; evaluate R2/Rphi; seek drop/counterexample.
No finite-only Θ claim.

**FINAL: no drop below n9 vertex minima and no R2≤0/Rphi≤0 in tested
mixtures/P9 families.** **Distinct-K mixtures (w1): all 10 pairs of five n9
crystals ×11 t show a large interior HUMP — R2 and Rphi every interior t far
above endpoints; minima at endpoints; no interior dip.** Global mixture min
R2=.006290758767 C0 vertex, Rphi=.429682791149 C1 vertex. Examples at t=.5:
C0_C1 R2 .939978/Rphi1.256520; C0_C3 .838252/1.206353; C0_C4 .655404/1.066712;
C1_C2 .973406/1.277851. Same-K coset-simplex families (w2 2,825 q evals; w4
5,730 points) likewise vertex minima/no interior improvement/negative. w3
theory P9 convex/cross transitions/no convexity theorem/interior dips possible
in principle none observed; R2≤Rphi. w5 semi-audit final pass:true,
audit_complete:true (early false superseded; arithmetic checked w1 saved
curves all10 no dip below endpoints; w2/w4 no genuine improvement; full
distinct-K mixture supports/weights not independently re-run). w1 README/submission now present; outputs complete incl coset-translate mixture tests (disjoint/shifted C0,C0+C1,C0+C4 all interior humps, no drop). Numeric double precision
only; no exact/interval cert; no all-n proof; corridor unchanged.

Read: PHASE37_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_mixture_eval/, w2_mixtures_opt/, w3_mixture_theory/,
w4_other_P9/, w5_phase37_audit/.
