# Pod S — Phase 19 (`c7-pod-s`, task-127, tree-6be26c8968d658d3)

Focus: tangent lower bound −ln C≥tangent to reduce R_full≥0 at n=3 (and n=6
block) to cubic polynomial inequality on P_n; attempt symmetry-reduced
SOS/moment SDP or interval B&B/dual separation; seek certificate or
counterexample. No finite-only Θ claim.

Read: PHASE19_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_cubic_reduction/, w2_sos_moment/,
w3_bb_counterexample/, w4_tangent_theory/, w5_phase19_audit/.

Headline: correct tangent cubic Q_C0=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)
Σp_xp_yW a gives R_full≥Q/m². Known five-benchmark C0 interval intersection
[.402908845676,.405824366305]; maximin C0*≈.40488175 gives min normalized
LB +.00222476>0 (H/p_outer tie), known H×H .150592, uniform3 .856718. C0=1
fails H (−.037884); C0=C_H fails n6 p_outer (−.35716)/uniform6, but C0*
fixes known benchmarks. P3 random vertices/mixtures/coset lines positive at
C_H; no Q<0 at tested C0 on P3; no R_full≤0 counterexample. No SOS/moment SDP
was run (cubic→quartic, ~59,340 monomials, symmetry incomplete, p≥0
multipliers missing); no rigorous B&B/dual global lower bound; finite
pointwise intervals/scans only. w5 audit pass true empty discrepancies;
no global proof; corridor unchanged.
