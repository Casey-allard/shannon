# Pod S — POD_REPORT (Phase 19)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-127` |
| Phase | 19 — tangent cubic Q_{C0} for R_full≥0; SOS/B&B attempt |
| Write scope | `runs/phase19/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-19 complete |

## Verdict
Correct tangent cubic `Q_{C0}=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a`, normalized `Q/m²=1−lnC0−C_full/C0−target`; `R_full≥Q/m²`. At C0=1 H Q/m²=−.03788423; at C_H=.587847 H Q/m²=+.08125121=R_full(H). Known benchmark C0 intervals intersect **[.402908845676,.405824366305]**; maximin **C0*≈.40488175–.40488177** gives **min normalized tangent LB +.00222476>0** (H/p_outer tie); at C0* known H×H .150592, uniform3 .856718, p1 .013350, p2 .161684, p1³ .607571, p1⊗p2 .463269. At C_H, n6 p_outer Q negative (−.35716), uniform6 negative; C0* fixes known n6 benchmarks. **No SOS/moment SDP was run** (cubic→quartic, ~59,340 degree-2 monomials in 343 variables, symmetry reduction incomplete, p_x≥0 multipliers missing); **no rigorous interval B&B/dual global lower bound**—only exact pointwise intervals + finite scans. P3 random vertices/mixtures/coset lines Q_{C_H}>0 (min .31936 vertices, .36907 mixtures, H .08125); no Q<0 at tested C0 on P3; no R_full≤0 counterexample, no below-H point. **No global certificate; no counterexample.** w5 audit pass true, discrepancies empty (formula ambiguity noted; correct formula used).

## Key results
- w1: Q3 exact/analytic gradient; SLSQP H_eps→H, random vertices 30 Q/m²∈[.31936,.40640] at C_H; corrected p1³ values .509532/.464236; Cstar arbitrary midpoint clarified; no Q<0 at C_H/Cstar P3.
- w2: 39 P3 candidates positive; C0 grid best minimax .588 min .081251177 H; SOS/moment not run (size/symmetry obstruction; no primal/dual/gap/PSD/rational cert).
- w3: per-point intervals, common C0*=.404881769889 min .002224761133; 15 vertices min .332495,60 mixtures min .369073, coset lines min H .08125; n6 H×H/p_outer intervals; no B&B tree/rigorous global bound; finite sample only.
- w4: correct tangent normalization (assigned literal formula wrong); C0 intervals/maximin .4048817487 min .0022247375; Q not convex/SOS-like; n6 C_full multiplicative, target/R_full additive; P3 proof extends products incl H×H/uniform6, not nonproduct p_outer; L_C0 not multiplicative; known-only cert small margin.
- w5: pass true empty discrepancies; identity target=Ea ln<1e-12; Q≤m²R_full grid equality C0=C_full; all values verified; H×H mult/add; p_outer R_full2.18475050; formula ambiguity flagged.
- Lead: synthesis.

## Blockers
No SOS/moment certificate (Gram size/symmetry/multipliers); no rigorous interval B&B/dual global bound; no proof Q_C0≥0 on P3/P6, no Q<0 on tested P3 C0, no R_full≤0 counterexample; C0* known-benchmark margin only .00222476; C0=1/C_H fail some known points; n6 nonproduct global untested; no finite-only Θ claim; corridor unchanged.

Files: PHASE19_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_cubic_reduction/, w2_sos_moment/,
w3_bb_counterexample/, w4_tangent_theory/, w5_phase19_audit/.
