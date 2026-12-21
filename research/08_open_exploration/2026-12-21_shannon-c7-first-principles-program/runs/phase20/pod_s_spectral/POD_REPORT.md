# Pod S — POD_REPORT (Phase 20)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-130` |
| Phase | 20 — actual symmetry-reduced SOS/Handelman certificate for Q_C0*≥0 on P3 |
| Write scope | `runs/phase20/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-20 complete |

## Verdict
**No actual SOS/Handelman certificate, no rigorous dual gap, and no explicit separating direction/counterexample Q_C0*<0 found.** Null certificate result with exact formulations/size obstructions plus strong local/sample evidence: normalized `Q_C0*=1−lnC0*−C_full/C0*−target` min **+.002224761133** at H and p_outer tie (C0*=.404881769889; w4 C0*=.404881748688 gives H .002224737484, p_outer .002224811201); H×H .1505917, uniform3 .856718, known points positive. **H first-order optimal over P3 tangent cone:** analytic gradient LP min ∇Q(H)·d=**+2.5146266578>0** (HiGHS optimal, residual7e-13); along minimizing direction Q rises to .117007 at t=.05. 30 random vertices, 39 candidates, mixtures, coset lines and p_t n6 ray all positive at C0*; no Q<0 found. No SLSQP multistart/full Hessian at C0* (w1 boundary H status4), no interval B&B global bound. Phase19 w1 "no fixed C0 works globally" corrected: C0* makes known five benchmarks positive (H min, p_outer near active). w5 audit pass true, discrepancies empty with SOS/p_t gaps flagged.

## Formulations/size obstructions
- **w1 prospective Handelman (not assembled/solved):** p=pH+Bz,z∈R218; g_i=p_i≥0; degree3 `Q_C0*(z)=Σ_{|α|≤3}c_αg(z)^α,c≥0`; G=F7³⋊(sign flips×S3) order16464; Burnside monomial orbits degree0..3 [1,1,20,564], cumulative **586 nonnegative orbit variables** vs~6.8M nonsymmetric. Not done: expand orbit sums in invariant z basis/match Q; no LP/SDP run/objective/status/gap/dual.
- **w2 sparse Gram/SDP not run:** P3 dim218,rank125,343 ineq; Q cubic→quartic; degree2 monomials in343 vars **59,340**; dense Gram symmetric entries **1,760,647,470**; translation orbits174=1 trivial+173 regular ⇒ invariant Gram **5,162,667** quadratic variables before hyperoctahedral blocks; no sparse SDP run; Handelman degree3 LP monomials C(346,3)=**6,843,880** not attempted; p≥0 multipliers missing; primal/dual None, gap None, no PSD/rational/infeasibility proof.
- **w4 symmetry counts:** G order16464, Burnside13 cycle types; ambient monomial orbits d0..6 =1,1,20,564,38276,2,501,992,143,834,916; cumulative≤4=38,862 (before affine ideal reduction; smaller not computed); symmetry alone insufficient; near-tight margins need face/KKT reduction.

## Local/search evidence
- w3 H tangent LP min derivative +2.5146266578>0; d_H saved; t=1e-4 Q .00247618/Rfull .08138961; .001 .00473492/.08263568; .01 .02692572/.09514436; .05 .11700703/.15135701 increasing. w4 H→uniform L rises .00224629(1e-5),.00244026(1e-4),.00437839(.001),.02360440(.01),.200738(.1),.856718(1).
- w1 SLSQP at C0*: uniform .8567184096; .99H+.01uniform .002224737469 at H status4 boundary; random starts .2322,.2485,.2707;30 random vertices L∈[.445691,.554270]; no valid negative.
- w2 39 candidates at C0*=.40488175 all positive, min H .00222473893476.
- Lead p_t n6 L at C0*: .001 .1506874,.01 .1514915,.1 .1542393,.5 .0884482,1 .002224808; H×H .150591726; positive.
- w3 no SLSQP/multistart/full Hessian at C0*, no B&B, no explicit separating direction; n6 nonproduct C_full not recomputed by w3 (lead stored values positive).

## Blockers
Actual certificate unbuilt (586-var Handelman/5,162,667-var sparse Gram); no rigorous dual/separation/counterexample; no global/second-order/B&B proof; n6 nonproduct C_full mixtures gap; near-tight margin .00222476; no finite-only Θ claim; corridor unchanged.

Files: PHASE20_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_sos_handelman/, w2_sparse_gram/,
w3_counterexample/, w4_symmetry_theory/, w5_phase20_audit/.
