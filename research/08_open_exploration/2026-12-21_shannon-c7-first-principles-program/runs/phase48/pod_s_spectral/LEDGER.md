# Pod S — Phase 48 LEDGER (task-213, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BI1 | w1 dense directions | NUMERIC | Dense q evaluator valid C0/C1 vertices; all342 rays eps1e−5 positive both metrics: C0 min dRphi5.552(c193,Rphi.516487096770),min dR2 2.026(c154,R2.006311023178);C1 min dRphi8.9645(c11,Rphi.429772436173),min dR2 1.947(c125,R2.261470959102);104 multi_perturb none below vertex; sparse SLSQP softmax k=3,5,8: C0 best.516431576674,C1 best.429689492894 above vertex; sparse near-vertex C1 best.430301723918/R2.261602524051; full dense343 optimization not run; docs present. |
| BI2 | w2 nine planes | NUMERIC/no improvement | ~3180 evals sparse/SLSQP/pairs; all best at vertex; C1 .429682791139(~1e−11 noise)/.261451487651; other vertex Rphi/R2 list in BLOCKER; no plane vertex lower C1; no Rphi≤0. docs present. |
| BI3 | w4 six planes | NUMERIC/no improvement | 528 each=3168 wall37.9s; all342 rays strictly positive Rphi slope every plane (C1 min8.9063,C0 4.8549,shears7.2004,5.1344,4.9819,6.2638;neg0); sparse/NelderMead never lower; C1 .4296827911491268−4e−15 floating artifact flagged; Rphi_le0 false; docs present. |
| BI4 | w3 theory | VERIFIED | vertices translation-equivalent; near-vertex slopes positive; nonconvex interior humps; φ≥−lnC⇒Rphi≥R2; equality iff uniform support; gaps C0.510140816,C1.168231303; no uniform bound/global proof; no all-n; docs present. |
| BI5 | w5 semi-audit | pass:true | final pass:true,audit_complete:true; audited w1/w2/w4/w3; flagged below_n9:true and 1e−11 as floating artifacts not genuine; semi-audit only. |
| BI6 | Open | OPEN | No genuine Rphi<n9/no Rphi≤0; w1 dense optimization pending; sparse/SLSQP vertex-limited; global Δ343 proof absent; nonconvex interior dips not excluded;float64 only;no exact cert;no all-n proof;no finite-only Θ; corridor unchanged. |

## One-line outcome
No genuine Rphi below n9 .429682791149/no Rphi≤0. All342 coset rays increase Rphi/R2 for C0/C1; w2 nine planes all vertex best; w4 six planes all342 slopes positive, sparse/NM no lower; w4 below_n9:true only−4e−15 rounding at weight5.7e−15, w2 1e−11 noise. w1 dense optimization pending; w5 pass true;φ≥−lnC⇒Rphi≥R2;float64;no all-n;corridor unchanged.
