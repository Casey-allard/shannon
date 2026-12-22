# Pod S lead submission — Phase 48 (task-213)

- Claimed task-213; same five workers under runs/phase48/pod_s_spectral/.
- **No genuine Rphi below n9 .429682791149 and no Rphi≤0 counterexample.**
  Best remains C1 n9bestRphi vertex .429682791149 (R2 .261451487651,RJ
  .202629573138,Rfull−.047144442521).
- w1 dense evaluator/directions (docs present): all342 single-coset rays at vertex increase
  both metrics eps1e−5. C0 min dRphi5.552(c193,Rphi.516487096770),min dR2
  2.026(c154,R2.006311023178); C1 min dRphi8.9645(c11,Rphi.429772436173),
  min dR2 1.947(c125,R2.261470959102).104 multi_perturb none below vertex
  (C0 bestRphi.5169270756;any_below_vertex_Rphi false,any_Rphi_le0 false,
  any_R2_le0 false). Sparse SLSQP softmax k=3,5,8: C0 best .516431576674, C1 best .429689492894 above vertex; sparse near-vertex C1 best .430301723918/R2.261602524051; full dense343 optimization not run due cost.
- w2 nine planes~3180 evals~15s sparse/SLSQP/pairs all vertex best; other
  vertices .477095115,..480685241,.481310714,.482648522,.483797850,.516431575;
  C1 .429682791139 ~1e−11 below baseline floating noise not genuine; no Rphi≤0.
- w4 six planes3168 evals wall37.9s: all342 rays strictly positive Rphi slope
  every plane (C1 min8.9063,C0 4.8549,shears5.1344–7.2004,negative0); sparse
  k≤8×30 Dirichlet+NelderMead k=2,3,4 never lower. C1 best q≈δ231 weights
  [.9999999999999943,5.686e−15] Rphi.4296827911491268 vs base.429682791149131
  diff−4e−15 — below_n9_Rphi:true pure floating artifact NOT genuine; Rphi_le0
  false; no R2≤0. Other planes at vertices.
- w3: all vertices translation-equivalent; near-vertex slopes positive;
  nonconvex interior humps (pair midpoints,C1 etc;uniform q R2 6.332394697,
  Rphi6.659396020); no interior dip below vertex in prior2825+5730 nor Phase48;
  nonconvex multi-direction dips not excluded,global proof absent. Rigorous
  φ(C)≥−lnC⇒Rphi≥R2 always; equality iff every conditional uniform on support
  a.s.; gaps C0 .510140816,C1 .168231303; no uniform bound/no all-n proof.
- w5 semi-audit final pass:true,audit_complete:true; audited w1/w2/w4/w3;
  flagged below_n9:true and 1e−11 as floating artifacts not genuine; semi-audit
  only (values/directions from summaries,no full independent recompute).
- Open: no genuine Rphi below n9/no Rphi≤0; w1 dense optimization pending;
  w2/w4 sparse/SLSQP vertex-limited; global Δ343 proof absent; nonconvex
  interior dips not excluded in principle; float64 only; no exact/interval
  cert; no all-n proof; no finite-only Θ claim; corridor unchanged.
