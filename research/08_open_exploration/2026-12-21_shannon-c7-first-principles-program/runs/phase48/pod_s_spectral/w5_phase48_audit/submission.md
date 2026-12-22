# w5_phase48_audit — Phase 48 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-213** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Known baselines recorded; no Phase48 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase48_baselines.json`, `outputs/verify_phase48_audit.json` (valid JSON).

## Known baselines
C0 .006290758767/.516431574789 (D39); C1 .261451487651/.429682791149 (D41); C2 .271504684/.481310714; C3 .111998319/.480685241; C4 .125286164/.483797850. Semantics p_q(y)=q_{Ky}/|K⊥|, |K⊥|117649,q on F7³ cosets,q≥0,sum1; vertices unit cosets. Phase37 2825 q evals + w4 5730 same-K no interior lower. Targets Rφ<.429682791149 or Rφ≤0.

## Pending
No Phase48 w1/w2/w4 low-Rφ q candidates/gradients/continuous claims or w3 KKT/convexity outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
w1 dense: all342 single-coset directions per C0/C1 at eps1e−5 positive dRphi/dR2 (C0 min dRphi5.552,dR2 2.026; C1 min dRphi8.9645,dR2 1.947);104 multi perturb no lower. w2 9 planes~3180 evals vertex best C1 .429682791139 (~1e−11 float below base; not genuine), other plane vertices .4771-.51643. w4 6×528 evals: C1 q≈δ231 weights[.9999999999999943,5.686e−15] Rφ .4296827911491268 vs base .429682791149131 diff−4e−15 — **below_n9_Rphi:true is floating artifact at zero-weight boundary, NOT genuine drop**. w3 translation-equivalent vertices, positive slopes, nonconvex humps, Rφ≥R2, no global proof. No Rφ≤0, no genuine Rφ<n9 .429682791149; semi-audit from summaries; no finite-only Θ claim.

## w1 dense_simplex outputs now audited
CosetEval validated; C0 .006290758767/.516431574789,C1 .261451487652/.429682791149. All342 ray slopes positive both Rφ/R2 (C0 min dRφ5.5522,C1 min8.9645) strict first-order local min. 104 multi sparse per base none below vertex (C0 best Rφ .516927075558/R2 .006487230554; C1 .430301723918/.261602524051). SLSQP k3,5,8 2 starts all above vertex (C0 .516431576674,C1 .429689492894). Dense343 optimization not run; only sparse≤20 + rays/near perturbations. Semi-audit; no genuine Rφ<n9 or≤0; no finite-only Θ claim.
