# w5_phase48_audit — Phase 48 n9 coset-simplex low-Rphi audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-213** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase48/pod_s_spectral/w5_phase48_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baselines/semantics recorded; no Phase48 worker outputs at audit time.

## Known n9 coset-simplex vertices
C0 D39 R2=.006290758767,Rφ=.516431574789; C1 D41 R2=.261451487651,Rφ=.429682791149 (n9 Rφ-min); C2 D39 .271504684/.481310714; C3 D33 .111998319/.480685241; C4 D33 .125286164/.483797850.
Semantics: fixed K, q on Q=F7³ cosets (343), p_q(y)=q_{Ky}/|K⊥|, |K⊥|=117649; q≥0,sum1; vertices q=unit cosets; p∈P9 convex. Phase37 2825 q evals / w4 5730 same-K points found no interior below vertices. Targets: Rφ<.429682791149 or Rφ≤0.

## Pending
No Phase48 w1/w2/w4 low-Rφ q candidates (weights/support cosets/K membership, independent R2/Rφ/RJ/Rfull), gradient/continuous/local search claims or w3 KKT/convexity outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
- **w1 dense evaluator valid:** all342 single-coset directions at eps1e−5 — C0 all dRphi>0 min5.552(c193),dR2>0 min2.026(c154); C1 all dRphi>0 min8.9645(c11),dR2>0 min1.947(c125); multi_perturb104 evals none below vertex; optimization maybe pending. No Rphi≤0.
- **w2 9 planes ~3180 evals** sparse/SLSQP/pairs: all vertex best; C1 .429682791139 (float ~1e−11 below base; not genuine); other plane vertices .47709511504,.4806852414,.4813107135,.4826485222,.4837978496,.5164315748. No interior improvement.
- **w4 6 planes×528 evals:** reported best C1 q≈δ231 weights[0.9999999999999943,5.686e−15], Rφ=.4296827911491268 vs base .429682791149131 diff−4e−15. **below_n9_Rphi:true is floating artifact at zero-weight boundary (second weight5.7e−15), NOT a genuine drop.** No interior improvement; no Rφ≤0.
- **w3:** all vertices translation-equivalent; near-vertex slopes positive; nonconvex interior humps; Rφ≥R2; no proof global minimum; no all-n claim. Qualitative consistent.
- **Conclusion:** no genuine Rφ below n9 .429682791149 and no Rφ≤0 found. Semi-audit caveat: values/directions/gradient claims from summaries; no full independent recompute; no finite-only Θ claim.

## w1 dense_simplex outputs now audited
- CosetEval Phase37 w4 validated: C0 .006290758767/.516431574789; C1 .261451487652/.429682791149; sparse top records match.
- All342 single-coset finite-diff ray slopes at vertex positive for Rφ and R2: C0 min dRφ5.5522(c193),C1 min8.9645(c11) → strict first-order local min both bases.
- 104 multi-coset near-vertex/random sparse perturbations per base: C0 best Rφ .516927075558,R2 .006487230554; C1 .430301723918,R2 .261602524051; none below vertex/≤0.
- SLSQP softmax k=3,5,8 (2 starts) sparse≤20 continuous: C0 best .516431576674 (near vertex),C1 .429689492894; all above vertex; no Rφ≤0/R2≤0.
- **Dense343-dim nonconvex optimization NOT run (cost);** only sparse≤20 continuous + all rays/near perturbations. No global dense claim. Semi-audit values.
