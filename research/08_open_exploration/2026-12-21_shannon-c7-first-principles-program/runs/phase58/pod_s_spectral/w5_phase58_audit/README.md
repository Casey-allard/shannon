# w5_phase58_audit — Phase 58 Hessian/curvature/local-search audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-234** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase58/pod_s_spectral/w5_phase58_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baseline/first-order data recorded; no Phase58 worker outputs at audit time.

## Known baseline / Phase48 first-order
- **n9 C1 vertex:** D41, Rφ=.429682791149129, R2=.26145148765147974, RJ=.20262957313767238,Rfull=−.04714444252055805; C0 Rφ=.5164315747890063,R2=.006290758767102833.
- Phase48: all342 single-coset directions eps1e−5 positive slopes — C1 all dRφ>0 min8.9645(c11),dR2>0 min1.947(c125); C0 all dRφ>0 min5.552(c193),dR2>0 min2.026(c154). 104 multi-coset perturbations per base none below vertex; SLSQP k3,5,8 (2 starts) all above vertex, C1 best .429689492894. Dense343 optimization not run. C1 is best known Rφ .429682791149129.
- Semantics: fixed K; q on F7³ cosets; p_q(y)=q_{Ky}/|K⊥|; vertices unit cosets.

## Pending
No Phase58 w1/w2/w4 Hessian/curvature computations (finite-difference formulas, ray curvature signs, negative eigenvalues/directions, second-order KKT) or local-search q candidates, or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3/w4 present; w1 pending)
- **w4:** all342 pure-ray curvature negative count342,min−103.757(c257/142),max−55.474,median−92.846; slopes min5.078. 150 random tangent dirs all vHv negative min−316.101,max−240.298,median−281.797. Line searches at small t(.001,.003,.01,.03) all above vertex; best_overall vertex Rφ=.429682791149,R2=.261451487651; below_base false,Rφ≤0 false; wall44.2s.
- **w2:** 2401 evals19.2s; best vertex delta0; all342 slopes positive5.342–7.999, fitted curvature all negative −351.396..−137.825; ray min Rφ=.440754565; midpoint min1.145225;11 supports33 SLSQP starts+sparse hillclimbs none below.
- **Normalization discrepancy flagged:** raw slope/curvature magnitudes differ across Phase48/w2/w4 (Phase48 C1 min8.9645 vs w2 5.342–7.999 vs w4 min5.078; curvature w2−351..−138 vs w4 min−103.757 etc); signs agree; likely direction normalization/finite-diff step; do not compare raw magnitudes across workers.
- **w3 theory:** g_c=F_c−F0>0 ⇒ strict first-order local min regardless Hessian; second-order necessary on critical cone {v≥0,g·v=0} empty/vacuous; ray f(tv)=f0+t g·v+.5t²vHv; negative curvature with g·v>0 lowers only remote t>2g·v/|vHv|; quartic curvature −600..−2780 mixed/multi; no lower over tested t. Qualitative sound; negative curvature does NOT contradict first-order local min.
- **w1 pending scripts only.** No lower Rφ/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 ray_nonanalytic output audited — log singularity supersedes finite-Hessian picture
- w1 `01_ray_nonanalytic.json` present (README/submission pending/fallback). Fit model for all342 pure rays: slope(t)=A+C_log log(1/t)+B t; R(t)=R0+A t+C_log t log(1/t)+0.5B t² approx, t∈[1e−7,3e−4].
- **All342 C_log>0, range .642822048–1.000026314; A range .596769106–2.648237286; max slope residual .0006046**. slope at t=1e−7 range11.92–17.73; at t=3e−4 range6.77–9.72.
- Implication: slope→+∞ logarithmically as t→0; **effective f″~−C_log/t→−∞**; **no finite C² Hessian at vertex; standard second-order KKT inapplicable.** Negative curvature is unbounded cusp/log singularity, not finite negative Hessian eigenvalues; dominated by positive t log(1/t) rise (A+C_log log(1/t)>0). Still no local/remote lower found.
- w2/w4 finite-difference negative curvature values are **effective finite-step curvatures**, not true local Hessian; raw magnitudes differ across workers (flagged). w3 critical cone {v≥0,g·v=0} empty/vacuous if g>0. No Rφ<.429682791149129 and no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 hessian_C1 docs/outputs confirmed (further details)
- w1 README/submission/summary/01_ray_nonanalytic/02_general_curvature_search present. Examples: c11 secant11.9249@1e−7→6.7748@3e−4; c25917.7336→9.7159. **Generalized f″~−C_log/t**: −64282..−100003 at1e−5; −6.43e6..−1.00e7 at1e−7. Phase48 eps1e−5 slopes are finite-window secant slopes, not true derivative; w2/w4 finite negative curvatures are t-dependent divergences, not finite Hessian eigenvalues.
- **10 random multi-coset directions C_log .86935–.97335>0**; all342 rays×10 t values and336 multi-coset/t evals stay ≥ vertex; best vertex .429682791149(R2 .261451487651); no lower/no Rφ≤0. Vertex is strict non-C² local min with infinite positive first-order/log barrier; critical cone empty/vacuous. Semi-audit; no finite-only Θ claim.
