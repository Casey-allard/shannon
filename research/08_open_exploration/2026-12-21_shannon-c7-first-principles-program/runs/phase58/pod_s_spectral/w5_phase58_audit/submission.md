# w5_phase58_audit — Phase 58 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-234** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baseline/first-order data recorded; no Phase58 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase58_baselines.json`, `outputs/verify_phase58_audit.json` (valid JSON).

## Known baseline
n9 C1 vertex D41 Rφ=.429682791149129,R2=.26145148765147974,RJ=.20262957313767238,Rfull=−.04714444252055805. Phase48 all342 single-coset directions positive slopes (C1 min dRφ8.9645,dR2 1.947; C0 min5.552/2.026);104 perturbations none below; SLSQP k3,5,8 above; dense343 not run.

## Pending
No Phase58 Hessian/curvature formulas/eigenvalues/KKT/local-search q candidates or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3/w4 present; w1 pending)
w4:342 pure rays curvature all negative min−103.757,max−55.474,median−92.846,slopes min5.078;150 random tangent vHv all negative min−316.101,max−240.298,median−281.797; line searches small t all above vertex;best vertex .429682791149/.261451487651,no lower/no≤0. w2:2401 evals best vertex;342 slopes5.342–7.999 positive;342 curvature−351.396..−137.825;ray min .440754565;midpoint min1.145225;11 supports33 SLSQP/hillclimb none below. Raw magnitudes differ across workers (normalization), signs agree flagged. w3:g.v>0 all rays⇒strict first-order min;critical cone empty/vacuous; ray expansion negative curvature only remote t>2g.v/|vHv|;quartic−600..−2780 no lower. w1 pending; semi-audit; no finite-only Θ claim.

## w1 ray_nonanalytic output audited — log singularity
all342 pure rays: slope(t)=A+C_log log(1/t)+Bt; R=R0+At+C_log t log(1/t)+.5Bt². All C_log>0 (.642822048–1.000026314),A .596769106–2.648237286,max resid .0006046; slope t1e−7 11.92–17.73,t3e−4 6.77–9.72. Effective f″~−C_log/t→−∞; NO finite C² Hessian, standard second-order KKT inapplicable; negative curvature unbounded log/cusp dominated by positive t log(1/t) rise. w2/w4 finite curvatures are effective finite-step not true Hessian, magnitudes normalization-dependent. Still no lower/Rφ≤0; w3 critical cone vacuous; w1 README pending; semi-audit; no finite-only Θ claim.

## w1 hessian_C1 docs/outputs confirmed
Examples c11 11.9249@1e−7→6.7748@3e−4,c25917.7336→9.7159; generalized f″~−C_log/t −64282..−100003@1e−5,−6.43e6..−1.00e7@1e−7; Phase48 eps1e−5 finite-window secant, w2/w4 finite curv t-dependent divergence not eigenvalues. 10 multi-coset C_log .86935–.97335>0;342 rays×10 t and336 multi evals≥vertex; best vertex .429682791149/.261451487651; no lower/no Rφ≤0; strict non-C² local min; semi-audit; no finite-only Θ claim.
