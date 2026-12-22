# Pod E — Phase 58 brief (goal round 57): directional second derivatives all342 coset rays and Hessian-vector/random directions of R_phi at n9 C1 q=δ0 (and sparse mixtures); test negative curvature/interior dips; seek lower R_phi

**Phase 58 · task-233 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase58/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Setup / prior

n9 Rphi-best plane C1 K rows `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]` (D41,R2 .261451487651,Rphi .429682791149). H-periodic densities `p_q(x)=q_{Kx}/|H|`, |H|=7^6=117649, quotient F7^9/H ≅ F7^3 size343, q∈Δ343. **q=δ0 (syndrome0) is uniform crystal baseline Rphi .429682791149**; q=uniform1/343 is uniform F7^9 with Rphi6.659396. Exact row law `K_x(x+d)=q_{s+Kd}W_d/Z0`, s=Kx syndrome, Z0=|H|θ^-9=2.415977352616; `Rphi(q)=Σ_i Eφ(C_i(q))−target(q)`. Phase48 tools/scripts: `runs/phase48/pod_e_entropy/members/c7-e-w1/scripts/c1_coset.py`, w4/w5 evaluators; Phase48 synthesis: all342 single-coset rays from C0/C1 strictly increase Rphi/R2, min C1 slope8.96; SLSQP/random best at vertex; no below baseline found. This phase is **second-order**: nonconvex Rphi may have negative directional second derivative even when first derivative positive; interior dips possible.

## Task

1. **All342 directional rays** from q=δ0: q(t)=(1−t)δ0+t e_g for each g≠0 (342); compute one-sided first/second derivatives at t=0+ of Rphi (and compare R2 target q-dependent) via high-precision finite differences / exact differentiation; classify sign D2; identify most negative curvature; evaluate Rphi along ray profiles/t∈(0,1], local minima/interior dips; seek below baseline .429682791149 or≤0. Also check sparse-support mixtures around δ0 (q=(1−Σt)δ0+Σ t e_g) and Hessian directions.
2. **Hessian-vector / random directions**: at δ0 boundary tangent differences (e_g−e_h, sum0) and at interior sparse mixtures q (e.g. two/multi-coset mixtures with positive weights: q=(1−t)δ0+t e_g at t values, uniform over k support etc). Compute finite-difference Hessian-vector products H v or second directional derivatives D²Rphi[v,v] for random v (sum v=0), coordinate/random directions; estimate negative eigenvalues/curvature; move along negative-curvature directions within simplex and re-evaluate exact Rphi; seek lower Rphi/interior dips.
3. Check accuracy: φ(C) piecewise/nonsmooth at C→1; choose h small and Richardson; report h values/consistency; distinguish numerical noise from true negative curvature. No approximate minima as claims; verify candidate lower Rphi exactly; no unconditional Theta.

## Tasks

1. **w1:** implement fast exact Rphi(q) evaluator/setup from prior; all342 ray first/second derivatives; negative curvature list/margins; ray profiles/interior dips; seek lower; report.
2. **w2:** Hessian-vector/random-direction finite differences at δ0 and sparse mixtures; negative curvature directions; local line search/optimization along them; seek lower Rphi; report.
3. **w3:** theory Rphi(q) derivatives/row law/simplex boundary; nonconvexity vs local min; sparse mixture behavior/KKT; no overclaim.
4. **w4:** independent finite-diff/Hessian-vector/random directions + sparse mixture local search; seek lower Rphi/interior dip; report.
5. **w5:** PTC audit independent evaluator/ray derivatives/best candidates/Hessian signs; PASS/FAIL.

## Deliverables

Root `PHASE58_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
