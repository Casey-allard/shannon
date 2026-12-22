# W3 Phase-58 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-234, tree-6be26c8968d658d3). **Scope:** only `runs/phase58/pod_s_spectral/w3_second_order_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Coordinates / first-order KKT

q∈Δ343, q0=1−Σx_c, q_c=x_c≥0, Σx≤1; p_q(y)=q_{Ky}/|K⊥|; f(x)=Rphi(q). C1 vertex x=0: Rphi=.429682791149,R2=.261451487651,D41,gap=.168231303. Feasible directions at vertex v≥0 (nonzero), rays x=t v.

g_c=∂f/∂x_c|0=F_c−F0=inner(∇F,e_c−e0). First-order KKT at vertex: g_c≥0 all c (q0 boundary multiplier). **All342 directional slopes positive** (Phase48; task min8.9645 at c11), so α=min g_c>0 and g·v≥α||v||₁ for v≥0. Thus there is η>0 with f(x)>f0 for all feasible0<||x||₁<η: **strict first-order local minimum**, independent of Hessian. Any negative curvature is dominated by t g·v for small t; no local descent from vertex.

## 2. Second-order conditions/Hessian blocks

If C² near vertex, eliminated-coordinate Hessian H_cd=∂²f/∂x_c∂x_d|0=F_cd−Fc0−F0d+F00 (Schur complement/tangent block on face q0 eliminated). Second-order necessary for local min: v^T H v≥0 for all feasible v≥0 with g·v=0. Since g_c>0 all c, **no nonzero critical feasible direction; condition vacuous**. H may have negative eigenvalues on directions g·v>0 without contradicting local optimality.

Ray: f(tv)=f0+t g·v+(t²/2)v^THv+o(t²). If g·v>0,v^THv<0, initially rises, max around t≈(g·v)/|v^THv|; quadratic crosses below f0 only t>t*=2(g·v)/|v^THv|. Negative curvature ⇒ remote/nonlocal/interior hump, not local descent; must satisfy tΣv≤1 and survive higher-order/cusp terms. Faces correspond supports S⊆{1..342}; H is one342×342 vertex tangent block: diagonals H_gg pure ray curvature, offdiagonals H_gh mixed directions. Cusps/row-type changes as q_c→0 add new cosets/conditional branches (possibly tlogt-like singular curvature) while linear term positive.

## 3. Empirical finite-ray curvature probe

Phase37 quotient evaluator; q=(1−t)δ0+tδg, t∈[0,.0005,.001,.002,.004,.008,.016,.032], quartic fits:
- Single rays g=1,2,3,11,13,57,89,112,153,307: fitted Rphi second coefficients **−597 to−720**, all strongly negative; fitted R2 second coefficients −2.71 to+0.16, mostly small negative. Finite secant slope at t=.0005 ~7–8, declining with t (g1: 8.37→3.52 over later interval), confirming concave bending; Phase48 true small-t first-order slopes ~9 positive.
- Mixed v=e_g+e_h pairs(1,11),(11,89),(11,112),(1,89),(11,153): Rphi second coefficients **−1214 to−1368**; 4-coset equal (1,11,89,153) **−2782**. Curvature more negative with larger support. All rays/combinations still above vertex over tested t≤.032 (g1 Rphi .429683→.562080 at.032; mixed(11,89)→.718385).
- These are effective finite-ray curvature fits, not rigorous Hessian eigenvalues; non-C²/cusp caveat; negative sign robust evidence of nonconvex bending. No Rphi below vertex in tested t or Phase48 sparse/SLSQP.

## 4. Remote lower-point conditions/search guidance

Remote feasible point beats vertex only if ∃v≥0,t∈(0,1/Σv] with f(tv)<f0; negative curvature can help only when t large enough to overcome t g·v (quadratic sufficient t(g·v)+.5t²v^THv<0 and tΣv≤1; higher/cusp terms may reverse).
1. Do not treat negative curvature as local descent; near vertex all tested rays rise. Use nonlocal/trust-region/multi-start interior search.
2. Focus directions with small first-order g (c11) and/or negative curvature (mixed/multi-coset); large steps into interior, multiple cosets; SLSQP/random sparse; evaluate exact Rphi not quadratic.
3. Track row-type/cusp changes via E[C²], Elog, Ephi per level and gap Rphi−R2.
4. Bounds: Rphi≥R2 (C1 gap.16823); R2 also first-order positive at C1 but can be negative at n12 D149, so not positivity certificate; no universal lower bound/all-n proof.

## Files

- `scripts/01_hessian_probe.py` → `outputs/01_hessian_probe.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Rigorous:** KKT g_c≥0; all342 g_c>0 ⇒ strict first-order local min; second-order necessary condition on critical cone empty/vacuous; H Schur complement/blocks; negative curvature with g·v>0 only remote. **Empirical:** quartic ray curvature negative −600 to−2780 for Rphi; rays still rise tested t; no remote lower point found; non-C² caveat. **Limits:** numeric fits, full H not computed, no global/nonlocal lower proof; Rphi≥R2 only; no all-n proof; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
