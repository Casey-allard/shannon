# Pod S / W3 Phase 58 — second-order KKT/Hessian at the n9 C1 coset-simplex vertex

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-234, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase58/pod_s_spectral/w3_second_order_theory/` only |
| status | phase-58 complete; first-order strict positive all342 rays ⇒ vertex strict local min regardless of negative Hessian; second-order necessary condition vacuous (no critical feasible directions); finite-ray curvature fits strongly negative (nonconvex bending), no local descent; no all-n proof |

## 0. Setup / coordinates

q∈Δ343, q0=1−Σ_{c≠0}x_c, q_c=x_c≥0, Σx≤1; p_q(y)=q_{Ky}/|K⊥|. f(x)=Rphi(q). At C1 vertex x=0: Rphi=.429682791149,R2=.261451487651,D41, Rphi−R2=.168231303.

Tangent cone at vertex: x≥0, Σx≤1; feasible directions v≥0 (nonzero), sum v≤1 for unit steps. Along v: x=tv, q=δ0+tΣv_c(e_c−δ0).

## 1. First-order KKT; strict local min despite Hessian

Write F(q) on simplex. Gradient g_c = ∂f/∂x_c|0 = F_c−F_0 = inner(∇F, e_c−e0). First-order KKT at vertex:
\[
g_c\ge0\quad(c\ne0),\qquad\text{equivalently }\nabla F(e_c-e_0)\ge0\ \forall c,
\]
with q0=1−Σx boundary multiplier; vertex is stationary if all directional derivatives≥0. Phase48 all342 effective rays have positive first-order slopes; task notes minimum **8.9645 at c11**; so g_c>0 all342 and α=min_c g_c>0. On unit L1 feasible directions, g·v≥α||v||₁.

Then f(tv)=f(0)+t(g·v)+o(t) and g·v>0 for every nonzero feasible direction; finite simplex/direction set compact. Hence ∃η>0 with f(x)>f(0) for all feasible 0<||x||₁<η: **vertex is a strict first-order local minimum**. This conclusion is independent of the Hessian: even if v^T H v<0, the linear term dominates for sufficiently small t; **no local descent direction from the vertex exists**.

If f is only directionally differentiable/cuspidal at the vertex, the same conclusion holds from uniformly positive directional derivatives/linear expansion; classical Hessian is not required for first-order local optimality.

## 2. Second-order conditions / tangent blocks

If f extends C² near x=0, Hessian in eliminated coordinates:
\[
H_{cd}=\partial^2 f/\partial x_c\partial x_d|_0
=F_{cd}-F_{c0}-F_{0d}+F_{00}\quad(c,d\ne0),
\]
the Schur complement/tangent block on the face q0 eliminated. Second-order necessary condition for a local minimum:
\[
v^T H v\ge0\quad\text{for all feasible tangent }v\ge0\text{ with }g\cdot v=0.
\]
Since g_c>0 for all c, the only nonnegative v with g·v=0 is v=0. **There are no nonzero critical feasible directions; the second-order necessary condition is vacuous.** Negative eigenvalues of H on the nonnegative orthant / on tangent directions with g·v>0 do not contradict local optimality.

Ray expansion: for v≥0 with g·v>0,
\[
f(tv)=f(0)+t\,g\cdot v+\frac{t^2}{2}v^THv+o(t^2).
\]
If v^THv<0, f initially rises, reaches a local max around \(t\approx(g\cdot v)/|v^THv|\), and only then may bend down; the quadratic model crosses below f(0) only for
\(t>t_*=2(g\cdot v)/|v^THv|\). It is a **remote/nonlocal** possibility; must satisfy t||v||≤1 and survive higher-order/cusp terms. Negative curvature explains nonconvexity/interior humps, not local descent from vertex.

Second-order sufficient alternatives: g·v>0 all nonzero already suffices; or if some g·v=0 directions existed, require v^THv>0 on critical cone and higher-order positivity elsewhere. Here critical cone is {0}; H sign unrestricted for local min.

Face/block interpretation: faces of the simplex vertex cone correspond to supports S⊆{1..342}; x_S≥0, sum x_S≤1. H is one 342×342 tangent block at vertex; diagonal H_gg are pure ray curvatures; off-diagonal H_gh capture mixed directions. All feasible v≥0 are nonnegative combinations; H does not need to be PSD on the positive orthant for local min. Cusps/row-type changes occur when q_c→0: new cosets enter with probabilities proportional t; conditional laws gain new branches and C_i changes; this can produce negative/possibly singular curvature in t (tlogt-like) while linear term stays positive.

## 3. Numerical finite-ray curvature probe (empirical; not exact Hessian)

Using Phase37 quotient evaluator for q=(1−t)δ0+tδ_g and t∈[0,.0005,.001,.002,.004,.008,.016,.032], quartic fits (all values reported in JSON):

* Single rays g=1,2,3,11,13,57,89,112,153,307: fitted Rphi second coefficients (v^THv estimate) **−597 to −720**, all strongly negative; fitted R2 second coefficients **−2.71 to +0.16**, mostly small negative. Finite secant slopes at t=.0005 are ~7–8, decreasing with t (e.g. g1 secant slope8.37 at.0005→3.52 over.016–.032), confirming concave bending; Phase48 true small-t first-order slopes are ~9 and positive.
* Mixed directions v=e_g+e_h: fitted Rphi second coefficients **−1214 to −1368**; 4-coset equal mixture (1,11,89,153) **−2782**. Curvature becomes more negative with larger/nonlocal support; all rays still increase above vertex over tested t≤.032 (e.g. g1 Rphi .429683→.562080 at t=.032; mixed(11,89) .429683→.718385).
* Because function may be non-C²/cuspidal at vertex, these coefficients are effective finite-ray curvature, not rigorous Hessian eigenvalues; sign negative is robust evidence of nonconvex bending. At tested t no Rphi below vertex; Phase48 sparse/SLSQP also found none.

## 4. Remote interior lower-point conditions / search guidance

A remote feasible point can beat vertex only if ∃v≥0,t∈(0,1/Σv] with f(tv)<f(0); negative curvature is necessary in a smooth quadratic picture only when t large enough to overcome t g·v. Sufficient quadratic condition: choose t with t(g·v)+.5t² v^THv<0 and tΣv≤1; but higher-order/cusp terms may reverse. Search guidance:
1. Do not treat negative fitted curvature as local descent; line searches near vertex always rise. Use nonlocal/trust-region/multi-start interior optimization, not gradient from vertex only.
2. Focus on directions with small first-order g (c11) and/or negative curvature (mixed/multi-coset); large steps toward interior, faces with multiple cosets, SLSQP/random sparse supports; evaluate exact Rphi, not quadratic model.
3. Row-type/cusp directions: adding tiny new cosets changes conditional supports; negative curvature may be singular; track E[C²]/Elog/Ephi per level and equality gap Rphi−R2.
4. Bounds: pointwise Rphi≥R2 (φ(C)≥−lnC); C1 gap .16823. R2 at C1 also first-order positive along rays and can bend; R2 alone can become negative at n12 (D149), so R2 positivity not certificate; Rphi remains positive tested. No universal lower bound/all-n proof.

## 5. Files

* `scripts/01_hessian_probe.py` → `outputs/01_hessian_probe.json` — C1 base values, quartic ray fits for10 single directions,5 mixed pairs,1 four-coset direction: values, fitted slopes, second coefficients for Rphi/R2.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Rigorous:** KKT g_c=F_c−F0≥0; all342 g_c>0 ⇒ strict first-order local min (linear term dominates any negative Hessian); second-order necessary condition on critical cone empty/vacuous; negative curved directions with g·v>0 only remote nonlocal possibility; Hessian Schur complement H_cd=F_cd−Fc0−F0d+F00 and block interpretation. **Empirical:** ray/mixed curvature strongly negative (−600 to−2780 quartic coefficients for Rphi), rays still rise over tested t; no remote lower point found; non-C²/cusp caveat. **Limits:** numeric floating fits, full Hessian not computed, no global/nonlocal lower proof, Rphi≥R2 only; no all-n proof; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
