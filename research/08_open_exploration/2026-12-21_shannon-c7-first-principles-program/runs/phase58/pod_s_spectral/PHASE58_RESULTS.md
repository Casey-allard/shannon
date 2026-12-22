# Pod S — PHASE 58 RESULTS (task-234, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase58/pod_s_spectral/`. **Status:** Phase-58 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** compute Hessian/second-order KKT at n9 C1 coset simplex, negative-
curvature directions, local search; seek Rphi≤0/lower.

# HEADLINE: NO Rphi below C1 vertex .429682791149129 and NO Rphi≤0 found.
# NEW/NEGATIVE-CURVATURE FINDING: all342 pure rays have NEGATIVE curvature;
# true near-vertex behavior is NONANALYTIC t log(1/t) with coefficient C_log>0
# on all342 rays, giving effective f''~−C_log/t→−∞ (no finite C² Hessian at
# vertex). Positive slope/rise dominates: R(t)−R0≈t[A+C_log log(1/t)]>0 for
# small t (A,C>0); Rphi still strictly increases. Standard second-order KKT
# is inapplicable (function not C²; derivative diverges +∞); negative
# curvature is unbounded-log, not a finite negative Hessian eigenvalue, and
# does not yield local/remote descent in tested ranges. Vertex remains strict
# local min and best known C1 point; no lower/no Rphi≤0.

---

## 1. Baseline and exact expansion findings (w2,w3,w4,w1)
C1 n9bestRphi K rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]];
q=δ0: **Rphi .429682791149129,R2 .261451487651480,D41,RJ .202629573137672,
Rfull−.047144442520558**,gap Rphi−R2=.168231303. Phase48 all342 first-order
directions positive at eps1e−5 min8.9645(c11).
- **w3 rigorous KKT:** eliminated coords q0=1−Σx_c,q_c=x_c≥0; g_c=∂f/∂x_c|0=
  F_c−F_0=⟨∇F,e_c−e0⟩. First-order KKT vertex needs g_c≥0 all c. All342 finite
  first-order slopes positive ⇒ for C¹ f strict first-order local min; second-
  order necessary condition on critical cone {v≥0,g·v=0} is empty/vacuous
  (no nonzero critical feasible direction). Hessian tangent block H_cd=
  F_cd−F_c0−F_0d+F_00 (Schur complement). Ray f(tv)=f0+t g·v+.5t² v^T H v+o(t²):
  negative curvature with g·v>0 only remote t>2g·v/|v^T H v|; may or may not
  survive higher/cusp terms. Cusps/row changes at q_c→0 may yield log
  singular behavior (indeed observed w1).
- **w1 nonanalytic ray expansion (output present; docs fallback):** all342
  pure rays q=(1−t)δ0+tδ_c fitted t_grid[1e−7,3e−7,1e−6,3e−6,1e−5,3e−5,1e−4,
  3e−4] to slope(t)=A+C_log log(1/t)+B t, R(t)=R0+A t+C_log t log(1/t)+.5B t².
  **all342 C_log>0, range .642822048188–1.000026313605; A range .596769106296–
  2.648237285708; all_C_positive true; max slope residual .0006046.** slope
  t1e−7=11.92–17.73; t3e−4=6.77–9.72. **Effective curvature f''~−C_log/t→−∞ as
  t→0; slope→+∞ logarithmically. No finite second derivative/Hessian at vertex;
  standard second-order KKT not applicable.** R(t)−R0≈t[A+C_log log(1/t)]>0
  for sufficiently small t (A>0,C>0) ⇒ strict local min survives. No lower
  found in w1 output; `02_general_curvature_search.py` no output at wrap.
  w1 README/submission fallback; w1 output arose after w5 audit, not audited.
- **w2 all342 pure rays:** t=.002,.005,.01,.5 quadratic fit plus refined top20
  t=.05.. .99: **all342 slopes positive a∈[5.342053,7.998694]; all342 fitted
  curvatures negative b∈[−351.396076,−137.824513].** Nonconvex humps along every
  pure interior ray, not descent. Every ray value above vertex: global min seen
  .440754565318; midpoint t=.5 min Rphi1.145225105290 at c112 (R2.891027699930);
  refined top-negative min .489967957289 at c244. Most-negative curvature
  c238/154 −351.396,slope7.934,min_seen.445595. These are finite-secant fits,
  magnitudes depend t-grid/normalization and miss log divergence (w1).
- **w4 independent:** all342 pure-ray curvature negative count342,min
  **−103.7574919724** at c257/142,max−55.47353331,median−92.846361725; slopes
  min5.078048365 (quadratic fit t=.001,.003,.01,.03). **150 random sparse
  tangent directions** (supports k=3,4,5,6,8,10; q(t)=(1−t)δ0+t w;
  t=.0005,.001,.003,.01): **all150 v^T H v negative, min−316.101174913,
  max−240.298372883,median−281.797324623**; top direction support[116,59,37]
  weights[.01355957,2.449e−7,.98644018],linear7.795572,quad−158.050587,
  curvature−316.101175. Line search along top10 most-negative directions
  t=.001–1: all Rphi>base; best .4380666–.4391766 at t=.001. No finite-step
  descent despite negative quadratic curvature; positive linear slope dominates.
  Trust-region/SLSQP not completed. ~2088 evals,wall44.2s; best_overall vertex
  .429682791149,R2.261451487651,below_base false,Rphi_le0 false. w4 docs present.
- **w3 finite quartic probes:** single rays g=1,2,3,11,13,57,89,112,153,307
  fitted Rphi second coeff −597 to −720; R2 second mostly small negative −2.71
  to+.16; mixed directions (1,11),(11,89),(11,112),(1,89),(11,153) Rphi second
  −1214 to−1368; four-coset equal(1,11,89,153) −2782. All rays/combos remain
  above vertex over t≤.032 (g1 .429683→.562080; mixed(11,89)→.718385). Finite
  fir fits not rigorous Hessian eigenvalues; cusp/non-C² caveat; w1 log fit
  explains divergence. w3 docs present.

## 2. Local search (w2,w4)
- **w2 2401 exact evals,19.2s; best stays vertex q={0:1},delta0.** 11 supports
  ([0]+smallest-slope cosets,[0]+most-negative-curvature cosets,mixed,8 random
  [0]+4 cosets),3 starts each SLSQP maxiter15 ftol1e−9; random sparse k=5,10
  transfer hillclimbs3×30. No trajectory point below vertex; supports containing
  vertex drove weights to boundary; random interior no descent. Best
  Rphi .42968279113892316,R2 .2614514876514804,RJ .2026295731376686,Rfull
  −.047144442520557606. No lower/no≤0. w2 docs present.
- **w4**150 tangent line searches all above base; no lower; docs present.
- w3 guidance: do not treat negative curvature as local descent; use nonlocal/
  trust-region/multi-start with small first-order g (c11) or negative curvature
  (mixed/multi); evaluate exact Rphi; track E[C²],Elog,Ephi/gap.

## 3. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true** updated with w4/w2/w3:
baseline vertex best; all342 ray curvature negative etc; 150 tangent dirs all
negative vHv; line searches above vertex; no Rphi<.429682791149/no Rphi≤0.
**Magnitude discrepancy flagged:** finite-fit slopes/curvatures differ across
workers (Phase48 C1 min8.9645;w2 slopes5.342–7.999;w4 min5.078; curvature w2
−351..−138 vs w4 min−103.757) due normalization/finite-difference step; signs
agree; raw magnitudes not comparable across workers. w5 audit predates w1
log-nonanalytic output and did not audit it; w1 docs fallback. w2/w3/w4 docs
present. **Open:** no Rphi below .429682791149129/no Rphi≤0; vertex strict local
min; all342 negative-curvature rays and150 negative-curvature tangent dirs, but
true near-vertex nonanalytic t log(1/t) with C>0 ⇒ effective curvature−∞ and no
finite Hessian/second-order KKT; no full finite Hessian; no remote lower found
in w2/w4 local/line searches; nonlocal multi-coset search incomplete; no global
proof; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ;
corridor unchanged.

## 4. Files
`PHASE58_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_hessian_C1/` (output present,
docs fallback), `w2_negative_search/`, `w3_second_order_theory/`,
`w4_independent_hessian/`, `w5_phase58_audit/`.
