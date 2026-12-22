# Pod S — POD_REPORT (Phase 58)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-234` |
| Phase | 58 — Hessian/second-order KKT at n9 C1 coset simplex, negative-curvature directions, local search |
| Write scope | `runs/phase58/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-58 complete; w5 semi-audit final pass:true,audit_complete:true |

## Headline
**No Rphi below C1 vertex .429682791149129 and no Rphi≤0 found; vertex remains best/strict local min.** New negative-curvature finding: all342 pure rays have negative curvature; true near-vertex behavior is **nonanalytic t log(1/t)** with C_log>0 on all342 rays, effective f''~−C_log/t→−∞ (no finite C² Hessian at vertex). Positive rise dominates: R(t)−R0≈t[A+C_log log(1/t)]>0 for small t. Standard second-order KKT inapplicable; negative curvature is unbounded log singularity, not finite negative eigenvalues; no local/remote descent found.

Baseline C1 K rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]; q=δ0 Rphi .429682791149129,R2 .261451487651480,D41,RJ .202629573137672,Rfull−.047144442520558; gap .168231303. Phase48 all342 first-order slopes positive eps1e−5 min8.9645 c11.

## w1 nonanalytic ray expansion (output present; docs fallback)
All342 rays q=(1−t)δ0+tδc fitted t∈[1e−7,3e−4] to slope(t)=A+C_log log(1/t)+B t, R(t)=R0+A t+C_log t log(1/t)+.5B t². **all342 C_log>0, range .642822048188–1.000026313605; A range .596769106296–2.648237285708; all_C_positive true; max slope residual .0006046.** slope at t1e−7 11.92–17.73; at t3e−4 6.77–9.72; effective curvature −C_log/t (at1e−7 −6.43e6..−1.00e7; at3e−4 −2143..−3333). R(t)−R0≈t[A+C_log log(1/t)]>0 small t; no finite derivative/Hessian at vertex; standard second-order KKT inapplicable. No lower in w1 output; `02_general_curvature_search.py` no output at wrap. w5 audited w1 finding from summary.

## w2 curvature and local search (docs present)
2401 exact evals19.2s; best stays vertex q={0:1},delta0, Rphi .42968279113892316,R2 .2614514876514804,RJ .2026295731376686,Rfull−.047144442520557606.
- All342 pure rays t=.002,.005,.01,.5 quadratic fits: **all342 slopes positive a∈[5.342053,7.998694]; all342 fitted curvatures negative b∈[−351.396076,−137.824513].** Ray global min seen .440754565318; midpoint t=.5 min Rphi1.145225105290 at c112 (R2.891027699930); refined top-negative min .489967957289 at c244; most-negative c238/154 −351.396,slope7.934,min_seen .445595. Nonconvex humps every ray, not descent.
- 11 supports (vertex+smallest-slope/most-negative-curvature/mixed/random [0]+4 cosets),3 starts each SLSQP maxiter15 ftol1e−9; random sparse k=5,10 transfer hillclimbs3×30. No trajectory below vertex; supports containing vertex collapse to boundary; no lower/no≤0. docs present.

## w4 independent Hessian/negative directions (docs present)
- All342 pure rays curvature negative count342, **min−103.7574919724** at c257/142,max−55.47353331,median−92.846361725,slopes min5.078048365 (quadratic fit t=.001,.003,.01,.03).
- **150 random sparse tangent directions all v^T H v negative, min−316.101174913,max−240.298372883,median−281.797324623**; top support[116,59,37],weights[.01355957,2.449e−7,.98644018],linear7.795572,quad−158.050587,curvature−316.101175.
- Line search top10 most-negative dirs t=.001–1: all Rphi>base; best .4380666–.4391766 at t=.001; positive linear dominates. Trust-region/SLSQP not completed; ~2088 evals,wall44.2s; best_overall vertex .429682791149,R2.261451487651,below_base false,Rphi_le0 false. docs present.

## w3 second-order theory/finite probes (docs present)
Eliminated coords q0=1−Σx_c,q_c=x_c≥0; g_c=∂f/∂x_c|0=F_c−F0. All342 finite first-order slopes positive ⇒ for C¹ f strict first-order local min; KKT g_c≥0 true; second-order necessary condition on critical cone {v≥0,g·v=0} empty/vacuous; Hessian tangent block H_cd=F_cd−F_c0−F_0d+F_00 (Schur complement). f(tv)=f0+t g·v+.5t²vHv+o(t²); negative curvature with g·v>0 only remote t>2g·v/|vHv|, may not survive higher/cusp terms. Finite quartic probes: single rays second coeff Rphi −597..−720; mixed pairs −1214..−1368; four-coset(1,11,89,153) −2782; R2 second mostly small; all tested t≤.032 above vertex (g1 .429683→.562080;mixed(11,89)→.718385). w1 log fit explains non-C² cusp. docs present.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** updated w1 log finding: baseline best; w1 all342 C_log>0 .642822–1.000026,A .59677–2.64824,residual .0006046; effective f''−C/t→−∞; no finite C² Hessian/standard KKT inapplicable; w2/w4 finite negative curvature are effective finite-step values not true local Hessian; **magnitudes differ across workers due normalization/step** (Phase48 C1 min8.9645;w2 5.342–7.999;w4 min5.078;curvature w2−351..−138,w4 min−103.757), signs agree, do not compare raw magnitudes; no Rphi<.429682791149129/no Rphi≤0; w1 docs fallback; w2/w3/w4 docs present; semi-audit only no full independent refit.

**Open:** no Rphi below .429682791149129/no Rphi≤0; vertex strict local min; all342 negative-curvature rays and150 negative tangent dirs, but true near-vertex nonanalytic log with C>0⇒effective curvature−∞/no finite Hessian/second-order KKT; no full finite Hessian; no remote lower found; nonlocal multi-coset search incomplete; no global proof; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE58_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_hessian_C1/, w2_negative_search/,
w3_second_order_theory/, w4_independent_hessian/, w5_phase58_audit/.
