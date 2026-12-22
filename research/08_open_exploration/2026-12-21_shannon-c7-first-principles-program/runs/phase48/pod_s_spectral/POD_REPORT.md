# Pod S — POD_REPORT (Phase 48)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-213` |
| Phase | 48 — continuous R_phi optimization over n9 coset simplices, multi-plane local/search |
| Write scope | `runs/phase48/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-48 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No genuine Rphi below n9 .429682791149 and no Rphi≤0 counterexample.** All tested interior coset-simplex points for all planes are at or above vertex; best Rphi remains C1 n9bestRphi vertex **.429682791149** (R2 .261451487651,RJ .202629573138,Rfull−.047144442521). No interior improvement in w2 nine planes ~3180 evals or w4 six planes3168 evals. **Two floating artifacts flagged, NOT drops:** w4 C1 q≈δ231 weights[1−5.69e−15,5.69e−15] gives Rphi .4296827911491268 vs base .429682791149131 (−4e−15) — zero-weight-boundary rounding; w2 C1 .429682791139 ~1e−11 below baseline floating noise. Neither is a genuine lower value.

## w1 dense directions near vertices
All342 single-coset rays e_c−e_0 at eps1e−5 increase both metrics. C0: all dRphi>0 min5.552198105 at c193 (Rphi.516487096770,R2.006325159338); min dR2 2.026441049 at c154 (R2.006311023178). C1: all dRphi>0 min8.964502402 at c11 (Rphi.429772436173,R2.261483360321); max10.97994; min dR2 1.947145012 at c125 (R2.261470959102). 104 multi_perturb evals (near-vertex/sparse/random) none below vertex: C0 bestRphi .516927075558 (R2.006487230554); any_below_vertex_Rphi false, any_Rphi_le0 false, any_R2_le0 false. Sparse SLSQP softmax k=3,5,8: C0 best .516431576674; C1 best .429689492894 above vertex; sparse near-vertex C1 best .430301723918/R2.261602524051; full dense343 optimization not run due cost; no below-vertex candidate. Docs present.

## w2 nine planes (~3180 evals, ~15s)
Per plane347–359 evals:14 random pair differences continuous t;random sparse Dirichlet k=2,3,5,10,20,50; local coset swaps/random k=6 perturbations; SLSQP fixed k=5 simplex constraint finite-diff maxiter8 ftol1e−8, success nit2–5 at/above vertex. **No interior q improved any plane vertex.** Vertex Rphi/R2: C1 .429682791139/.261451487651; common s[1,2]/s[6,5] .477095115040/.194811174010; C3 orbit5split .480685241416/.111998319064; C2 orbit6split .481310713521/.271504684115; s[2,5]/s[5,2] .482648522204/.134593782962; C4 .483797849572/.125286163881; C0 .516431574791/.006290758767. No plane lower than C1; no Rphi≤0. Docs present.

## w4 independent six planes (528 each=3168 evals, wall~37.9s)
C1_bestRphi,C0_baseline,shear_1_2,shear_2_5,shear_0_0,shear_1_3. **All342 nonidentity coset rays at δ0 strictly positive Rphi slope every plane (eps1e−4):** C1 min8.906348695,max10.979939928,mean10.146497790,negative_count0; C0 min4.8549; shear1_2 min7.2004; shear2_5 min5.1344; shear0_0 min4.9819; shear1_3 min6.2638. Random sparse q k≤8×30 Dirichlet + Nelder-Mead k=2,3,4 supports never lowered Rphi. Best C1 as flagged numeric .4296827911491268 (support[0,231],weights[.9999999999999943,5.68638588554e−15],R2.26145148765149795,RJ.20262957313768637,Rfull−.04714444252055472,target1.7084599282760133,E2.901287858253729,Cfull.18988901942753902,gap_sum.05882191451381204); below_n9_Rphi:true pure −4e−15 rounding artifact; Rphi_le0 false. C0 .5164315747889983; shear_1_2 .47709511503913804; shear_2_5 .48264852220376375; shear_0_0 .48379784956689953; shear_1_3 .49843818026610776. No genuine lower; no Rphi≤0; no R2≤0. Docs present.

## w3 structural/KKT view
All q=δ_c vertices translation-equivalent per K. Near-vertex slopes positive all342 w1/w4; prior Phase37 all342 also positive. q↦R2,Rphi nonconvex; interior humps: C0 pair midpoints bestR2 .6056,bestRphi1.0765; C1 .8625/1.1452; uniform q=1/343 uniform F7^9 R2 6.332394697,Rphi6.659396020. No interior dip below vertex in prior2825+5730 scans nor Phase48; nonconvex multi-direction interior minima not excluded; full343-simplex SLSQP not completed/global proof absent. **Rigorous φ(C)≥−ln C⇒Rphi≥R2 always; equality iff every conditional uniform on its support (C∈{1,1/2,…,1/7}) a.s.** Vertex gaps C0 .510140816,C1 .168231303. Support s≤3 chord bounds numerical; expectations q-dependent; no uniform positive lower bound overΔ343 proved; φ≥0 gives Rphi≥−target; Rphi≤0⇒R2≤0; no n9 q with R2≤0 found. Tensor/additivity not relevant to q-mixtures; no concavity theorem; no all-n proof. Docs present.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** (semi-audit only): audited w1 dense directions,w2,w4,w3; flagged w4 below_n9:true and w2 1e−11 as floating artifacts not genuine; no interior improvement/no Rphi≤0; semi-audit caveat values/directions from summaries, no full independent recompute. w1/w2/w3/w4 docs present. **Open:** no genuine Rphi below n9/no Rphi≤0; w1 dense full343 optimization not run (sparse fallback all above vertex); w2/w4 sparse/SLSQP vertex-limited; global Δ343 proof absent; nonconvex interior dips not excluded in principle; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE48_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_dense_simplex/, w2_multiplane_opt/,
w3_simplex_theory/, w4_independent_simplex/, w5_phase48_audit/.
