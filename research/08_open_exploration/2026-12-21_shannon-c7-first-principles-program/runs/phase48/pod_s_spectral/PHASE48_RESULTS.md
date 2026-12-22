# Pod S — PHASE 48 RESULTS (task-213, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase48/pod_s_spectral/`. **Status:** Phase-48 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** optimize R_phi continuously over n9 coset simplices for several
hitting planes, local/search; seek lower/counterexample.

**VERDICT: NO genuine Rphi below n9 .429682791149 and NO Rphi≤0 counterexample.**
All tested interior coset-simplex points for all planes are at or above the
vertex minimum; vertex q=δ0 remains strict local min along all342 single-coset
directions (w1/w4) for C0/C1. **Tiny numerical artifact flagged:** w4
`below_n9_Rphi:true` comes from q≈δ231 with weights[1−5.69e−15,5.69e−15]
giving Rphi .4296827911491268 vs base .429682791149131, difference −4e−15 at
zero-weight boundary—rounding noise, **NOT a genuine drop**. No interior
improvement below vertex; no Rphi≤0. Best Rphi remains C1 n9bestRphi vertex
**.429682791149**.

---

## 1. Setup and baseline vertices (w1,w2,w3,w4,w5)
For fixed hitting K, p_q(y)=q_{Ky}/|K⊥|=q_{Ky}/117649, q∈Δ343; P9 feasible all q;
all vertices q=δ_c translation-equivalent for fixed K. C0 n9bestR2 D39:
R2.006290758767,Rphi.516431574789,RJ−.020822570100,Rfull.003175784869,EC
[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1]. C1
n9bestRphi rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
D41: R2.261451487651,Rphi.429682791149,RJ.202629573138,Rfull−.047144442521,
EC[.533201219,.559679249,.595346567,.859303957,.968896465,1,1,1,1].
Planes used: C0,C1,C2,C3,C4, common-base shears s[1,2],[6,5],[2,5],[5,2],
s[1,3],s[0,0], etc.

## 2. w1 dense evaluator/directions near vertices
`01_continuous_coset.json`: dense q evaluator validated C0/C1 vertices.
**All342 tangent directions e_c−e_0 at eps1e−5:**
- C0 all dRphi>0, min dRphi **5.552198105** at c193 (Rphi.516487096770,R2
  .006325159338); max dRphi11.908 at c13; all dR2>0 min dR2 **2.026441049**
  at c154 (R2.006311023178,Rphi.516542618228).
- C1 all dRphi>0, min dRphi **8.964502402** at c11 (Rphi.429772436173,R2
  .261483360321); max dRphi10.97994; all dR2>0 min dR2 **1.947145012** at c125
  (R2.261470959102,Rphi.429805606236).
So every single-coset ray increases both metrics; vertex strict local min along
all342 rays. **104 multi_perturb evals** (near-vertex/sparse/random) none below
vertex: best Rphi C0 .516927075558 (near δ0+6.14e−5 e84, R2.006487230554);
any_below_vertex_Rphi false, any_Rphi_le0 false, any_R2_le0 false. **Sparse SLSQP softmax weight optimization on R_phi** random supports k=3,5,8,2 starts each: C0 best .516431576674 (above vertex .516431574789); C1 best .429689492894 (above vertex by ~6.7e−6); near-vertex multi-coset/random sparse k2–20 eps1e−4..0.5: C1 best Rphi .430301723918/R2 .261602524051, C0 .516927075558/.006487230554 — all above vertex. Full dense343-dim nonconvex optimization not run due per-eval cost; allowed sparse fallback done. w1 README/submission/summary now present. No below-vertex Rphi≤0/R2≤0.

## 3. w2 multi-plane sparse/SLSQP/pair optimization (9 planes, ~3180 evals ~15s)
Per plane347–359 exact q evals,1.4–2.0s:14 random pair differences with
continuous t(golden+grid endpoints); random sparse Dirichlet supports k=2,3,5,
10,20,50; local coset swaps/random k=6 perturbations; SLSQP fixed k=5 support
with simplex constraint (finite-diff gradient,maxiter8,ftol1e−8,success nit2–5
objectives at/above vertex). **No interior q improved any plane vertex; best
global C1 vertex q={0:1} Rphi .429682791139.** Vertex Rphi/R2 per plane:
C1 .429682791139/.261451487651; common s[1,2] .477095115040/.194811174010;
s[6,5] same .477095115040; C3 orbit5split .480685241416/.111998319064;
C2 orbit6split .481310713521/.271504684115; s[2,5]/s[5,2] .482648522204/
.134593782962; C4 .483797849572/.125286163881; C0 .516431574791/.006290758767.
No plane vertex lower than C1; no Rphi≤0. Docs/outputs present.

## 4. w4 independent coset search (6 planes×528=3168 evals wall~37.9s)
`01_simplex_Rphi.json`: C1_bestRphi,C0_baseline,shear_1_2,shear_2_5,shear_0_0,
shear_1_3; each tested528. **All342 nonidentity coset rays at δ0 have strictly positive Rphi slope on every plane (eps1e−4):** C1 min slope8.906348695,max10.979939928,mean10.146497790,negative_count0; C0 min4.8549; shear(1,2) min7.2004; shear(2,5) min5.1344; shear(0,0) min4.9819; shear(1,3) min6.2638; all negative_count0. Random sparse q k≤8×30 Dirichlet + Nelder-Mead k=2,3,4 supports never lowered Rphi. Nelder-Mead/SLSQP pair/sparse
optimizations collapse to vertex boundary:
- C1 best_Rphi support[0,231],weights[.9999999999999943,5.68638588554e−15],
  R2.26145148765149795,Rphi.4296827911491268,RJ.20262957313768637,Rfull
  −.04714444252055472,target1.7084599282760133,E2.901287858253729,Cfull
  .18988901942753902,gap_sum.05882191451381204. **below_n9_Rphi:true is this
  −4e−15 zero-weight-boundary rounding artifact; NOT meaningful drop.**
  Rphi_le0 false.
- C0 best q≈δ0 (support[0,71,105,129], weights ~1,3.74e−15×3) Rphi
  .5164315747889983,R2.006290758767138804.
- shear_1_2 Rphi .47709511503913804; shear_2_5 .48264852220376375; shear_0_0
  .48379784956689953; shear_1_3 .49843818026610776. All at vertex up to
  numerical weights, no genuine lower.
All R2/Rphi positive; no Rphi≤0; no genuine below-n9.

## 5. w3 structural/KKT theory (complete)
All vertices translation-equivalent. Near-vertex slopes positive (samples);
prior Phase37 w4 all342 single-coset directions from δ0 increased both metrics;
w2/w4 all342 slope checks positive. q↦R2,Rphi not convex; interior humps:
C0 pair midpoints best R2 .6056,best Rphi1.0765; C1 .8625/1.1452; uniform
q=1/343 uniform F7^9 R2 6.332394697,Rphi6.659396020. No interior dip below
vertex in2825+5730 prior scans nor Phase48; nonconvex multi-direction interior
minima not excluded; full343-simplex SLSQP not completed/global proof absent.
**Rigorous φ(C)≥−lnC⇒Rphi≥R2 always; equality iff every conditional uniform
on its support (C∈{1,1/2,…,1/7}) a.s.** Vertex gaps C0 .510140816,C1
.168231303. Support s≤3 chord bounds but expectations q-dependent; no uniform
positive lower bound overΔ343 proved. φ≥0 gives Rphi≥−target; Rphi≤0 implies
R2≤0; no n9 q with R2≤0 found. Tensor/additivity not relevant to q-mixtures;
no concavity theorem. No all-n proof. Docs present.

## 6. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true** (semi-audit only): audited w1 dense directions/w2/w4/w3; flagged w4 below_n9:true as pure floating artifact at nearly pure vertex (second weight~5.7e−15), and w2 C1 .429682791139 ~1e−11 below baseline as floating noise not genuine; no interior improvement/no Rphi≤0. w1/w2/w3/w4 docs present. Semi-audit caveat: values/directions from summaries, no full independent recompute. **Open:** no genuine Rphi below n9 .429682791149/no Rphi≤0;
best C1 vertex .429682791149; w1 dense global optimization pending/no output;
w2/w4 sparse/SLSQP searches vertex-limited; Δ343 global proof absent; nonconvex
interior dips not excluded in principle; no all-n proof; float64 only; no exact/
interval cert; no finite-only Θ claim; corridor unchanged.

## 7. Files
`PHASE48_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_dense_simplex/`,
`w2_multiplane_opt/`, `w3_simplex_theory/`, `w4_independent_simplex/`,
`w5_phase48_audit/`.
