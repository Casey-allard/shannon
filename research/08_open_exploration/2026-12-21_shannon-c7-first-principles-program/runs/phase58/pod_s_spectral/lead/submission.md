# Pod S lead submission — Phase 58 (task-234)

- Claimed task-234; same five workers under runs/phase58/pod_s_spectral/.
- **No Rphi below C1 vertex .429682791149129 and no Rphi≤0 found; vertex
  best/strict local min.**
- Baseline C1 q=δ0 Rphi .429682791149129,R2 .261451487651480,D41,RJ
  .202629573137672,Rfull−.047144442520558,gap .168231303.
- **w1 nonanalytic rays (key new finding; output present,docs fallback):**
  all342 rays t∈[1e−7,3e−4] fitted slope(t)=A+C_log log(1/t)+B t,R=R0+A t+
  C_log t log(1/t)+.5B t². **all342 C_log>0,range .642822048188–1.000026313605;
  A range .596769106296–2.648237285708; all_C_positive true; max slope
  residual .0006046.** slope t1e−7 11.92–17.73;t3e−4 6.77–9.72; effective
  f''~−C_log/t→−∞ (at1e−7 −6.43e6..−1.00e7;at3e−4 −2143..−3333). **No finite
  C² Hessian at vertex; standard second-order KKT inapplicable.** R−R0≈
  t[A+C_log log(1/t)]>0 small t; no lower in output.
- w2:2401 evals19.2s best vertex delta0;all342 slopes positive5.342053–7.998694,
  all342 fitted curvature negative−351.396076..−137.824513;ray min seen
  .440754565318;midpoint t=.5 minRphi1.145225105290 c112;refined top-negative
  min.489967957289 c244;most-negative c238/154 −351.396,slope7.934. 11
  supports33 SLSQP starts+sparse hillclimbs none below. docs present.
- w4:all342 pure rays negative curvature count342,min−103.7574919724 c257/142,
  max−55.47353331,median−92.846361725,slopes min5.078048365;150 random tangent
  dirs all negative vHv min−316.101174913,max−240.298372883,median−281.797324623;
  top support[116,59,37];line searches top10 t=.001–1 all above base,best
  .4380666–.4391766 at t=.001;~2088 evals44.2s;best_overall vertex,below_base
  false,Rphi_le0 false;docs present.
- w3:g_c=F_c−F0;all342 first-order positive⇒strict first-order local min;
  critical cone{v≥0,g·v=0} empty/vacuous;H tangent Schur F_cd−F_c0−F_0d+F_00;
  negative curvature with g·v>0 only remote t>2g·v/|vHv|. Finite quartic probes:
  single rays Rphi second −597..−720;mixed−1214..−1368;four-coset(1,11,89,153)
  −2782; all tested t≤.032 above vertex (g1 .429683→.562080;mixed(11,89)→
  .718385). w1 log explains non-C² cusp; docs present.
- w5 semi-audit final **pass:true,audit_complete:true** updated w1 log:baseline
  best;all342 C_log>0,no finite C² Hessian/standard second-order KKT
  inapplicable;w2/w4 finite negative curvature effective finite-step not true
  Hessian;magnitudes differ due normalization/step (Phase48 C1 min8.9645;w2
  5.342–7.999;w4 5.078;curvature w2−351..−138,w4 min−103.757),signs agree,
  not comparable;no Rphi<.429682791149129/no Rphi≤0;w1 docs fallback,
  w2/w3/w4 docs present;semi-audit only no full independent refit.
- Open: no lower/no Rphi≤0;vertex strict local min;all342 negative-curvature
  rays/150 negative tangent dirs but nonanalytic log⇒effective curvature−∞/no
  finite Hessian/second-order KKT;no full finite Hessian;no remote lower
  found;nonlocal search incomplete;no global proof;float64 only;no exact/
  interval cert;no all-n proof;no finite-only Θ;corridor unchanged.
