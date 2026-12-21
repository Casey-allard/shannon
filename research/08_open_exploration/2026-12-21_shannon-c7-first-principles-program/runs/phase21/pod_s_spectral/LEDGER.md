# Pod S — Phase 21 LEDGER (task-132, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN, NOT DONE. All writes
under `runs/phase21/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AH1 | Full586 orbit data | VERIFIED (w4,w1,w2,w5) | G order16464; monomial orbits degree≤3 counts [1,1,20,564]=586; orbit-size sums [1,343,58996,6784540]=raw; nonconstant total6,843,879; reps/sizes/members saved w4. |
| AH2 | Rank137 on P3 | VERIFIED (w4,w1,w2,w5) | w4 600pts rank137 tol1e−10 (121 tol1e−7),svmax34.79262,svmin1.71e−19; w1 train180 rank137,sv19.0567/1.676e−17; w2 A140×586 rank137. 449 dependencies; coefficients nonunique; w4 least squares residual7.3e−14 with296 neg/290 pos coeffs not cert. |
| AH3 | w1 full586 LP infeasible/Farkas | NUMERICAL INFEASIBLE (w1) | M_train180(+40 heldout); HiGHS status2 Infeasible; Farkas b·y=−.002835554826845<0,minAᵀy=−1.7347e−18(float zero),||y||2=11.825858,||y||1=149.4145,entries∈[−1,1]; A,b not persisted, exact recheck unavailable. Restricted41(rank21) also infeasible, superseded. |
| AH4 | w2 full586 independent/Farkas rounding | NUMERICAL INFEASIBLE, rational y robust | A140×586, q range[1.2514463018,1.2658222974]; rank137; raw q·y=−.001307884884198529,minAᵀy=−8.6736e−19,||y||2=9.8982,||y||1=108.2677424; rounded y/1000 max|y|1,||y||1=108.266,q·y=−.0012239837042946622<0,minAᵀy=+1.1843951790732696e−9>0; tolerance eps_q<1.13053378e−5,eps_A<1.09396780e−11 suffices; sign(y) fails minAᵀy=−4. Float samples not formal exact cert. |
| AH5 | Max feasible/dual/minimax | VERIFIED NUMERICAL (w2/lead) | exact uniform slack A c+t1=q max t*=−.36149809548683476; underfit Ac+t1≤q t*=1.2514463018 trivial c0; overfit Ac−t1≥q unbounded; minimax residual min||Ac−q||∞=s*=2.18155502236e−5 (lead same from saved A140,q140); degree2 LP infeasible Farkas q·y≈−.86952696 superseded. |
| AH6 | w3 counterexample/local search | NEGATIVE SAMPLED | known Q min .002224761133 H/p_outer; H tangent LP min∇Q(H)·d=+2.514626657775>0,max|Ad|7.3e−13; H first-order optimal; d_H ray increases .002476(t1e−4)→.117007(t.05); SLSQP H .002224761,uniform .856718,random vertex1→.270833(>>H),3 starts not done; Phase19 samples/p_t positive; no Q<0/explicit separating point. |
| AH7 | w4 rank/orbit | VERIFIED | rank137 at600 positive affine points,svmax34.79262,svmin1.71e−19; 449 dependencies due face ideal W3p=M1+degree≤3 relations; mixed-sign least squares not cert. |
| AH8 | w5 audit | PASS | re-audit pass true,audit_complete true,discrepancies empty numerical-only caveat; independently recomputed w2 raw/rounded Farkas and rank137 on saved A140×586,q; w1 signs consistent (matrix not persisted); w4 data consistent; w3 no negative; strong numerical not rigor exact. |
| AH9 | **Degree≤3 586-orbit Handelman LP** | **NUMERICALLY INFEASIBLE** | Full586 ansatz c_o≥0 fails on sampled P3 points (w1,w2,w5); no exact rational/algebraic/interval proof yet. No degree≤3 invariant orbit-sum Handelman certificate. |
| AH10 | Exact rational/interval Farkas proof | OPEN/NOT DONE | A,q float64 sample evals; rounded y strict margins+tolerances robust expected~1e−12; need rigorous entrywise error bounds or exact algebraic sample system. w1 matrix not persisted. |
| AH11 | Higher degree/SDP/other cert | NOT ATTEMPTED | degree4+ Handelman, coordinate-symmetry block Gram SDP, nonlinear/non-invariant/other certificates not tried. No proof Q_C0*≥0/R_full≥0. |
| AH12 | Q<0 counterexample/explicit p separation | NOT FOUND | Farkas dual separates sampled LP value cone, not p∈P3 with Q<0; w3 no negative; min +.002224761 H/p_outer; full Hessian/global not done. |
| AH13 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only Θ claim. |

## One-line Phase-21 outcome
Full586 degree-3 orbit-sum Handelman LP: rank137, numerically INFEASIBLE
(w1 Farkas b·y=−.00283555; w2 q·y=−.001223984 rounded y/1000,minAᵀy=+1.184e−9;
minimax residual2.18e−5,uniform slack t*=−.361498); no exact rational/interval
proof yet; no Q<0 counterexample (min+.00222476 H/p_outer). Degree≤3
orbit-sum Handelman certificate ruled out numerically; higher-degree/other
cert or counterexample open; corridor unchanged.
