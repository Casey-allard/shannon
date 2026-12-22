# Pod S — Phase 58 LEDGER (task-234, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BP1 | Baseline/KKT setup | VERIFIED | C1 vertex Rphi.429682791149129,R2.261451487651480,D41,gap.168231303;Phase48 all342 first slopes positive; w3 g_c=F_c−F0, critical cone empty/vacuous, local min strict for C¹; docs present. |
| BP2 | w1 nonanalytic rays | KEY FINDING audited w5 summary | all342 rays t1e−7..3e−4 slope=A+C_log log(1/t)+Bt,R=R0+A t+C t log(1/t)+.5B t²; all342 C_log>0 .642822048–1.000026314,A .596769106–2.648237286,resid slope≤.0006046; slope1e−7 11.92–17.73,3e−4 6.77–9.72; effective curvature−C/t→−∞; no finite C² Hessian/standard second-order KKT inapplicable; R rises via t[A+C log]>0; no lower in output; docs fallback. |
| BP3 | w2 curvature/local search | VERIFIED w5 semi | 2401 evals19.2s best vertex delta0;all342 slopes5.342–7.998,all342 fitted curvature−351.396..−137.825;ray min.440754565;midpoint min1.145225;11 supports33 SLSQP starts+sparse hillclimbs no descent;docs present. |
| BP4 | w4 independent Hessian/search | VERIFIED w5 semi | all342 curvature negative min−103.757 c257/142,max−55.474,median−92.846,slopes min5.078;150 random tangent dirs all vHv negative min−316.101,max−240.298,median−281.798;top support[116,59,37];line searches t=.001–1 all above base;best_overall vertex,below_base false,Rphi_le0 false;~2088 evals,44.2s;docs present. |
| BP5 | w3 finite probes/theory | VERIFIED numeric | quartic Rphi second single rays−597..−720,mixed−1214..−1368,four-coset−2782; all tested t≤.032 above vertex; finite fits not true Hessian due non-C²;critical cone vacuous;docs present. |
| BP6 | Normalization discrepancy | FLAGGED | finite-fit slopes/curvature magnitudes differ across Phase48/w2/w4 (Phase48 min8.9645,w2 5.342–7.999,w4 5.078;curvature w2−351..−138,w4 min−103.757) due step/normalization; signs agree; not comparable; w1 log resolves divergence. |
| BP7 | w5 semi-audit | pass:true | final pass true updated w1 log;baseline best;all342 C_log>0,no finite Hessian,effective−∞;w2/w4 finite effective not true Hessian;no lower/no≤0;semi-audit only no full independent refit. |
| BP8 | Open | OPEN | No Rphi below .429682791149129/no Rphi≤0;all342 rays negative curvature;nonanalytic log⇒no finite Hessian/second-order KKT;no remote lower found;nonlocal search incomplete;no full Hessian/global proof;no all-n;float64;no exact cert;no finite-only Θ;corridor unchanged. |

## One-line outcome
C1 vertex .429682791149129 best/strict local min; no Rphi<.429682791149/no≤0. All342 pure rays negative curvature; w1 nonanalytic slope=A+C log(1/t)+Bt all342 C_log>0 .642822–1.000026,A .59677–2.64824,effective f''−C/t→−∞⇒no finite C² Hessian,standard second-order KKT inapplicable; finite fits w2/w4 negative −351..−138/−103.8,150 tangent dirs all neg min−316.1; line searches all above;w2 2401 evals best vertex;w3 critical cone empty;w5 audit pass true;w1 docs fallback;float64;no all-n;corridor unchanged.
