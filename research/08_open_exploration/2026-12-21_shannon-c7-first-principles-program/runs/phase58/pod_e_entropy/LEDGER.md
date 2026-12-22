# LEDGER (Phase 58) - Pod E, task-233

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| R1 | all342 rays | D1 positive all; symmetric D2 negative all but scales -const/h (w1 fit c .521614-1.102396; w2 g7 -13900,-2861,-1462,-750,-384 for h1e-4..4e-3); boundary singular C->1 not interior Hessian. | negative curvature boundary singular |
| P1 | profiles | w1 all342 t.01..1 Rphi>baseline .429682791149; min .476347904; g1 .487569..1.396795.. .868538; w4 min at t1 all342. | NO dip below baseline |
| I1 | sparse interior | w2 32 mixtures x64 dirs negative32/64,min -258.557 base1.806811; two_g1_t.25 base1.064884 D2 -8.57065; best dip vertex,below_vertex/n9 False,any<=0 False. w4 random dirs negative -47 to -511 bases.929-.956,line moves remain high. | negative curvature high region only |
| T1 | theory | phi nonsmooth at C=1; D2~-const/t; delta0 strict first-order local min; KKT critical cone; no lower. | proved mechanism |
| A1 | audit | all w1-w5 docs present; w5 PASS4/4. | partial |

Verdict: no lower Rphi/interior dip/<=0; baseline unchanged; corridor unchanged; EOH out of scope.
