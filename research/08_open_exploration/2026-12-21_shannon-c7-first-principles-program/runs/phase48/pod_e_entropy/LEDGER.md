# LEDGER (Phase 48) - Pod E, task-212

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-48 results | Status |
| :--- | :--- | :--- | :--- |
| E1 | evaluator/convention | q=δ0 crystal uniform H → C1 baseline R2 .261451487651,Rphi .4296827911491303,D41; q=uniform1/343 full uniform F7^9 R2 6.332394697065,Rphi6.659396019626, NOT crystal; w3 numeric14.725 wrong flagged; w4/w5 verify vertices equal across s. | verified; convention corrected |
| T1 | w3 theory | p_q=q_{Kx}/|H|,|H|117649,quotient343; every q∈Δ343 P9 face; row law Z0=|H|θ^-9=2.415977352616; q=δ0→D41; φ not concave,nonsmooth,C nonlinear→no convexity; boundary KKT diagnostics only; bounds Rphi≥R2≥RJ,Rphi≥−target,Rphi≤H−L≤.882103906; δ0 margin .429682791; no positive lower bound. docs present. | theory/proof partial |
| R1 | w4 random/perturb | 24 nonvertex evals only: C1 Dirichlet Rphi4.535–6.469,R2 4.092–6.121; perturb eps.02/.05/.2 Rphi .624152/.872338/2.000594; C2 Dirichlet4.498–6.469,perturb .623613–1.964744; C3 Dirichlet4.546–6.466,perturb .631663–1.982786; all far above vertices; no SLSQP/PG/FW/boundary KKT. docs present. | partial; no optimization |
| A1 | audit | w5 PASS2/2 docs present independent evaluator/q=δ0 exact; flags w3 numeric, w4 grid artifact −4.38e−8; w2 limited delivered/no docs. | audit PASS2/2 |
| M1 | Missing | completed SLSQP/projected-gradient/Frank-Wolfe/boundary KKT and best nonvertex q; exhaustive convergence coverage; corrected w3 uniform numeric; proof positive lower bound; no below baseline/≤0; no all-n proof; no unconditional Theta. | open |

## Verdict

343-coset H-periodic evaluator verified; crystal q=δ0 baseline Rphi .429682791149. NO SLSQP/PG/FW completed or best nonvertex q delivered; w4 random/perturb24 evals all above vertices; w2 limited FW/EG/SLSQP2 delivered returning vertex baseline; w1 honest partial delivered; w5 PASS2/2 docs; w3 numeric flagged. No Rphi below .429682791149 or≤0. No all-n proof/unconditional Theta. Corridor unchanged; EOH out of scope.
