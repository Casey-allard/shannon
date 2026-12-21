# Pod S — Phase 16 (`c7-pod-s`, task-118, tree-6be26c8968d658d3)

Focus: optimize R_phi (and R2) over P_n=kerR_n∩Δ at u1 starting at H n3 and
H×H n6; gradients/Hessian/descent/projected optimization/LP mixtures; any
p with R_phi≤0 refutes sequential bound; else local/global evidence. No
finite-only Θ claim.

Read: PHASE16_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_n3_optim/, w2_n6_optim/, w3_mixtures_global/,
w4_theory_deriv/, w5_phase16_audit/.

Headline: no p with Rφ≤0 or R2≤0 found; H n3 Rφ=.152490662954,R2=
.081251211089 remains best; H×H n6=.304981325907/.162502422177=2×; all
random vertices/mixtures/SLSQP starts/local rays/product/P2/P3 tests
positive above H/H×H. H local min sampled but singular boundary (φ not C²
at C=1; ordinary Hessian nonexistent); interior mixture Hessian strongly
indefinite (Rφ all218 eig negative; R2 217 neg+98.61) ruling out naive
convexity. Non-product n6/global P6 untested; global positivity/minimality
OPEN; no counterexample; sequential bound unrefuted/unproved; corridor
unchanged.
