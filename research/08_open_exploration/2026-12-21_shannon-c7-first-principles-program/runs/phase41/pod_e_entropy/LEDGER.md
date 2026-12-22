# LEDGER (Phase 41) — Pod E, task-191

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-41 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **P6 verification/setup** | w3/w4/w5: W1 rank5 zeros k=3,4; A=W⊗6 rank15625, vars117649, affine dim102024; sum p=1 implied; uniform,K*,lead feasible residual<1e−14. w5 reduced sparse R=W7[:5,:],A=R⊗6 nnz11,390,625,full row rank; w4 full W tensor nnz85,766,121~.686GB,CSR>1GB | **verified** |
| L1 | **LP vertex sampling** | ZERO vertices: w1 sparse A=Wsel^⊗6 nnz11,390,625,CSR~140MB,build.33s,rank15625; HiGHS first random-objective presolve LP seed4101 ran60s+120s≥180s no status/vertex,killed; w2 setup verified CSR~136.75MB,residual7.59e−19; HiGHS random Gaussian seed4141 timed out240s exit124,zero vertices; solver-time failure not infeasibility; w4 full HiGHS NOT run; w5 no vertices to audit | **FAILED/PARTIAL** |
| T1 | **theory/baselines** | vertices support≤15625 BFS (need independent columns); K*,lead support2401 feasible, vertex status not established; H-periodic full quotient support823543>15625 not vertex; sparse≤6 cosets could be; random objective normal-cone measure not uniform; R2/Rphi nonlinear need not minimize at vertices; no monotonicity. Lead baseline .030747107975/.296847404346 pairs K* R2 with another orbit's Rphi-min; K* Rphi=.328194578. Prior phases: specific n6 min R2 .021955432225 (Rphi .327422050195), n6 min Rphi .296847404346; K* R2 .030747107975/Rphi .328194578; leadK R2 .190253473026/Rphi .328820050559. docs present | **proved/empirical** |
| M1 | **Missing** | full HiGHS random-objective LP vertices; reduced sparse model; no vertices/R2/Rphi; no vertex-status proof; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound | **open** |
| A1 | **Audit w5** | PASS2/2 docs present; independent reduced sparse P6 verified; known crystals feasible; no LP vertices delivered (w1/w2 empty,w4 setup,w3 theory) | **audit PASS2/2** |

## Verdict

- **P6 verified/setup only; no random-objective LP vertices sampled/delivered; no vertex R2/Rphi or drop/counterexample/≤0. Baseline pairing warning recorded. Missing full HiGHS run; w5 reduced sparse model available. No all-n proof; no invalid support-E L; no unconditional Theta bound; corridor unchanged; EOH out of scope.**
