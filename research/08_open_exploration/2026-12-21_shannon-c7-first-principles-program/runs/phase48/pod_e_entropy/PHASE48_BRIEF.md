# Pod E — Phase 48 brief (goal round 47): projected-gradient/SLSQP over 343-coset simplex q∈Δ343 of n9 Rphi-best plane (C1 .429682791149) and other n9 Rphi planes; seek below .429682791149 or ≤0

**Phase 48 · task-212 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase48/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No installs.

## Mission/context

n9 hitting planes K≤F7^9 dim3, H=K⊥ size7^6=117649, quotient F7^9/H ≅ F7^3 has **343 cosets**. **H-periodic densities** p_q on F7^9: p_q is constant on each coset of H/K? (q∈Δ343), includes uniform q (crystal) at q_c=uniform on K (or appropriate quotient). Earlier phases (prior H-periodic SLSQP work) likely have exact coset evaluation code for R_phi(q); search prior runs/scripts for `343`, `coset`, `SLSQP`, `H-periodic`, `C1`, `q`. Target: **n9 Rphi-best plane C1** with uniform crystal Rphi `.429682791149` (prior row candidate n9Rphimin K rows `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`, R2 `.261451487651`,Rphi `.429682791149`, D41; verify plane/C1 label from prior optimization outputs). Other n9 Rphi planes: n9best R2 plane `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]` Rphi `.516431574789`, plus local Rphi planes `.444148`, `.464045`, `.464076`, etc from prior phase29/35 outputs.

**Optimize R_phi(q)** over q∈Δ343 (q_i≥0,Σq=1) using projected-gradient/SLSQP (and/or Frank-Wolfe/exponentiated gradient/multi-start); **evaluate exact R_phi** (and R2/RJ/Rfull/D maybe); verify uniform q recovers crystal value `.429682791149` (or initial best). Seek **R_phi below `.429682791149` or ≤0**. Boundary solutions allowed; report q support/weights, K plane rows/order, exact R_phi/R2, gradient/KKT diagnostics, starts/coverage/timing. No approximate claimed minima; no unrestricted q outside H-periodic face.

## Tasks

1. **w1:** locate/derive exact 343-coset q evaluator & C1 plane; verify uniform crystal value; implement projected-gradient/SLSQP; run multi-start on C1; seek R_phi<.429682791149 or≤0; report q/best/coverage.
2. **w2:** independent projected-gradient/SLSQP/Frank-Wolfe/exponentiated-gradient on C1 and other n9 Rphi planes; multi-start/random simplex starts; exact R_phi; seek below baseline/counterexample; report.
3. **w3:** theory H-periodic q∈Δ343, R_phi formula/cosets; convexity/concavity/smoothness; uniform/boundary KKT; possible lower bound/obstruction; relation to crystal minima; no overclaim.
4. **w4:** independent aggressive optimization/multi-start on C1 and other n9 Rphi planes (SLSQP/PG/Frank-Wolfe/boundary search); seek below .429682791149 or≤0; report.
5. **w5:** PTC audit: independent coset evaluator, uniform q and best q exact R_phi/R2 recompute; audit w1–w4 claims; PASS/FAIL.

## Deliverables

Root `PHASE48_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
