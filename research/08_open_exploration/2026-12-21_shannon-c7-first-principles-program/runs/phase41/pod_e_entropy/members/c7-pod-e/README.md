# c7-pod-e — Phase 41 lead (full P6 LP vertex sampling NOT run/delivered; P6 verified/setup only; no vertex R2/Rphi/drop; baseline pairing warning)

**Phase 41 · task-191 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

## What happened

1. Claimed task-191; created phase-41 dir + `PHASE41_BRIEF.md`; reactivated same five workers for random-objective HiGHS vertices of full P6.
2. w3 theory: P6={p≥0:W⊗6p=θ^-6 1}; W1 zeros k=3,4; rankA15625,vars117649,affine dim102024; sum p=1 implied; BFS support≤15625 need independent columns; K*,lead support2401 feasible but vertex status unproven; random objective normal-cone measure not uniform; R2/Rphi need not min at vertices. Baseline correction: lead .030747107975/.296847404346 mixes K* R2 with another orbit's Rphi-min; K* Rphi .328194578; n6 R2-min .021955432225 (Rphi .327422050195); n6 Rphi-min .296847404346.
3. w4 setup verified W tensor nnz85,766,121 (~.686GB CSR>1GB), K/K* feasible residual6.5e−19; full HiGHS LP NOT run; zero vertices. w5 PTC PASS2/2 docs: reduced sparse R=W7[:5,:],A=R⊗6 nnz11,390,625 full row rank15625; known crystals feasible; no vertices delivered to audit. w1 now delivered honest partial/timeout docs: sparse A=Wsel^⊗6 nnz11,390,625,CSR~140MB,build.33s; known crystals feasible; HiGHS first random-objective LP ran60s+120s≥180s with NO status/vertex, killed; zero vertices. w2 no deliverables; no sampled vertex.
4. Synthesized PHASE41_RESULTS.md/json, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, outputs/lead_phase41_summary.json.

## Outcome

- **P6 verified/setup only; no random-objective LP vertices sampled/delivered; no vertex R2/Rphi/drop/counterexample/≤0. Missing full HiGHS run; w5 reduced sparse model available. No all-n proof; no invalid support-E L; no unconditional Theta bound; corridor unchanged.**

## Files

`README.md`, `submission.json`, `outputs/lead_phase41_summary.json`. Root: `PHASE41_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, `PHASE41_BRIEF.md`.
