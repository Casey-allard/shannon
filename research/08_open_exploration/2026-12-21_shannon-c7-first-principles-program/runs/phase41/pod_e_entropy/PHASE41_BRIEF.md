# Pod E — Phase 41 brief (goal round 40): sample random-objective LP vertices of full n6 face P6 with HiGHS; evaluate R2/Rphi

**Phase 41 · task-191 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase41/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. HiGHS via scipy.optimize.linprog(method='highs') or highspy if installed; no installs.

## Mission

**Sample random-objective LP vertices of full n6 face P6** (7^6=117649 vars, rank5^6=15625 equality constraints, p≥0) using HiGHS; evaluate R2/Rphi at vertices; seek below n6 min `.030747107975`/`.296847404346` or counterexample. Deliver PHASE41_RESULTS/blocker/ledger.

## P6 formulation — locate/verify from prior campaign code (critical first step)

Lead states full n6 face P6 has **7^6 vars, rank5^6=15625 constraints, 117649 nonnegative**. Prior phases used Fourier/projector matrices R_n or parity constraints and D-trie. Inspect prior scripts (e.g. Phase0/early pod_e scripts entropy_lib/opt_lib, runs/phase*/members/.../scripts, campaign root) for exact `R6`/`W`/face matrix construction, `u1`, θ, R2/Rphi/D-trie evaluators. Do not guess matrix orientation; verify:
- matrix A shape (15625,117649), rank15625 over R (or consistent equality rank), constraints A p=0? or `R6 p=0`; feasibility set contains known n6 crystals: uniform K⊥ on K* (D11) and lead K (D13), H n3 etc; verify `A p=0`, p≥0, sum p=1 maybe implied?
- Check known n6 crystal values: K* R2 `.030747107975`,Rphi `.328194578`, R_J `−.020398119960`, D11; lead K R2 `.190253473026`,Rphi `.328820050559`,D13; n6 R2-min orbit `.0219554322`/Rphi `.327422050` (recorded prior phases; lead baseline `.030747107975/.296847404346` appears to pair K* R2 with n6 Rphi-min `.296847404346` at another orbit—flag/clarify); n6 Rphi min `.296847404346`.
- LP: maximize or minimize c·p subject to A p=0, p≥0 (and sum p=1 if not implied; note A may include constant mode? Verify). Random objective c (Gaussian/sparse/structured), HiGHS returns basic feasible vertex p; confirm support size≤15625 (basic), A residual, nonnegativity, optimal status. If raw LP has unbounded/degenerate scaling, add sum p=1 constraints or box; document exact LP.
- **Efficiency:** 117649 vars ×15625 sparse constraints memory/time; build scipy sparse CSR from tensor/Fourier structure or use prior matrix builders. Each HiGHS solve may take seconds/minutes; cache/reuse model; report timing. If full 15625 equalities too heavy, reduce only with proof/equivalence (e.g. eliminate dependent constant-mode rows) and record.

## Tasks

1. **w1:** locate/verify P6 matrix and LP setup; obtain known crystal feasibility/baseline; run first random-objective HiGHS vertices; verify vertex/basic support; report timing/status; evaluate R2/Rphi by existing D-trie.
2. **w2:** sample many random-objective LP vertices (Gaussian/sparse/structured objectives, multiple seeds) with HiGHS; evaluate R2/Rphi; seek below n6 minima/counterexample; report vertices/support/values/coverage.
3. **w3:** theory P6 polytope/vertices, equality rank, basic feasible support≤rank, relation known crystals to vertices; random-objective vertex sampling distribution; possible R2/Rphi behavior; no overclaim.
4. **w4:** independent random-objective sampling and targeted objectives (e.g. directed away from known crystals or at their features); evaluate vertices; seek below/counterexample; report minima/coverage/timing.
5. **w5:** PTC audit: independent verify A/rank/feasibility and sampled vertex optimality/vertex status; recompute R2/Rphi; audit claims.

## Deliverables

Root: `PHASE41_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
