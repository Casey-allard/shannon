# Pod E — Phase 42 brief (goal round 41): random-objective HiGHS vertices of full P4 (dim1776) and P5 (dim13682); evaluate R2/Rphi

**Phase 42 · task-194 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase42/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Use scipy.optimize.linprog(method='highs') or highspy; no installs.

## Mission

**Sample random-objective LP vertices of full P4 and P5 faces via HiGHS**; evaluate R2/Rphi; **seek below n9 `.006290758767`/`.429682791149` or n3 H `.081251211`/`.152490662` or counterexample.** Deliver PHASE42_RESULTS/blocker/ledger.

## P4/P5 setup (Phase41-verified pattern; tiny vs P6)

`P_n={p≥0: W1^{⊗n} p=θ^{-n} 1}`. W1=W7 has eigenvalues `[2.109916264,1.692021472,.753020396,~0,0,.753020396,1.692021472]`, zeros k=3,4, rank5. Set `R=W1[:5,:]` rank5, `A=R^{⊗n}` shape `5^n × 7^n`, full row rank5^n; `b=θ^{-n} 1`; sum p=1 implied; affine dim `7^n−5^n`. Equivalence `W1=S R,S=W1 pinv(R),S1=1`.
- **P4:** vars `7^4=2401`, constraints `5^4=625`, affine dim `2401−625=1776`; A nnz `625·3^4=50,625`; CSR small (~<1MB).
- **P5:** vars `7^5=16807`, constraints `5^5=3125`, affine dim `16807−3125=13682`; A nnz `3125·3^5=759,375`; CSR ~10MB.
- Vertices support≤5^n (625 or3125; nondegenerate exactly). Known crystals/support much smaller; check feasibility `Ap=b`, p≥0,sum1. LP max/min `c·p` subject `A p=b,p≥0`; HiGHS returns basic vertex. Random objectives Gaussian/sparse/structured; report status, support, objective, residual, timing.
- Evaluate R2/Rphi at vertices via existing n4/n5 D-trie (search prior phases' scripts; e.g. Phase0–35 entropy evaluators) OR direct formulation: for p on support, R_n and R2=Σg_i, Rphi=Σφ(C_i); must match known crystals/baselines. Report R_J,R_full and D if D-trie used.
- Baselines: n9 best `R2=.006290758767`,Rphi `.429682791149`; n3 H `R2=.081251211`,Rphi `.152490662` (verify exact labels/definitions from prior); n6 minima R2 `.021955432225`/Rphi `.296847404346`; known n4/n5 crystals values from prior phases if available. Seek below targets or ≤0.
- P4/P5 much smaller than P6 (which timed out at ≥180–240s with A=R⊗6 nnz11.39M); expect many HiGHS solves feasible. If solver slow, use presolve/IPM/dual simplex/warm starts/time_limit and record partial.

## Tasks

1. **w1:** P4 LP setup/verify rank625/known crystal feasibility; run many random-objective HiGHS vertices; evaluate n4 R2/Rphi; seek below n9/n3 baselines or counterexample; report vertex supports/values/timing.
2. **w2:** P5 LP setup/verify rank3125/known feasibility; run random-objective HiGHS vertices; evaluate n5 R2/Rphi; seek drop/counterexample; report values/coverage/timing.
3. **w3:** theory P4/P5 polytope vertices/support/affine dims; relation known crystals/vertices; random-objective normal cone sampling; possible R2/Rphi drop; no overclaim.
4. **w4:** independent random/targeted objective HiGHS sampling on both P4 and P5; evaluate vertices; seek below targets/counterexample; report best/coverage.
5. **w5:** PTC audit: independent A/rank/feasibility, vertex optimality/status, recompute R2/Rphi for best vertices; audit claims.

## Deliverables

Root: `PHASE42_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
