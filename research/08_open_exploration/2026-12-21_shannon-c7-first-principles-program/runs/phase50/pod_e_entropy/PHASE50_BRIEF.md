# Pod E — Phase 50 brief (goal round 49): scan all 343 shears from many distinct n9 hitting bases (n9 Rphi-min, n9bestR2, orbit5/6, greedy) and order variants for R_phi; seek below n9 .429682791149 or ≤0, or improve n12 record .569253308209

**Phase 50 · task-218 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase50/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Context / task

Current records: n9 Rphi-min `.429682791149` (C1 K rows `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`); n12 Rphi best `.569253308209` (D141, Phase29 base+optimized order; previous `.573899`); n12 R2-negative witnesses D171/D149; n6 Rphi min `.296847404346`; n9bestR2 Rphi `.516431574789`; n15 correction `.726389806580` (n12bestRphi⊕line). n12 Rphi D141 plane arose from n9/coset order optimization in Phase29/30/44/45; **locate exact 343-shear construction/definition in prior scripts** (grep runs/phase29,30,35,44,45,46,47 for shear/343/upper block; likely n12 K=K9⊕line with upper-block/row shears parameterized by α∈F7^3=343; verify by reproducing known sheared rows/values). If definition differs, record explicitly and verify hitting/rank.

**Task:** Scan **all 343 shears from many distinct n9 hitting bases** — including n9 Rphi-min, n9bestR2, orbit5/6 bases (from phase27/29/30/34/35), greedy bases (phase29/30) — and **order variants** for **R_phi**; seek **below n9 `.429682791149` or Rphi≤0**, or **improve n12 record `.569253308209`**. For each base/shear: verify rank4/hitting all2400 nonzero n12 codewords (or n9? report), compute D-trie/D size and exact R2/Rphi/RJ/Rfull; optimize/reorder for Rphi when promising. Report bases/rows, shear parameter, values, D, coverage/timing, best candidates. Also try shear+order variants and multi-step local Rphi search if time allows; no approximate claimed minima; no unconditional Theta.

## Tasks

1. **w1:** locate/verify shear construction & n9 Rphi-min base; scan all343 shears (+order variants for best) evaluating exact Rphi/R2/D; seek below n9/improve n12; report.
2. **w2:** scan all343 shears from n9bestR2 and orbit5/6 n9 bases (+order variants) for Rphi; exact eval; seek below n9/improve n12; report bases/values.
3. **w3:** theory shear structure/order dependence/Rphi effects; why 343; possible lower bound/drop mechanism; relation to n12 D141 .569253; no overclaim.
4. **w4:** scan all343 shears from greedy/other distinct n9 bases + order variants/local Rphi; seek below n9 or improve n12 record; report.
5. **w5:** PTC audit independent shear reproduction/rank/hitting/D/Rphi for best candidates; PASS/FAIL.

## Deliverables

Root `PHASE50_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
