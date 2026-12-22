# Pod E — Phase 46 brief (goal round 45): local order/edit optimization around n12 D171 record R2 .013283064285; seek below n9 .006290758767/.429682791149 or ≤0

**Phase 46 · task-206 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase46/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Start witness (Phase45 record)

K12 rank4 rows (from PHASE45_SYNTHESIS):
`[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`
Hitting all2400 nonzero codewords (bad0), **D=171**, Z/Ea etc; **R2=.0132830642853**,Rphi=.638258822395,RJ=−.059821711058,Rfull=−.200704186987,H−L=1.176138541482. Known from Phase45: R2 .013283 is below n6 a=.021955432225 and below n18 2b=.012581517534? Actually .013283 > .0125815 (synthesis says below n18's2b .012581517534 — verify; numeric .013283 > .012581, likely wording error; record actual). Still ~2.11× above n9 .006290758767. Search prior phase45 files (runs/phase45/pod_s_spectral/w1_order_opt, w2_more_shears outputs) for witness rows/order and methods. Verify rank4,hitting,D171,values before optimize.

## Task

1. **All 66 coordinate swaps** (permutations) from D171 witness; D invariant171; evaluate R2/Rphi; report best swap/order.
2. **Single-entry edits** to K generator rows: each of 4×12 entries, all 6 alternative values mod7 (288 candidates); test rank4 (or rank4), hitting all2400 nonzero codewords, evaluate D-trie and R2/Rphi; record hits/failures, best values; then iterative best-edit hillclimb/SA/tabu including edits+swaps.
3. **Permutation hillclimb/SA** and combined order+edit local search; seek **below n9 .006290758767 R2 and/or below .429682791149 Rphi** or R2/Rphi≤0. No approximate claimed minima; verify candidates.

## Tasks

1. **w1:** load/verify witness; all66 swaps; single-entry edits all288 hitting/rank/D/R2/Rphi; report best/coverage/timing.
2. **w2:** independent local search: permutation hillclimb/SA/tabu + iterative single-entry edit hillclimb; evaluate; seek drop/≤0; report best rows/orders/values/coverage.
3. **w3:** theory permutation/D invariance, single-entry edit effects on K/D/hitting; D171 vs D149/D39; lower bound/order arguments; possible drop; no overclaim.
4. **w4:** independent aggressive combined local/SA/tabu search around D171; all swaps/single edits; seek below n9/≤0; report minima/coverage.
5. **w5:** PTC audit: independent witness values/D171/hitting, swap/edit/best candidate recomputation; PASS/FAIL.

## Deliverables

Root `PHASE46_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
