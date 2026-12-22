# Phase 50 submission — D141 local moves; no Rphi improvement below .569253308208

**Worker:** c7-s-w2 (task-219, tree-6be26c8968d658d3).

## Seed/best D141
Phase47 w4 best_Rphi_phase29 Kperm rows (4×12):
[[6,4,4,0,0,3,1,4,0,2,0,6],
 [6,6,1,0,0,0,2,4,4,2,0,3],
 [0,0,0,0,0,1,0,0,3,0,0,2],
 [2,2,4,1,2,2,1,2,4,0,3,6]]
perm [0,1,8,4,5,3,6,7,2,9,10,11]; D141,rank4,hitting True all2400/0bad;
**Rphi=.5692533082091198,R2=.3415892356811643,RJ=.26834323051312214,
Rfull=−.047301849339272284,Ea=3.812281431596304,target=2.2449099777066657,
C_full=.11106850250167995.** Our evald .5692533081966134 (float diff1.25e−11).

## Local moves (0.7s)
- Sign flip col0: Rphi/R2 invariant (diff0.0).
- All288 single-entry edits rank4 checked; **104 hitting** evaluated (all2400/0bad);
  **best Rphi stayed baseline .5692533081966134** (best Rphi edit none); best R2
  edit .3279016816290796 at Rphi .6472661966181676,D125 (not Rphi target).
- Greedy multi-edit hillclimb empty (no single edit improves Rphi).
- 66 coordinate single swaps after: best Rphi unchanged; identity optimal.
- Row/GL4 row ops leave K unchanged; sign flips no metric change.
- **No drop below target .569253308208; no Rphi≤0.** Context D149 best Rphi
  .60225073369448 (Phase45), D171 best .59578803808598 (Phase46), both > record.

## Coverage gaps
(b) D141 underlying n9 base all343 shears NOT run. (c) No new SLSQP/local search
on next seeds here; prior Phase45/46 results cited. No global-min/counterexample
claim; all numeric double; no exact certificate; no finite-only Theta(C7) claim;
no all-n proof.

## Files
- `scripts/01_D141_local.py`
- `outputs/01_D141_local.json`, `02_summary.json`, `run.log`
