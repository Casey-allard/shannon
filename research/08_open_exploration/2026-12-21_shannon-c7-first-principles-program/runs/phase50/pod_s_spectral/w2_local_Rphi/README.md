# Phase 50 / Pod S / c7-s-w2 — local moves around D141 Rphi record

**Write scope:** this directory only (`runs/phase50/pod_s_spectral/w2_local_Rphi/`).
No git/installs/pycache/other-pod writes.

## Result: D141 Rphi record survives local moves; no drop below target

Seed from Phase47 w4 `01_Rphi_perms.json`:
`best_Rphi_phase29` ordered Kperm rows (4×12):
```
[[6,4,4,0,0,3,1,4,0,2,0,6],
 [6,6,1,0,0,0,2,4,4,2,0,3],
 [0,0,0,0,0,1,0,0,3,0,0,2],
 [2,2,4,1,2,2,1,2,4,0,3,6]]
```
perm from Phase47 w4 `[0,1,8,4,5,3,6,7,2,9,10,11]`; D141; rank4;
hitting True all2400 nonzero/0bad; **Rphi=.5692533082091198,
R2=.3415892356811643, R_J=.26834323051312214, R_full=−.047301849339272284,
Ea=3.812281431596304, target=2.2449099777066657, C_full=.11106850250167995.**
(Our evald gives Rphi .5692533081966134, difference1.25e−11 from rounding of
Phase47 record.)

Our own local search (`01_D141_local.json`,0.7s):
- **Sign flip col0:** Rphi and R2 identical to machine precision (diff0.0);
  coordinate reflection symmetry as expected.
- **Exhaustive single-entry edits** of ordered K: 288 candidates checked rank4;
  **104 hitting** (all2400/0bad) evaluated; **best Rphi remained baseline
  .5692533081966134** (no improving edit).  Best R2 edit lowered R2 to
  .3279016816290796 but its Rphi=.6472661966181676 (worse), D125, rank4/hitting.
  Full top/most data in JSON.
- **Greedy multi-edit hillclimb:** no single edit improved Rphi from base, so
  trajectory empty (no multi-edit step).
- **Coordinate single swaps after greedy:** 66 evals; best Rphi unchanged;
  identity perm optimal.  (Phase47 w4 already order-searched this seed.)
- Row/GL4 row operations leave K unchanged; column sign flips no metric change.
- **No Rphi below .569253308208 and no Rphi≤0 found**; D141 record remains best
  known Rphi at n12. (Context from Phase45/46: D149 Rphi best .60225073369448,
  D171 Rphi best .59578803808598 — both >.569253.)

## Coverage gaps / caveats
- **(b) D141 underlying n9 base all343 shears/local mutations NOT run**; no
  family(b) scan before wrap.
- **(c) no new SLSQP/local search** on D149/D171/next seeds here (prior Phase45/46
  local results cited read-only; D149/D171 Rphi bests above).
- No n12 order/entry move lowered Rphi; best R2 edit not relevant to Rphi target.
- All numeric double; no exact certificate; no finite-only Theta(C7) claim; no
  all-n proof; no global minimum claim.

## Files
- `scripts/01_D141_local.py`
- `outputs/01_D141_local.json`, `02_summary.json`, `run.log`
