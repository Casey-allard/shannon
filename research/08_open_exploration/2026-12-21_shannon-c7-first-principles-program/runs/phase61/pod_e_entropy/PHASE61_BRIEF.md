# Pod E — Phase 61 brief (goal round 60): from n12 D153 record Rphi .565016543052 (see PHASE60_SYNTHESIS), run all66 swaps, all288 single-entry edits, permutation hillclimb/SA; evaluate Rphi; seek lower/counterexample; deliver PHASE61_RESULTS/blocker/ledger

**Phase 61 · task-242 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase61/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## New n12 global record from PHASE60_SYNTHESIS (corrects prior D141 .569253308209)

D153 witness RREF order0..11:
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
Verified rank4, all2400 nonzero codewords hit bad0, D153, Rphi .565016543052–.565016543059,R2 .343297148991,RJ .257369186786,Rfull−.147573449896. Beats old D141 .569253308209 by .004236765; still positive and above n9 .429682791149. NOTE Pod E Phase60 root reported old D141 baseline; PHASE60_SYNTHESIS supersedes it. Reuse exact n12 evaluator/validator from Phase60 w5 harness or Phase51/46/47 tools (`runs/phase60/pod_e_entropy/members/c7-e-w5/scripts/phase60_harness.py`, etc); brute hitting2400, rank4, D=Kperp∩{0,±1}^12 enumerated, exact phi trie. φ grid vs exact: exact Rphi record .565016543052; grid offsets ~5e−6, use high precision/exact evaluation for claims.

## Task

1. **Baseline** verify D153 K rows: rank4,D153,hitting bad0/2400, exact Rphi/R2/RJ/Rfull (recompute).
2. **All66 coordinate swaps** (pairs i<j among12 columns) of D153 RREF: hitting/rank/D invariant (D relabeled/order; rank/hitting preserved); evaluate exact Rphi/R2/RJ/Rfull for every one; report distribution/best if lower than record (or equal).
3. **All288 single-entry edits**: 4 rows×12 columns×6 alternative F7 values replacing one entry. Canonicalize RREF/rank; for each feasible rank4+hitting candidate evaluate exact D/Rphi/R2/RJ/Rfull. Count rankfail/hitfail/feasible; report best, any below record/≤0. (May need RREF after edit; row-space may equal original for some edits—dedup optionally; report raw vs unique.)
4. **Permutation hillclimb/SA** over coordinate permutations π∈S12 (hitting/rank preserved; D relabeled; Rphi/R2/RJ/Rfull order-dependent): best-improvement/first-improvement swap hillclimb from baseline and multiple restarts/random permutations; simulated annealing with swap moves and restarts; optionally insertion/reversal moves; track best exact Rphi/D/π, convergence/history, budget/evaluations. Seek below .565016543052 or ≤0; report if no improvement.
5. If time, targeted neighborhood of any new best; validate any new candidate independently rank4/hitting2400/D/exact Rphi.

## Worker assignments

1. **w1:** baseline verify; all66 swaps exact; all288 single-entry edits exact feasible; permutation hillclimb/SA from baseline; report full tables/summary/best.
2. **w2:** independent evaluator; all66 swaps/all288 edits; independent permutation hillclimb/SA multiple restarts; report full counts/best/timing.
3. **w3:** theory invariance/order role/D relabeling; permutation landscape/statistics/local search guidance; no overclaim.
4. **w4:** independent all66/all288 neighborhoods + permutation hillclimb/SA; validate best; seek lower/≤0.
5. **w5:** PTC audit baseline D153, best candidates (new record if any) exact rank4/hitting2400/D/Rphi; PASS/FAIL.

## Deliverables

Root `PHASE61_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
