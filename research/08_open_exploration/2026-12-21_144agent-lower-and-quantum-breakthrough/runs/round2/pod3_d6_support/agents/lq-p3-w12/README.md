# lq-p3-w12 — Round-2 fiber / coordinate-projection release around d6 M=1120

Agent `lq-p3-w12`; Pod 3 Round-2 (`pod3_d6_support`), task-31 / R2-1 + R2-4.
Write scope: only this directory. No git, no installs, pinned Python only.

## Outcome

**Best exact M = 1120 (unchanged base witness). No exact positive gain was found,
and no witness with M > 1120 was produced.** The base Round-2 witness
`common/base/witness_d6_M1120.json` (d=6, M=1120, sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`) was
re-verified locally by two exact methods (`00_profile.py`, `profile.json`) and
by the shared campaign verifier (`shared_verifier_base_M1120.log`, status
`verified`, ok=true, both methods present).

## Work performed (all scripts and exact logs on disk)

1. **Seed profiling** (`00_profile.py`, `profile.json`, `00_profile.log`):
   - 1120 distinct integer points, zero-conflict by box-count and direct
     pairwise cyclic Chebyshev; 0 zero-blocker outside vertices (base is
     maximal under pure addition); blocker-count histogram outside seed
     `{2:1513,3:4625,4:10158,5:15156,6:19122,7:19910,8:16855,...}`.
   - Encoded `Z7^6` vertices (117,649) and blocker bitsets over the 1120 seed
     points in ~2 s.
2. **Exhaustive coordinate-fiber releases, k=2,3,4 free coordinates**
   (`01_fiber_exact.py`, `fiber_exact_2_4.json`, `01_fiber_exact.log`):
   - Every coordinate k-fiber containing seed points was released with the rest
     frozen; the exact MIS on the allowed vertices inside the fiber was solved
     by bitset branch-and-bound with coloring bounds.
   - Fibers with seed: k=2: 13,204; k=3: 6,402; k=4: 731. Solved with outside
     candidates: 2,520 / 3,960 / 721. Max exact gain **0** for all k.
3. **Full-candidate exact LNS around every single coordinate k-fiber**
   (`02_lns_fibers.py`, log `02_lns_fibers.log`):
   - For each k-fiber removed set `R`, candidate pool
     `{v in Z7^6 : B(v) subseteq R}` (removed seed points plus all outside
     vertices whose blockers lie entirely in `R`), exact bitset MIS.
   - All k=2 (13,204 fibers), k=3 (6,402), k=4 (731) subproblems solved
     exactly: max gain **0**, zero positive gains.
   - k=5 single-coordinate floor release pools are much larger (up to 2004
     vertices); exact solve was aborted for Round-2 time. Not claimed solved.
4. **k=5 floor-fiber pool census and greedy probe** (`03_k5_pools.py`,
   `05_k5_greedy.py`, `k5_pools.json`, `k5_greedy.json`, logs):
   - 42 single-coordinate floor fibers; removed seed counts 84..213; candidate
     pool sizes 383..2004.
   - Randomized greedy MIS probe (5 trials, **not exact**): maximum gain **0**
     (no positive greedy gain; some equal), so no immediate improvement, but
     these pools remain unresolved exact subproblems.
5. **Random fiber-block LNS (2–4 coordinate fibers per release)**
   (`04_block_lns.py`, `block_lns.json`, `04_block_lns.log`):
   - 1,430 random release blocks: unions of 2/3/4 coordinate fibers, both within
     the same free-coordinate projection partition and mixed across k=2,3,4.
   - Exact MIS for pools <=320 with a 1-second exact-solver alarm; 1,247
     subproblems solved exactly, 183 skipped/timeout (counted), max exact gain
     **0**, zero positive exact gains; solved pool max 281, removed r max 103.
   - No witness update was possible because no solved subproblem has gain >0.
6. **Shared verifier** (`shared_verifier_base_M1120.log`):
   - `checks/verify_lower_and_quantum.py --witness .../witness_d6_M1120.json`
     exits 0; witness verified (`ok: true`, summary accepted 1, failed 0).

## Honest limitations / blocker ledger

- No global optimality claim for the full `Z7^6` problem; only exact subproblem
  statements listed in `blocker_ledger.json`.
- k=5 single-coordinate floor releases and 183 skipped/timeout random blocks
  are **not** exact-solved; they are blockers, not kills.
- Any M>1120 would be an intermediate integer record only; certified-baseline
  threshold is M>=1198. No M>1120 was found here.
- R2-4 composition note: sub-baseline factors cannot lift above baseline; no
  baseline-beating factor was produced in this task.

## Files

- `z7d6.py`, `mis_exact.py` — exact encoding/verification and bitset MIS solver.
- `00_profile.py`, `profile.json`, `00_profile.log` — base load + two-method verify + blocker profile.
- `01_fiber_exact.py`, `fiber_exact_2_4.json`, `01_fiber_exact.log` — exhaustive k=2,3,4 fiber releases.
- `02_lns_fibers.py`, `02_lns_fibers.log` — exhaustive single-fiber LNS exchanges (k2–k4 exact; k5 aborted).
- `03_k5_pools.py`, `k5_pools.json` — k=5 pool census.
- `04_block_lns.py`, `block_lns.json`, `04_block_lns.log` — random 2–4 fiber block LNS.
- `05_k5_greedy.py`, `k5_greedy.json`, `05_k5_greedy.log` — greedy probe of k=5 pools (not exact).
- `shared_verifier_base_M1120.log` — shared verifier report on base witness.
- `blocker_ledger.json`, `submission.json`.

## Exact commands

```
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w12
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 00_profile.py > 00_profile.log 2>&1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_fiber_exact.py > 01_fiber_exact.log 2>&1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_lns_fibers.py > 02_lns_fibers.log 2>&1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_k5_pools.py > /dev/null 2>&1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_block_lns.py > 04_block_lns.log 2>&1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_k5_greedy.py > 05_k5_greedy.log 2>&1
```
