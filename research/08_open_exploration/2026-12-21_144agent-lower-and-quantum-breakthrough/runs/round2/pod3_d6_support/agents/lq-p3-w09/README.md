# lq-p3-w09 — Round 2: d=6 recombination / path relinking from M1120/M1119

Campaign `2026-12-21_144agent-lower-and-quantum-breakthrough`; tree
`tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`.
Write scope: only this directory. Pinned Python used for every run:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Result

**Best verified M = 1120 (no improvement over the Round-1 intermediate record).**
M=1120 is copied byte-identically from `common/base/witness_d6_M1120.json`
(sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`),
verified by two exact methods and by the shared verifier
`checks/verify_lower_and_quantum.py` (`passed=1, failed=0`). It is still far below
the certified-baseline threshold M>=1198 and is only an intermediate integer record.

## What was tested (all exact unless labelled search heuristic)

Inputs: M1120 and M1119 from `common/base/`; only other d=6 code >=1100 found in
Pod1 Round-1 is the seed reference M1118
(`runs/round1/pod1_lower_records/agents/lq-p1-w08/logs/seed_reference_d6_M1118.json`).

1. **Exact pair-union recombination** (`recombine.py`, Kőnig bipartite
   max-matching / min-vertex-cover because conflicts in A union B only lie
   between A\B and B\A):
   - M1120 vs M1119: intersection 707, diffs (413,412), matching 412 -> exact MIS **1120**.
   - M1120 vs M1118: intersection 455, diffs (665,663), matching 663 -> exact MIS **1120**.
   - M1119 vs M1118: intersection 590, diffs (529,528), matching 528 -> exact MIS **1119**.
   No pair union admits >1120.
2. **Exact triple-union MIS** (union M1120,M1119,M1118: 1956 vertices, 2205
   conflict edges; HiGHS MILP `mip_rel_gap=0`, status Optimal): optimum **1022**
   (so union of three near-codes is worse than any one of them).
3. **Exact local MILP neighbourhoods around M1120:**
   - S plus all vertices with blocker count `<=1` (1358 vertices, 344 edges): optimum **1120**.
   - S plus all vertices with blocker count `<=2` (2871 vertices, 8674 edges): optimum **1120**.
4. **Exact ball-move scan**: 5000 sampled ball moves from M1120, each removing
   all current blockers of a vertex and solving the exact MIS of the unlocked
   free vertices (free sets size <= ~28): maximum `exact_free_IS - removed` was **0**
   (no improving ball move).
5. **Parallel LNS / plateau search** (`d6_lns.py`, `run_lns_parallel.sh`):
   8 workers x 300 s from M1120/M1119, 490,432 total iterations, with random-k,
   ball, local moves and sideways/loss acceptance; all workers finished at
   best M=1120 (M1119-started workers at 1119). No M>=1121 visited.
6. **Path relinking** (`recombine.py --relink-trials`): greedy walks between
   the three codes over random orders; cannot exceed the exact pairwise union
   MIS upper bounds above (1120/1120/1119), and none was exceeded. (The plateau
   pair-recombination script `plateau_recombine.py` was written but not run
   before wrap-up.)

## Exact verification of the saved best

`verify_best.py` -> `best_verification.json`: both methods true
(i) box/center method `N[x]∩S={x}` for every x in S; (ii) direct cyclic
coordinate/Chebyshev pairwise loop. Shared verifier:
`shared_verifier_M1120.json` (status verified, `accepted_as_certificate:1`).

## Kill / blocker ledger

- Pairwise union recombination: exact maximum = 1120 (all three pairs).
- Triple union: exact maximum = 1022.
- Exact MILP on M1120 plus all blocker<=1 / <=2 vertices: exact optimum 1120.
- Exact ball scan: 5000 moves, no positive excess.
- Eight 300 s LNS workers (490,432 iterations): no improvement.
- No global optimality claim is made; these are exact bounds only for the
  explicitly solved subproblems. No M>=1121 witness was found.

## Files

| file | purpose |
|---|---|
| `witness_d6_M1120_basecopy.json` | best verified witness M=1120 (byte copy of common/base), sha256 `ed86c4fe...` |
| `d6_lns.py`, `run_lns_parallel.sh`, `lns_s101..s108.log` | parallel LNS/plateau search and logs |
| `recombine.py` | exact pair-union MIS, translation/path-relinking routines |
| `plateau_recombine.py` | sampled plateau pair recombination (not run before wrap-up) |
| `verify_best.py`, `best_verification.json` | own two-method exact verification |
| `shared_verifier_M1120.json/.log` | shared verifier report |
| `round2_summary.json` | machine-readable results/kill ledger |
| `submission.json` | campaign submission |

## Commands

```bash
cd runs/round2/pod3_d6_support/agents/lq-p3-w09
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error verify_best.py
$PY -B -W error ../../../../../checks/verify_lower_and_quantum.py \
    --witness witness_d6_M1120_basecopy.json --json-out shared_verifier_M1120.json
```
