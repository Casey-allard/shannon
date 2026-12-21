# lq-p2-w17 — Round 2: MILP / global IP pre-screen for C7^5 (target M=368)

**Status: computer-assisted (exact arithmetic) — no M=368 witness found.**
Hard-stop finalization: only atomic writes after the Round-2 stop message.

## Assignment
R2-2/R2-3 reallocation (tree `tree-cf3b9aaf4be9b9c1`, shared task `task-30`):
MILP cutting-plane / global integer programming for `C7^5`, target `M=368` from
`seeds/d5_M367.txt`. Write scope: this directory only.

## What was completed (exact)

1. **Seed verification** (`scan_1swap.py`, `r2_common.py`):
   `seeds/d5_M367.txt` has 367 distinct points, all in `[0,6]^5`; exact pairwise
   independence True; `tools/pod2_exact.py verify_discrete` with
   `methods=("kdtree","pair","bitset")` returns `ok=True, n=367,
   reason=ok, conflicting_pairs=0, extra_hits=0`. Capture in
   `scan_1swap_result.json` / `captured_outputs.txt`.
2. **Exact 1-swap (private-neighbourhood) scan**:
   For every `s in S`, `P_s = {v not in S : N(v) cap S = {s}}`.
   Result: `|P_s|` min 0, mean 0.02, max 1, sum 7; therefore no non-adjacent
   pair in any `P_s`, so **no 1-vertex replacement yields 368**. Exact.
3. **Exact 2-swap scan** (`swap_scan.py`):
   For every pair `T={s1,s2} subset S`, `C_T = {v : conflict_set_with_S(v)
   subseteq T}` (computed from exact conflict lists; includes T). Replacing T
   by an independent set of size >=3 in `C_T` would give 368. Scanned 2738
   candidate pairs (all pairs having a `cnt=2` private vertex + all pairs
   touching a `cnt=1` seed). `|C_T|` histogram: 2683 pairs of size 3, 55 pairs
   of size 4; exact max independent-set size (`mis_small` branch-and-bound)
   over all scanned pairs: **best alpha(C_T) = 2**. So **no 2-swap improving
   pair exists among the scanned pairs**. Exact.
4. **LP/MILP script prepared, not run before hard stop** (`mip_bounds.py`):
   - Delsarte LP on the 4-class product association scheme of Z7^5:
     56 variables (coordinate-permutation orbit classes of 1024 distance
     patterns), 1024 character-type constraints, `x_{pattern 0}=1`, maximize
     `M=sum mult*pi*x_pi`; would give a rigorous LP upper bound.
   - Clique-cover LP: maximal cliques of C7^5 are products of 5 edges
     (size 32, 7^5=16807 cliques); by translation invariance optimum is
     uniform `y=1/32`, value `16807/32 = 525.21875` (rigorous analytic bound).
   - Edge LP bound `16807/2 = 8403.5`; prior certified vartheta upper bound
     `3.3176672073940954^5 ≈ 401.86` (not computed by us here).
   - Full MILP with clique constraints + symmetry `0 in S`: formulated in code
     but **not executed** (Round-2 hard stop). No HiGHS incumbent/dual bound
     from this agent.
5. **No witness of size 368**: `witness_d5_M368.json` was not produced and
   `scan_1swap_result.json`/`swap_scan_result.json` report no improvement.
   Seed 367 remains the best exact point set in this directory (seed itself,
   not new).

## Captured outputs

`scan_1swap.py`:
```
seed points: 367 unique labels: 367
exact pairwise independence: True None
pod2_exact.verify_discrete: {'ok': True, 'n': 367, 'reason': 'ok',
  'methods': {'kdtree': {'ok': True, 'conflicting_pairs': 0},
              'pair': {'ok': True}, 'bitset': {'ok': True, 'extra_hits': 0}}}
cnt histogram: {1: 374, 2: 231, 3: 1504, 4: 3122, 5: 3681, 6: 3887,
                7: 2787, 8: 948, 9: 205, 10: 68}
P_s sizes: min 0 mean 0.02 max 1
1-swap private-neighbourhood improvements found: 0
```
`swap_scan.py`:
```
cnt1 vertices 7 over 7 seeds; cnt2 pairs 227
pairs to scan: 2738
pair scan done: best_alpha 2 C_T size histogram {3: 2683, 4: 55}
```

## Commands (env: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error)

```bash
$PY -B -W error scan_1swap.py    # verify seed + exact 1-swap scan
$PY -B -W error swap_scan.py     # exact 2-swap scan
# $PY -B -W error mip_bounds.py  # NOT RUN (hard stop); Delsarte LP + bounds
```

## Honest negative / remaining work
- No zero-conflict M=368 set found by this agent. Seed M=367 is exact and
  verified; it is locally optimal against all 1-swaps and the scanned exact
  2-swaps.
- Global MILP / Delsarte LP bounds were not executed due to the hard stop;
  `mip_bounds.py` is ready to run. No claim is made about whether 368 is
  globally feasible. `368` remains plausible in principle (below the
  certified `vartheta^5 ≈ 401.9` ceiling), but our local exact scans give no
  improvement.
- No protected/old paths were touched; only this directory was written.
