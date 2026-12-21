# lq-p2-w07 — Round-2 direct discrete Z7^5 push (M=367 -> M>=368)

**Pod:** pod2_torus_highd (Round-2 reallocation) · **Agent:** lq-p2-w07
**Tree:** tree-cf3b9aaf4be9b9c1 · **Task:** shared task-30
**Status:** `numerical` (heuristic search; no M>=368 witness found; hard stop received)

## Result

Starting from the verified 367-point independent set `seeds/d5_M367.txt`
(re-verified here: pairwise and kdtree exact checks pass, 0 conflicts), the
prototype plateau / 1-swap walk ran **20,000 moves in 32.05 s (~624 moves/s)**
on single core and found **no augmenting replacement to size 368**.
Best independent set remains the seeded **M=367**; no new record.
No WITNESS_FORMAT witness was emitted (none exists with M>=368).

Weighted exact-arithmetic diagnostics on the seed (fresh adjacency rebuild):
- Conflict edges in seed: **0**.
- Unselected vertices by number of selected neighbors:
  `{1: 7, 2: 231, 3: 1504, 4: 3122, 5: 3681, 6: 3887, 7: 2787, 8: 948, 9: 205, 10: 68}`.
  All 16,440 unselected vertices have conf >= 1 (seed is maximal); 7 vertices
  have conf=1 and each is owned by a distinct selected vertex (C_u sizes all 1).
- r=1 augmentation from the seed: none (all 7 C_u are singletons).
- r=2 augmentation from the seed: checked 248 candidate pairs
  (conf-2 neighbour pairs + pairs of conf-1 owners) in 0.007 s; **none** gives
  an independent triple in the freed set (no 368-set by removing 2 and adding 3).
- Plateau random walk: across 20,000 states, C_u group sizes observed were
  almost always 1 (occasionally 2, at most 3); the size-3 group still contained
  no non-adjacent pair, so no r=1 augment occurred. No witness found.

## Scripts

- `proto_plateau.py` — executed prototype: incremental conflict update
  (`occ`, `conf`, `sumsel`), plateau move removes u and inserts w in
  C_u = {w unselected : conf[w]=1, unique selected neighbour u}; checks every
  state for non-adjacent pair inside C_u (r=1 augmentation -> 368).
- `check_aug.py` — executed seed check for r=1 and r=2 augmentations
  (conf-2 selected-neighbour pairs recovered by sums/sumsq or adjacency gather).
- `plateau_search.py` — full parallel iterated tabu/plateau solver written for
  the assignment (1-1 plateau moves, 2-2 moves, tabu tenure, aspiration-ish
  random tie, r=1/r=2 augmentation detection, immediate exact verification and
  witness write on success). **Not executed**: ROUND-2 HARD STOP arrived before
  launch; kept as source only.

## Commands used

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod2_d5_push/agents/lq-p2-w07
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error proto_plateau.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error check_aug.py
```

## Captured outputs

- `proto_plateau_output.txt` — 20,000-move walk log (max group size 3,
  `found False`, 32.05 s).
- `check_aug_output.txt` — seed r=1/r=2 augmentation check log.
- `submission.json` — machine-readable final status.

## Honest limitations

- This is a heuristic plateau walk on independent 367-sets, **not** an
  optimality proof; failure to find 368 in 20,000 moves does not prove
  `alpha(C7^5)=367`.
- No verified `M>=368` witness, so `tools/pod2_exact.py verify_discrete` was
  run only on the 367 seed (pass) and the campaign-root verifier
  `checks/verify_lower_and_quantum.py --witness` was not invoked on any new
  candidate (there is none).  `witness: null`.
- `seed_idx.npy` temporary binary was removed; directory contains source,
  JSON and text logs only; no `__pycache__`/`.pyc`/binaries; no writes outside
  this directory; no git operations.
