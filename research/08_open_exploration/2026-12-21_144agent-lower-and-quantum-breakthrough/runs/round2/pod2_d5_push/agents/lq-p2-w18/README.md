# lq-p2-w18 — Round 2: defect / conflict-vertex analysis around d=5 M=367 seed

Task-30, tree=tree-cf3b9aaf4be9b9c1, pod=pod2_d5_push. Target M=368 in Z7^5.
**Outcome: NO witness >=368 found. Best exact set remains the 367 seed (verified 0-conflict);
all exact exchange enumerations k=1..4 have zero gain; LNS test returned only 367.**

## Exact conflict histogram (reproduced)
Seed `seeds/d5_M367.txt` (367 points, sha256 in defects.json): verified by
tools/pod2_exact.py verify_discrete with kdtree + pair + bitset all pass (0 conflicts).
Blocker counts (closed cube B={-1,0,1}^5, 243 offsets incl 0) over the 16,440 outside vertices:
{1: 7, 2: 231, 3: 1504, 4: 3122, 5: 3681, 6: 3887, 7: 2787, 8: 948, 9: 205, 10: 68}
sum = 16440. Matches Round-1 statement exactly.

## 7 single-conflict defects
They have 7 DISTINCT seed blockers (seed indices 361,296,314,353,279,240,287):
(v_enc, coords) -> blocker idx, blocker coords:
- 1126 [6,6,1,3,0] -> 361 [6,6,1,2,0]
- 1160 [5,4,2,3,0] -> 296 [5,4,2,2,6]
- 7348 [5,6,2,0,3] -> 314 [5,6,3,6,3]
- 9694 [6,5,1,0,4] -> 353 [6,5,0,1,4]
- 11387 [5,2,1,5,4] -> 279 [5,2,0,5,4]
- 11442 [4,3,2,5,4] -> 240 [4,3,3,4,4]
- 12031 [5,3,0,0,5] -> 287 [5,3,1,0,5]
Full list with differences in `defects.json`.

## Ejection-chain / k-removal-(k+1)-insertion exhaustive enumeration
Formulation: choose R subset of seed, |R|=k; candidates = outside vertices whose complete seed
blocker set is contained in R; need k+1 pairwise non-conflicting candidates (then S\R + A has
size 368). Enumerated exhaustively via union-closure of blocker sets of vertices with <=k
conflicts, then exact compatibility bitmask search.

| k | R sets enumerated | max candidates | independent k+1 set found |
|---|---:|---:|---|
| 1 | 7 | 1 | no |
| 2 | 255 | 2 | no |
| 3 | 3,677 | 5 | no |
| 4 | 47,347 | 8 | no |

=> No 1-, 2-, 3- or 4-removal augmentation exists around the seed (exact, exhaustive over
all R; k=1: every defect is unique to its blocker; k=2 support max 2 < 3; k=3 max support 5
but no independent 4-set; k=4 max support 8 but no independent 5-set). k=5+ not completed
before hard stop.
Best k=4 window (support 8): R=[165,267,268,313], candidates coords
[[4,6,3,2,4],[4,0,3,2,4],[5,6,3,2,4],[5,0,3,2,4],[5,6,3,1,4],[5,0,3,1,4],[4,0,4,2,4],[5,0,4,2,4]]
(they conflict among themselves so alpha<5).

## LNS / tabu local search (bounded test)
`lns_core.py`: precomputed NBR table (16807 x 243), exact bincount conflict counts, ruin-and-
recreate greedy fill (impact-min tie-break), plateau acceptance from best. 2000 iterations
(seed 1, rmax 24) at ~500-700 it/s: best size remained 367 in all 2000 iterations
(histogram {367: 2000}); no >367 state visited. MILP subwindow search was not run before
the hard stop; deeper k>=5 ejection chains also unfinished.

## Commands (CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP/OPENBLAS/MKL_NUM_THREADS=1,
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error)
- `conf_core.py` -> seed verify all 3 methods ok; exact histogram and 7 defects.
- `ejection_small_k.py` -> ejection_small_k.json / _out.txt (k=1,2,3 exhaustive).
- `ejection_k4.py` -> ejection_k4.json / _out.txt (k=4 exhaustive).
- `lns_core.py 2000 1 24 impact` -> lns_test_out.txt (best 367).
- tools/pod2_exact.py verify_discrete on seed: `{"ok": true, ... "methods_passed":
  ["kdtree","pair","bitset"]}`.

## Files
conf_core.py, ejection_small_k.py, ejection_small_k.json, ejection_small_k_out.txt,
ejection_k4.py, ejection_k4.json, ejection_k4_out.txt, lns_core.py, lns_test_out.txt,
defects.json, README.md, submission.json. No witness >=368 exists to certify.
