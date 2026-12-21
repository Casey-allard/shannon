# lq-p2-w19 — Round-2 multi-direction LNS / coordinate-band MILP on d=5 (target M>=368)

**Status:** partial / stopped at Round-2 hard sync. **No gain > 0 found; no
M>=368 witness produced.** All work is under
`runs/round2/pod2_d5_push/agents/lq-p2-w19/`. Round-1 dirs untouched.

## Method

LNS around the read-only seed `seeds/d5_M367.txt` (367 points, exact pairwise
conflict count 0). For a window `W` of vertices: fix `S \ W`; let `C` be the
vertices of `W` not conflicting with any fixed seed point; solve the exact
maximum independent set (MIS) of the induced conflict graph on `C` with HiGHS
(`scipy.optimize.milp`, binary variables, pairwise/clique constraints). New
size = `|S\W| + MIS(C)`; gain = `MIS(C) - |S cap W|`.

- `scripts/bitmask_scan.py`: exact integer bitset adjacency on Z_7^5
  (16,807 Python-int bitmasks, 242-neighbour cube offsets), window masks for
  coordinate bands width 1/2/3, intersections `band(c1) & band(c2)`, unions
  `band(c1) | band(c2)`; exact candidate counts.
- `scripts/milp_solve.py`: HiGHS MIS formulation (pairwise edge constraints;
  optional clique constraints for all consecutive 2^5 cubes).
- `scripts/solve_one.py`: single-window reproduction CLI.

## Captured exact window statistics (`results/window_stats.json`)

All 16,807 vertices; seed 367 conflict-free. Candidate counts `|C|` after
fixing seed outside window:

| window | n | `|S cap W|` | `|C|` range (mean) |
|---|---:|---:|---|
| single band w=1 | 35 | 48..56 | 90..165 |
| single band w=2 | 70 | 100..107 | 601..776 (681.1) |
| single band w=3 | 70 | 153..163 | 3002..3177 (3082.1) |
| inter (1,1) | 490 | 4..11 | 4..22 |
| inter (2,2) | 490 | 25..31 | 38..90 (61.6) |
| inter (2,3) | 490 | 40..48 | 113..258 (158.4) |
| inter (3,2) | 490 | 40..48 | 114..247 (159.5) |
| inter (3,3) | 490 | 62..72 | 535..697 (599.2) |
| union (1,1) | 490 | 91..104 | 268..455 (349.4) |
| union (1,2) | 490 | 136..148 | 922..1268 (1084.7) |
| union (2,2) | 490 | 174..184 | 1754..2243 (1998.5) |
| union (2,3) | 490 | 211..224 | 4083..4579 (4302.7) |
| union (3,3) | 490 | 243..255 | 6040..6553 (6262.9) |

## Captured MILP attempts (`results/milp_attempts.json`)

1. **band coord0={0,1}, width 2:** `|C|=687`, `|S cap W|=106`, 11,584 edges;
   HiGHS status 0 (Optimal), MIS=106, gap 0, 1 node, **1.02 s**, chosen set
   independent (0 conflicts), **gain 0**. This is the only window proven optimal
   before the hard stop.
2. **band coord0={0,1,2}, width 3, edge formulation:** `|C|=3090`,
   `|S cap W|=160`, 158,693 edges; HiGHS status 1 (time limit) after 125 s
   (time_limit=30 not honoured during presolve/root), no incumbent; unfinished.
3. **band coord0 width 3, clique-only formulation** (all 7,230 consecutive
   2^5-cube clique rows, no separate edge rows): status 1 at 20.15 s, root
   objective 76, gap 2.84, 0 nodes -> time-limited, unfinished.

## Honest conclusion

- No zero-conflict M>=368 witness was found; nothing to submit to
  `checks/verify_lower_and_quantum.py --witness`.
- Width-2 single bands and all intersections are cheap per-window MILPs
  (candidate sets 38..776) and were sized exhaustively, but only one MILP was
  completed before the hard stop. Width-3 bands (`|C|~3000`) and two-coordinate
  unions (`|C|` up to 6,553) are hard for the pairwise-edge LP relaxation;
  they need a stronger formulation/cut family or warm-started branch-and-bound.
- No claim of local optimality beyond the single width-2 window; no torus /
  lattice work (closed). No protected or old-campaign paths written.

## Repro commands

```
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/bitmask_scan.py          # rebuilds results/masks.pkl (~14 s, 35 MB; removed at sync)
$PY -B -W error scripts/solve_one.py band 0 0 2 20
$PY -B -W error scripts/solve_one.py band 0 0 3 20 cliques
```
