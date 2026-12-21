# lq-p2-w10 — Round-2 LNS with exact MILP reoptimization in `Z_7^5` (M=367 -> 368)

**Tree:** `tree-cf3b9aaf4be9b9c1`; **shared task:** `task-30`; **pod:** `pod2_d5_push`;
**workspace:** `runs/round2/pod2_d5_push/agents/lq-p2-w10/` (only path written in Round 2).

## Outcome (honest)

- **No zero-conflict `M >= 368` witness was found.** No candidate witness JSON
  exists and the campaign verifier was not run on a candidate.
- All evaluated LNS windows have **exact MILP optimum `alpha(R union F(R)) = |R|`**,
  i.e. **best exact gain = 0** (no improvement; no negative-gain window seen,
  every tested optimum was certified `status=0` optimal by HiGHS via
  `scipy.optimize.milp`, or was trivially edgeless).
- Exact results obtained before the lead's Round-2 hard stop (transcribed in
  `results/probe_summary.json`):
  1. **Seed analysis** (`seeds/d5_M367.txt` re-verified 0 internal conflict
     edges): 16440 outside vertices; conflicts with seed distribution
     `c=1:7, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68`;
     mean 5.4023; exactly **7 single-conflict vertices** (one per distinct seed
     point: indices 240, 279, 287, 296, 314, 353, 361). Distinct conflict masks
     16031; mask frequency max 4; no mask has frequency > popcount for
     popcount 1..8.
  2. **Deep-void windows** `R=N_I(v)` for the first 10 of the 231 outside
     vertices with `c=2` conflicts: `alpha=2`, **gain 0** on all 10
     (`F` sizes 1-2, `W` sizes 3-4, status 0 optimal; total 0.963 s).
  3. **Random windows**: 5 random subsets of seed vertices for each
     `k in {5,10,20,30,40,60,80,120,200}` (45 windows). All exact MILP optima
     have **gain 0**. `|F|` grows with `k` (e.g. k=60: 10-18; k=120: 109-141;
     k=200: 753-1077) but `alpha(W)=k` every time. Largest window solved:
     k=200, `W` up to 1277 vertices, ~1-4 s MILP, status 0 optimal.
  4. **Single-conflict vertices**: the 7 voids pairwise conflict in pairs
     ({3rd,4th}, {5th,6th}); union window
     `R=[240,279,287,296,314,353,361]`, `|F|=7`, `alpha=7`, **gain 0**
     (optimal, 0.0575 s); every prefix k=1..7 has gain 0.
  5. **Co-conflict graph H on seed vertices** (edge if two seed vertices share
     an outside conflicting vertex): 12546 edges, degree 63-75 (mean 68.37),
     **one connected component** of all 367 vertices. Proximity graph with
     cyclic `L_inf <= 2` is the same (degree 63-75, connected). A 30-seed
     window `F` computation takes ~0.072 s.
- **Not completed before hard stop:** full sweeps over all 231 c=2 / 1504 c=3
  / 3122 c=4 voids, graph balls around the 7 single-conflict vertices and deep
  voids, random-linear-form boxes, connected clusters from H, duplicate-mask
  windows, and alternative-367-optimum plateau exploration. These were designed
  but not launched; no negative global claim about `alpha(C7^5)=367` is made.

## Method

State = seed independent set `I` of size 367 in `Z_7^5`; conflict graph: two
vertices conflict iff all 5 cyclic coordinate differences are in `{0,1,6}`
(equivalently `y-x in {-1,0,1}^5`).

For a destroy window `R subset I` (`|R|=k`):
- `N_I(v)` = seed vertices conflicting with outside vertex `v`.
- Freed set `F(R) = {v in Z_7^5 \ I : N_I(v) subset R}`.
- Solve **exact maximum independent set** on `W=R union F(R)` by binary MILP:
  `max sum x_v`, `x_u+x_v <= 1` for every conflict edge inside `W`,
  `x_v in {0,1}`, using `scipy.optimize.milp` (HiGHS), `mip_rel_gap=0`.
- `gain = alpha(W) - |R|`; if `|I|+gain >= 368` the replacement
  `(I \ R) union J` is a 368-witness (would be verified with
  `tools/pod2_exact.py verify_discrete`, campaign
  `checks/verify_lower_and_quantum.py --witness`, sha256, `check_bound(368,5)`).
  No window had gain >= 1, so no witness was emitted.

## Files

| file | purpose |
|---|---|
| `lns_core.py` | `D5LNS`: seed loading, neighbor table, conflict masks, `freed(R)`, exact MILP MIS on `G[W]`, window cache |
| `run_lns.py` | runnable driver for the three probe batches actually executed (`--probe void_c2|random|seven|all`) |
| `results/probe_summary.json` | full captured structured outputs (seed stats, c=2 window table, random window table, single-conflict table) |
| `submission.json` | final submission record |
| `README.md` | this report |

## Commands (mandated env)

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd .../runs/round2/pod2_d5_push/agents/lq-p2-w10
$PY -B -W error run_lns.py --probe all
```

## Captured output excerpt (from the executed probes)

```
build 5.31s M=367 c_count=[0, 7, 231, 1504, 3122, 3681]
single-conflict vertices total 7 per seed dist Counter({0: 360, 1: 7})
c2 count 231 ; first 10 c=2 windows: all alpha=2 gain=0 status=0 (F in {1,2}, W in {3,4}); total 0.963s
random windows k=5..200, 5 each: all gain=0 status=0/trivial; F sizes:
 k=5 [0,0,0,0,0] ; k=10 [1,1,0,0,0] ; k=20 [3,0,1,1,1] ; k=30 [1,3,0,3,2]
 k=40 [3,5,6,7,4] ; k=60 [18,12,16,18,10] ; k=80 [32,34,30,38,28]
 k=120 [109,141,128,123,129] ; k=200 [923,799,894,753,1077]
seven voids union R=[240,279,287,296,314,353,361]: F=7 alpha=7 gain=0 optimal sec=0.0575
co-conflict graph H: edges=12546 deg min/mean/max=63/68.37/75 components=1
```

No compiled binaries, ELF files, `__pycache__` or `.pyc` were produced (all
Python run with `-B`). No git operations. No writes outside the agent dir.
