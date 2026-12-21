# lq-p1-w02 — d=5 LNS / plateau search from the M=367 seed (Pod 1, Round 1)

**Agent:** `lq-p1-w02` (Pod 1, lower-bound records)
**Dimension:** d = 5, grid `Z_7^5` (16,807 vertices; closed ball size `3^5 = 243`).
**Input (read-only):** `seeds/d5_M367.txt`, SHA-256 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`.

## Result (short)

- **Best verified M = 367** (the seed only). **No independent set of size >= 368 was found; no new record witness was constructed.**
- `367^(1/5) = 3.2578659667835161 < 3.2588407547461085`, and exactly
  `baseline^5 = 367.54938007497844`; the minimal integer beating the certified
  baseline is **368**. Thus M=367 is **NOT** a certified-baseline improvement
  and must be labelled intermediate/benchmark only.
- No `witness_*.json` is written: there is no candidate above 367 to claim.
  The seed itself was re-verified here by two independent exact methods
  (`outputs/verification_seed_d5_M367.json`, pass = true).
- **Status:** `computer-assisted (exact arithmetic)` for the exhaustive local
  obstructions below; the "no improvement found" statement is a bounded
  negative search, **not** a proof that `alpha(C_7^5) = 367`.

## What was done and captured on disk

### 1. Seed verification and structure (`analyze_seed.py`, `outputs/seed_analysis.json`)

- Direct pairwise cyclic-coordinate check: 0 conflicts among 67,161 pairs; all
  367 points distinct.
- The seed is **maximal**: every grid vertex is covered by at least one selected
  ball (`cnt==0` free vertices = 0).
- Coverage multiplicity (`#selected p with v in p+{-1,0,1}^5`):
  `1:374, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68`.
  Only 374 vertices are uniquely covered: the 367 selected points themselves
  plus 7 private extras.
- Private-neighborhood sizes of selected points: `1` for 360 points, `2` for 7
  points. Exact 1-for-k exchange inside a single point's private neighborhood:
  maximum independent set size = 1 in all 367 cases (histogram `{0:360, 1:7}`
  for MIS−1). **No 1-for-2 exchange exists.**

### 2. Cover-set enumeration (`analyze_covers.py`, `outputs/cover_analysis.json`)

`cover(v) = {selected p : v in N(p)}` has size distribution above; there are
**16,391 distinct cover sets**:
`|R|=1:367, 2:227, 3:1472, 4:3085, 5:3619, 6:3731, 7:2685, 8:933, 9:204, 10:68`.
Some cover sets are shared by several vertices (max group size 4). The largest
freed pools from a single cover set are only 24 non-selected vertices (at
`|R|=10`), so a single-cover-set destroy is a small, exactly solvable patch.

### 3. Exact single-cover-set LNS (`lns_exact_covers.py`, `outputs/lns_exact_covers.json` + `.log`)

For every distinct cover set `R = cover(v)` with `|R| <= 12`, remove `R` and
compute the exact maximum independent set of the freed pool
`F_R = {v : cover(v) subseteq R}` (the only vertices that become addable after
removing `R`; it contains `R` itself). Solver: bitset branch-and-bound
max-clique on the complement, node budget 400,000.

- **16,031 non-trivial destroy moves solved; 0 hit the node budget; 0 improve.**
  For every `R`, `MIS(F_R) - |R| = 0` exactly (`c=1..10` all `{0: n_c}`).
- The remaining 360 of the 16,391 distinct cover sets are singleton `R={p}`
  with `|F_R|=|R|=1` (trivial: only the point itself is freed).
- Consequence: from the seed, **no improving or even alternative move exists
  for any single-cover-set destroy**, of any size up to 10 (the maximum cover
  size), with exact optimal reinsertion. In particular all 1-for-k and
  k-for-(k+1) exchanges of this form are excluded.

### 4. Structured destroy-window statistics (`explore_windows.py`, `outputs/window_exploration.json`, `outputs/explore_windows.log`)

All 16,807 radius-2 cyclic L∞ balls around centers c were measured:
`R_c = {s in S : d_inf(s,c) <= 2}` has `|R|` min/median/mean/max =
**60 / 68 / 68.24 / 76**, and the freed pool `F_R = {v : cover(v) subseteq R}`
has size **365 / 431 / 433.07 / 547**. Other destroy families (ranges):

| family | `|R|` range | `|F_R|` range |
|---|---:|---:|
| radius-2 balls (all 16,807 centers) | 60–76 | 365–547 |
| 4D fibers (`x_k = a`) | 48–56 | 90–165 |
| slabs width 2 / width 3 | 100–107 / 153–163 | 601–777 / 3002–3182 |
| 3D fibers (two fixed coords) | 4–11 | 4–23 |
| 2D fibers (three fixed coords) | 0–4 | 0–8 |

`k`-nearest-selected destroy (100 random centers each) gives mean `|F_R|`:
k=2→2.1, 4→5.0, 8→12.1, 12→19.0, 16→26.4, 20→36.6, 24→46.8, 30→75.5,
40→136.4, 50→211.6, 68→421.6 (full table in `window_exploration.json`).

### 5. Radius-2 window repair probe (`test_windows.py`, `outputs/test_windows_sample.json`)

For 20 sampled radius-2 windows (seed RNG 2024), the freed pool was rebuilt and
repaired from scratch with bitset greedy heuristics:

- randomized-order greedy (300 restarts): best size 46–55, always **below**
  `|R|` (60–72);
- dynamic minimum-available-degree greedy (30 randomized tie-breaks): equals
  `|R|` in 18/20 windows and falls short in 2/20 (67 vs 69 at center 4433;
  69 vs 70 at center 5333). **Never above `|R|`.**
- No improvement (no M=368 candidate) on any sampled window. (The full 16,807
  windows were not individually repaired; prior campaign notes report 12
  radius-2 CP-SAT windows all optimal at 367 — see "Prior art" below.)

### 6. Plateau / equal-size reconfiguration (`plateau_scan.py`, `outputs/plateau_scan.json` + `.log`)

For every distinct cover set `R` (`|R| <= 10`) all maximum independent sets of
`F_R` of size `|R|` were enumerated exactly. Alternative solutions (other than
`R` itself) by `|R|`:
`1:7, 2:36, 3:153, 4:331, 5:468, 6:431, 7:350, 8:152, 9:54, 10:11` — total
**1,993 equal-size moves** from 1,533 cover sets with alternatives. After
applying each move to the seed, these produce exactly **27 distinct neighboring
367-point independent sets**.

All 27 neighbor states are saved (`outputs/plateau_neighbors.json`) and were
independently re-checked by the two-method verifier
(`outputs/plateau_neighbors_verification.json`): **27/27 pass, min_M=max_M=367,
0 conflicts by both methods**.

This depth-1 plateau scan found no improving move. A depth>=2 BFS over the 27
neighbors (and any tabu/SA plateau walk beyond it) was **not completed** before
the session was interrupted; `state_tools.py` contains the optimized bitmask
state machinery prepared for that continuation but is not used by any captured
run.

## Exactness / verification

`verify_witness.py` is a standalone exact checker (no shared solver code with
the search scripts):

- **Method A (big-integer bitmasks):** encodes each point as its base-7 grid
  index; builds each closed Chebyshev ball `N(p)` as a Python `int` bitmask;
  checks `S_mask & N(p) == {p}` for every selected p.
- **Method B (direct pairwise cyclic-coordinate test):** loops over all
  `M(M-1)/2` pairs and all coordinates, computes
  `min(|a-b|, 7-|a-b|)` and flags a conflict iff every coordinate distance is
  <= 1.
- Also checks distinctness, coordinate integrality/range, `claimed_M`, and the
  exact rational inequality `M > Fraction("3.2588407547461085")**d`.

Run on the seed: `pass=true`, method A conflicts 0, method B conflicting pairs
0, 67,161 pairs checked, `beats_certified_baseline=false`,
`minimal_M_to_beat=368`. Batch mode verified all 27 plateau neighbors (0
conflicts each). `outputs/summary.json` is the consolidated machine-readable
summary generated by `summarize_results.py`.

No floating-point value is used in any record claim; all certifying checks are
integer/exact-fraction.

## Reproduce

All Python invocations use the pinned interpreter and environment:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w02
PY='CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error'

CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --witness ../../../../../seeds/d5_M367.txt --d 5 --out outputs/verification_seed_d5_M367.json
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_covers.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lns_exact_covers.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore_windows.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_windows.py 20
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error plateau_scan.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --batch-json outputs/plateau_neighbors.json --d 5 --out outputs/plateau_neighbors_verification.json
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error summarize_results.py
```

(`d5lib.py` and `state_tools.py` are support modules imported by the scripts;
`d5lib.py` also provides the witness JSON writer, unused here since no improved
witness exists.) Approximate wall times on this machine: analyze 0.3 s, covers
5.3 s, exact cover LNS 25 s, window exploration 64 s, 20-window probe 15 s,
plateau scan 29 s.

## Prior art consulted (diagnostic only)

- `research/08_open_exploration/2026-12-19_f-entropy-dual-and-bragg7-5d/README.md`
  reports 42 exact CP-SAT 5D windows (random freezes 290/300/310 and 12
  radius-2 clusters, allowed 422–509) all optimal at 367, no 368 witness. Our
  radius-2 window sizes (`|F_R|` 365–547) are the analogous geometric patches;
  our single-cover-set enumeration is an exact, larger family of small
  destroy moves.
- The 2026-12-20 tournament audit notes the seed's 1-out/1-in connected plateau
  is a closed 7-state tree with 366/367 strictly frozen. Our independent exact
  plateau enumeration extends this to all single-cover-set equal-size
  replacements: 1,993 moves → 27 distinct 367-states. Depth-1 only; this is a
  reconfiguration local statement, not a global uniqueness claim.
- The seed is the classical Polak–Schrijver `M=367` code formalized in Lean
  (`ShannonC7.SmallPowers.alpha_c7_pow5_ge_367`); read-only and untouched.

## Closed-bucket check

This is a direct **constructive lower-bound** search for an independent set in
`C_7^{⊠5}` (a finite-level explicit witness search). It proposes no upper
bound and revives none of the closed Buckets 1–37, `POD1C`, the
`T4-SHEARER-TC-1118` line, or the single-vertex `P3^{⊠d}` variance floors.
No closed assumption is used.

## Files

Scripts: `analyze_seed.py`, `analyze_covers.py`, `lns_exact_covers.py`,
`explore_windows.py`, `test_windows.py`, `plateau_scan.py`,
`verify_witness.py`, `summarize_results.py`, support modules `d5lib.py`,
`state_tools.py`.

Outputs (`outputs/`): `seed_analysis.json`, `cover_analysis.json`,
`lns_exact_covers.json` + `.log`, `window_exploration.json` +
`explore_windows.log`, `test_windows_sample.json`, `plateau_scan.json` + `.log`,
`plateau_neighbors.json`, `plateau_neighbors_verification.json` + `.log`,
`verification_seed_d5_M367.json` + `.log`, `summary.json` +
`summarize_results.log`.

Key SHA-256 (outputs):
- `summary.json`:
  `7d0431e816cc75c9a47976b6676f10117ba91f2dec6bd54aa1bab27cad235ac8`
- `plateau_neighbors.json`:
  `bfeea2eab94f54f1832754ac25d32d5b426f0bc9a4f41be6975525fb756b797c`
- `lns_exact_covers.json`:
  `a3f74d2877a4964492d6aeb1440d9e6e23b52588315d6cf1864cc6e3c8adb042`
- `plateau_scan.json`:
  `53f021eaaf284941481fd1d4f15b4383b0ffe2f1e45af82abe8bb3e654b62a63`

## Blockers / limitations

- Session was interrupted by a harness restart before a full tabu/simulated-
  annealing plateau walk or depth>=2 BFS; only the exact depth-1 plateau scan
  and sampled window repairs are captured.
- No improvement was found. The evidence rules out all single-cover-set
  destroy moves from the seed, but says nothing about independent sets far from
  the seed, nor about global optimality of 367.
- `checks/verify_lower_and_quantum.py` (Pod 6) was not invoked on a new witness
  because none exists; our independent two-method checker passes the seed and
  all 27 plateau neighbors.
