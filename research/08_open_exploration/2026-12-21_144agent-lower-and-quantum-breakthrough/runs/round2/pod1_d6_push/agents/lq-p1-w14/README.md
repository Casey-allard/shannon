# lq-p1-w14 — Round 2, d=6 exact fiber/base-cell release-and-repack (M=1120)

**Agent:** `lq-p1-w14` (direct worker, Pod 1 Round 2 d=6 push, task-29)
**Tree reference:** tree-cf3b9aaf4be9b9c1
**Starting witness:** `runs/round2/pod1_d6_push/START_d6_M1120.json`
(M=1120, d=6, witness_id `lq-p1-w09-d6-M1120-lns-v1`; file SHA-256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`;
canonical coordinate SHA-256
`ed49ec1b25d34769e2cbcb8266e514ab566c4a8b492f66ef63672a8a3ca50ac4`).

## Result in one line

**No d=6 augmentation was found: best verified M = 1120 (the START witness,
unchanged).** It is an intermediate d=6 record and does **NOT** beat the
certified baseline `3.2588407547461085` (minimum M to beat it at d=6 is
**1198**). No `witness_d6_M*.json` was created because no verified M>1120 set
was obtained.

Every exact local-release screen below returned **zero gains** on the M=1120
seed:
single 1D lines (all 6 axes), single 2D fibers (all 15 coordinate pairs,
36,015 base cells), 2-cell joint occupied+occupied releases (185,099
interacting pairs, 423 solved jointly), and 2-cell joint free+occupied
releases (686,122 pairs, 1,941 solved jointly).

## Exact verification of the START witness

`d6_profile.py` and the shared Pod-6 verifier both pass on M=1120:

* method (i) exact split-bitset big-integer bitmask (`common6.verify_bitmask`): ok
* method (ii) vectorised exact cyclic-distance test, int64 only (`common6.verify_numpy_cyclic`): ok
* method (iii) direct all-pairs pure-Python cyclic conflict test (`common6.verify_direct_all_pairs`): ok
* distinct; claimed_M=1120 matches len(points)
* shared verifier `checks/verify_lower_and_quantum.py --witness START_d6_M1120.json`: `ok: true`, accepted
  (`outputs/start_shared_verifier.json`)

Exact baseline check: `Fraction(1120) > Fraction("3.2588407547461085")**6` is
False (min integer threshold 1198).

## Seed profile (`outputs/profile_output.json`)

**Free-vertex conflict counts** (count of seed points in closed conflict
neighbourhood; 116,529 free vertices out of 7^6=117,649): min = **1**,
mean = 6.997, max = 19; **0** free vertices have 0 conflicts (seed is
maximal, cannot be extended by one point); 238 free vertices have exactly 1
conflict, 1,513 have 2, 4,625 have 3, 10,158 have 4, 15,156 have 5, 19,122
have 6, 19,910 have 7, 16,855 have 8, 12,353 have 9, 7,992 have 10, 4,506
have 11, 2,301 have 12, 1,052 have 13, 461 have 14, 186 have 15, 58 have 16,
32 have 17, 9 have 18, 2 have 19. Occupied vertices all have count 1.

**1D lines** (fix 5 coords, vary one coordinate; occupancy only 1 or 2, never
3):
axis 0: 772 occupied lines (424 singles / 348 doubles); axis 1: 1115
(1110/5); axis 2: 1097 (1074/23); axis 3: 1098 (1076/22); axis 4: 1109
(1098/11); axis 5: 1116 (1112/4).

**2D fibers** = vary coordinate pair (a,b) over C7^2, fix the other 4
coordinates (base cell, 7^4=2401 cells). Occupancy histograms `k:count` for
all 15 pairs (values for k=0..10; unlisted are 0):

| pair | occupied cells | occupancy histogram |
|---|---:|---|
| 01 | 733 | 1:371, 2:338, 3:23, 4:1 |
| 02 | 751 | 1:397, 2:345, 3:3, 4:6 |
| 03 | 670 | 1:313, 2:271, 3:79, 4:7 |
| 04 | **412** | 1:49, 2:47, 3:294, 4:16, 5:5, 6:1 |
| 05 | 745 | 1:379, 2:358, 3:7, 4:1 |
| 12 | 934 | 1:757, 2:169, 3:7, 4:1 |
| 13 | 1038 | 1:959, 2:76, 3:3 |
| 14 | 1061 | 1:1002, 2:59 |
| 15 | 917 | 1:719, 2:193, 3:5 |
| 23 | 884 | 1:671, 2:191, 3:21, 4:1 |
| 24 | 1055 | 1:991, 2:63, 3:1 |
| 25 | 1021 | 1:927, 2:89, 3:5 |
| 34 | 1006 | 1:894, 2:110, 3:2 |
| 35 | 1019 | 1:919, 2:99, 3:1 |
| 45 | 958 | 1:796, 2:162 |

Pair **04** is the sparsest 2D-fiber/base-cell quotient (412 of 2401 cells
occupied, max occupancy 6); pair 14 is the densest (1061 occupied).

**2D-indexed 4D slices** (fix a coordinate pair, slice over Z7^4): all 49
slices nonzero for every pair except pair 04 (45 nonzero); slice max sizes
(top): 01:39, 02:35, 03:37, 04:50, 05:40, 12:27, 13:27, 14:25, 15:28, 23:31,
24:25, 25:27, 34:26, 35:30, 45:25. Full sorted sizes in `profile_output.json`.

## Exact release screens (all ZERO gains)

### A. Single-line release — exact, all 6 axes (`outputs/profile_output.json`)

For every occupied 1D line (7-vertex C7 fiber), exact maximum independent set
among vertices compatible with the fixed boundary (enumerating the 29
independent subsets of C7) equals current occupancy. **0 improvable lines in
all 6 axes** (`single_line_total_improvable = 0`). Lines checked per axis:
772, 1115, 1097, 1098, 1109, 1116.

### B. Single 2D-fiber (base-cell) release — exact, all 15 coordinate pairs (`outputs/release_single_output.json`)

For each pair (a,b) and each of the 2401 base cells: hold all points outside
the cell fixed, compute candidate fiber vertices compatible with the boundary
(each base cell has 3^4=81 closed base neighbours), solve the induced MIS in
C7^2 exactly by bitset branch-and-bound, compare to current occupancy.
Result: **delta_hist = {0: 2401} for every pair**, `total_gain_cells_all_pairs
= 0`, `total_gain_all_pairs = 0` (36,015 cell releases, 7.11 s). All free base
cells have zero candidates; only occupied cells have nonempty candidate sets
(their exact MIS still equals current occupancy). Runtime ~7 s.

### C. 2-cell joint release, occupied + occupied — exact, all 15 pairs (`outputs/multicell_output.json`)

For every unordered pair of occupied base cells {i,j} adjacent in the base
graph C7^4 (j in the 81-cell closed base neighbourhood of i):
* recompute candidates A_i, A_j when both cells are released;
* cheap exact upper bound: exact single-cell MIS(A_i) + MIS(A_j); skip unless
  this exceeds current k_i + k_j;
* otherwise solve the joint 2-cell maximum independent set exactly by 98-bit
  bitset branch-and-bound (within-cell C7^2 adjacency, cross-cell closed fiber
  conflict).

Result: **185,099 adjacent occupied pairs** examined across the 15
decompositions; **423** passed the exact upper-bound filter and were solved
jointly; **0 gains** (`gain_count=0` everywhere, 54.13 s). Per pair
(adjpairs / passUB / gains): 01 7608/6/0; 02 8771/4/0; 03 6296/4/0;
04 2193/10/0; 05 7802/3/0; 12 13390/64/0; 13 16665/30/0; 14 17994/25/0;
15 12818/51/0; 23 11886/57/0; 24 17420/16/0; 25 15901/25/0; 34 15928/45/0;
35 16043/27/0; 45 14384/56/0.

### D. 2-cell joint release, free + occupied — exact, all 15 pairs (`outputs/multicell_freeocc_output.json`)

Releasing a free cell j adjacent to an occupied cell i can make fiber points
of j compatible that were forbidden only by i, so this is a genuine multi-cell
augmentation channel. (Free+free pairs cannot help: a free cell has zero
single-cell candidates and `rem[free]=0`, so both candidate sets stay empty.)

For every adjacent free-occupied pair (686,122 pairs): compute candidates of
both cells; if the free cell has nonzero candidate MIS, solve the joint 2-cell
MIS exactly as above. Result: **1,941 pairs** had nonzero candidate MIS in the
free cell and were solved jointly; **0 gains** (23.6 s). Per pair
(freeocc pairs / nonzero-solved / gains): 01 43424/3/0; 02 42538/6/0;
03 41008/5/0; 04 28574/5/0; 05 43996/3/0; 12 47940/164/0; 13 49710/204/0;
14 48892/213/0; 15 47724/178/0; 23 46948/169/0; 24 49560/223/0;
25 49878/205/0; 34 48624/190/0; 35 49434/201/0; 45 47872/172/0.

### E. MIS oracle self-test (`outputs/mis_selftest_output.json`)

* Full single fiber exact MIS = 10 = alpha(C7^2), witness independent.
* 80 random small single-fiber masks match exhaustive subset enumeration.
* 80 random small combined 2-cell masks (<=12 active vertices) match exhaustive
  subset enumeration and chosen sets are independent.
* 12 medium random combined masks match HiGHS MILP via `scipy.optimize.milp`.

All self-tests pass (1.0 s).

## Honest scope / blockers (what was NOT run)

Per the Round-2 wrap-up instruction, no new searches were launched after the
pair sweeps. **Not attempted / open:**
* 3-cell or larger joint releases (triples, 4-cell free sets, larger base
  clusters) and mixed-axis releases — only single-cell/line and all adjacent
  2-cell pairs (occupied+occupied and free+occupied) were solved exactly.
* Heuristic plateau/LNS/tabu local search from M=1120 was not run in this
  round.
* No witness larger than M=1120 was found anywhere in these exact screens.
* The exact single-cell search is fast (~7 s for all 15 pairs); the pair
  sweeps took 54 s + 24 s respectively, so larger joint clusters would require
  a separate MILP/B&B budget (not a theoretical blocker, just not completed).

## Reproduction (pinned Python, from this directory)

```
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
```

* `d6_profile.py` → `outputs/profile_output.json` (~1.2 s)
* `d6_release_single.py` → `outputs/release_single_output.json` (~7 s)
* `d6_multicell.py` → `outputs/multicell_output.json` (~54 s)
* `d6_multicell_freeocc.py` → `outputs/multicell_freeocc_output.json` (~24 s)
* `d6_selftest_mis.py` → `outputs/mis_selftest_output.json` (~1 s)
* shared verifier: `../../../../../checks/verify_lower_and_quantum.py --witness ../../START_d6_M1120.json --json-out outputs/start_shared_verifier.json`

All Python invocations used `-B -W error` (no `__pycache__`, no `.pyc`), with
`TMPDIR` inside this directory's `tmp/` (removed after runs).

## Files in this directory

Scripts: `common6.py` (verification, SHA-256, witness writer), `d6_fiber.py`
(generic coordinate-pair base/fiber split + exact C7^2 fiber MIS + candidate
sets), `d6_profile.py` (seed profiling + single-line release),
`d6_release_single.py` (single base-cell release, all 15 pairs),
`d6_multicell.py` (occupied+occupied 2-cell joint exact release),
`d6_multicell_freeocc.py` (free+occupied 2-cell joint exact release),
`d6_selftest_mis.py` (MIS oracle self-tests).

Outputs (`outputs/`): `profile_output.json`, `release_single_output.json`,
`multicell_output.json`, `multicell_freeocc_output.json`,
`mis_selftest_output.json`, `start_shared_verifier.json`, and stdout/stderr
logs for each.

No `witness_d6_M*.json` file is present: no M>1120 witness was found or
claimed. Best verified d=6 M remains **1120** (START witness, SHA-256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`),
intermediate only; **M>=1198** is needed to beat the certified baseline
`3.2588407547461085`.

## Closed-bucket check

Constructive lower-bound search only: explicit zero-conflict integer sets in
Z7^6 plus exact local re-optimization of the M=1120 seed. No upper-bound
certificate or spectral point is proposed, so no closed upper-bound bucket
(1–37) or other closed line (POD1C, T4-SHEARER-TC-1118, single-vertex P3^⊠d
variance floors) is revived.
