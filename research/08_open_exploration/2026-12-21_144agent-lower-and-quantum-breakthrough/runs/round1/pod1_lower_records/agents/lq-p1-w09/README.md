# lq-p1-w09 — d=6 multi-slice / band-structured search (Pod 1, Round 1)

Owner: `lq-p1-w09` (direct worker, Pod 1 `pod1_lower_records`). All writes are
inside this directory only. No git operations, no subagents, no package
installations; all Python run with the pinned interpreter and environment lock.

## Headline result

**New verified intermediate d=6 integer record: M = 1120 points in Z_7^6 with
0 pairwise conflicts (starting seed M = 1118, gain +2).**

- **NOT a certified lower-bound improvement.** `1120^(1/6) =
  3.222574778605177...` is strictly below the certified baseline
  `3.2588407547461085`. The least d=6 integer to beat the certified baseline
  is **M >= 1198** (`3.2589382857...`). M=1120 is an *intermediate integer
  record only*.
- Also found and verified: **M = 1119** in two independent LNS runs
  (`output/lns_s12_M1119.txt`, `output/lns_s13_M1119.txt`).
- Witness: `witness_d6_M1120.json` (`witness_id =
  lq-p1-w09-d6-M1120-lns-v1`, `kind = discrete_z7`, `d = 6`,
  `claimed_M = 1120`, explicit integer coordinates only).
- Raw coordinate file: `output/lns_s13_M1120.txt`
  SHA-256 `ce13803f287b203ff84a5f2087d5d12d730d5fbab5424605596ff329bdcf22c4`
  (matches the raw-file hash reported by the pod lead).
- Witness JSON file SHA-256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`
  (stored in `witness_d6_M1120.json.sha256`).
- Canonical points SHA-256
  `19df6ed70adddaea52c4ec6375d16634f441a573ed0b442565efdc17519274a5`
  (`d=6;M=1120;` + little-endian int64 coordinate blob; also recorded in the
  witness JSON).
- Verification (three integer-only methods, captured in
  `output/verify_records.txt` / `.json`):
  1. exact big-integer bitmask closed-neighbourhood test: 0 conflicts, M=1120;
  2. direct cyclic-coordinate / Chebyshev pair test: 0 conflicts, M=1120;
  3. independent numpy integer pairwise cyclic-L_inf test: 0 conflicts over
     all 626,640 pairs, minimum pairwise cyclic L_inf distance = 2.
  All three pass again when re-reading the embedded JSON coordinates
  (`verify_witness_files.py`, output `output/verify_witness_json.txt`).
- **Shared Pod-6 verifier pass**: invoking the shared
  `checks/verify_lower_and_quantum.py` on both canonical witness JSONs returns
  `"ok": true` with `"accepted": true` for each (11 checks per witness:
  schema, uniqueness, bigint bitmask, direct cyclic, method agreement, exact
  baseline comparison). Captured in `output/verify_shared_pod6.txt` and
  `output/verify_shared_pod6.json`.
- M=1119 witness: `witness_d6_M1119.json` (`lq-p1-w09-d6-M1119-lns-v1`), raw
  `output/lns_s12_M1119.txt` SHA-256
  `fcfc9303b594db9a2d580586ad1d1a04a9169c1f4e303345997d16f67a332912`,
  JSON SHA-256
  `53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e`,
  canonical points SHA-256
  `6daee8c658c67e20e037c90b8615d16c4c6b0ae53c315163a801a58354e543b7`.

Relationship to the seed: the M=1120 set keeps 455 of the 1118 seed points,
adds 665 new points and removes 663 (union with seed = 1783). M=1119 (s12)
keeps 590 seed points; M=1119 (s13) keeps 698.

## What was done

### 1. Seed verification and structural analysis (`analyze_seed.py`, `probe_seed.py`, `probe_seed2.py`)

- Seeds d4 M=108, d5 M=367, d6 M=1118 independently re-verified with two exact
  methods (`output/analyze_seed.txt`, `output/analyze_seed.json`).
- The d=6 seed has a strongly "chiral" coordinate 0: 1D layer counts
  `[202,149,198,141,134,199,95]`, while coordinates 1..5 have near-uniform
  layers (~150-166). 2D slice sizes over base axes (0,4) range 0..49
  (std 14.9); over axes (1,3) they are nearly uniform 20..26 (std 1.27).
- Translation stabilizer is trivial (FFT autocorrelation max excluding 0 is
  389 < 1118). Projection onto coordinates (1,2,3,5) has 420 distinct base
  tuples with fiber sizes 1..5 in coordinates (0,4) (mostly 3: 295 tuples).

### 2. Exact multi-slice CP/MILP lower-bound obstructions (SciPy/HiGHS, no OR-Tools)

All MILPs use `scipy.optimize.milp` (HiGHS) on explicit conflict graphs of
candidate vertices not blocked by frozen seed points.

- **Single 2D-slice release** (`single_slice_release.py`): represent Z_7^6 as
  49 slices I_{a,b} subset Z_7^4 over each of the 15 base-axis pairs; freeze
  the other 35 slices and re-optimize one slice exactly. **735/735 cells
  solved to optimality with optimum equal to the current seed slice size**
  (`output/single_slice_release.json`, `output/single_slice_release_full.txt`;
  all MIP status 0, max time 0.32 s). No improvement.
  *Implementation note:* an earlier version of this script mapped candidate
  coordinates wrongly for fixed base axes; it was found, fixed (drop the two
  fixed-axis columns of `np.argwhere`) and the full run was repeated. Only the
  corrected results are in the JSON/output above. The other experiments below
  were checked for the same issue: `band_milp.py` builds labelled candidates
  explicitly, `layer_release_milp.py` was patched to drop its fixed column
  (constant column did not alter conflicts; coord 0 re-run reproduces the same
  exact values), `ball_exact.py`/`lns.py` use full 6D coordinates directly.
- **Single 5D-layer release** (`layer_release_milp.py`): freeze the seed
  outside one coordinate layer `x_j=c`; **42/42 layers solved to optimality
  with optimum equal to the current layer size**
  (`output/layer_release_milp_0.json`,
  `output/layer_release_milp_1_2_3_4_5.json`, logs
  `output/layer_release_coord0.txt`, `output/layer_release_coords1to5.txt`).
  No improvement.
- **Single-point exchange** (`single_point_release.py`): of the 1337 vertices
  with blocker count 1, 1118 are the set itself and 219 are uniquely-blocked
  non-members; 214 blockers own at least one (209 own 1, 5 own 2). Exact MIS on
  every unlocked star gives max gain 0 (`output/single_point_release.txt`).
- **Exact ball-exchange, blocker counts 2 and 3** (`ball_exact.py`,
  `output/ball_exact_2_3.txt`): for each non-member v with 2 or 3 blockers,
  remove its blockers and solve the unlocked free-set alpha exactly by branch
  and bound; **6237/6237 tested, max gain 0**. (Blocker histogram in
  `output/count_hist.txt`: counts 1..18, no count-0 vertices; pairwise
  conflict degree 3^6-1=728.)
- **Two-adjacent-5D-layer band MILPs** (`band_milp.py`, `run_bands.sh`):
  candidate counts 2233..7888, edges 71k..394k. Exact optima found at the
  root (HiGHS `nodes=1`) for four bands, all equal to the current band size:
  - coord 0, values {1,2}: current 347, optimum 347 (3433 candidates, 13.6 s)
  - coord 0, values {3,4}: current 275, optimum 275 (2233 candidates, 4.0 s)
  - coord 0, values {5,6}: current 294, optimum 294 (4163 candidates, 118.0 s)
  - coord 0, values {6,0}: current 297, optimum 297 (3227 candidates, 87.2 s)
  Three further bands hit the time limit with a cold-start HiGHS incumbent
  below the current band size, so they are **not** obstructions: coord 0
  {0,1} (cur 351, limit 120 s), coord 0 {2,3} (cur 339, 90 s), coord 0 {4,5}
  (cur 333, 240 s), and coord 1 {0,1} (cur 323, 90 s). Records:
  `output/band_c*.json` / `.txt`; `output/band_stats.txt` and
  `output/band3_stats.txt` give candidate counts for 2- and 3-layer bands
  (3-layer bands have ~20k-24k candidates and were not solved). The session
  was interrupted during the remaining band sweep; these partial records are
  reported as-is.
- These are exact finite-neighbourhood obstructions around the M=1118 seed,
  not global upper bounds on alpha(C7^6).

### 3. LNS that found the new records (`lns.py`, `run_lns.sh`)

Randomised large-neighbourhood search starting from the seed. State is the
1118-set plus a blocker-count array on all 7^6=117649 vertices (incremental
numpy updates on the 729-element closed neighbourhood of each moved point).
Moves: (a) ball move — sample a vertex with 2..9 blockers, remove its blocker
set, greedily refill free vertices; (b) random removal of k in [4,40] points,
greedy refill; (c) blockers of a low-count vertex plus extra random points,
refill. Refill is randomised greedy (occasionally degree-ordered). Sideways
moves of equal size are accepted to diffuse on the plateau. Every new best is
exact-verified by two methods before being written.

Four seeds ran ~36500-37500 iterations / ~560-565 s each
(`output/lns_s11.txt` .. `output/lns_s14.txt`):

| seed | best M | gain event |
|---:|---:|---|
| 11 | 1118 | none |
| 12 | 1119 | iter 22941, band 39 -> 40 (t = 292.0 s) |
| 13 | 1119 | iter 5504, band 23 -> 24 (t = 53.9 s) |
| 13 | **1120** | iter 30645, band 19 -> 20 (t = 448.6 s) |
| 14 | 1118 | none |

## Exact reproduction / falsifier

From this directory:

```bash
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error verify_witness_files.py witness_d6_M1120.json witness_d6_M1119.json
$PY -B -W error finalize_records.py     # re-verifies raw LNS coordinate files, rewrites witnessed JSON + verify_records.{txt,json}
$PY -B -W error single_slice_release.py # 735 exact single-2D-slice MIS solves (all = current, ~seconds)
$PY -B -W error layer_release_milp.py 0 30   # exemplar exact single-layer run
$PY -B -W error band_milp.py 0 3,4 120 0.0 c0_v3_4
$PY -B -W error lns.py --seed 13 --iters 100000 --time 600 --tag s13
$PY -B -W error single_point_release.py
$PY -B -W error ball_exact.py 3 2
```

**Smallest falsifier:** any conflict pair in
`witness_d6_M1120.json` (`verify_witness_files.py` fails), or a rounding /
range / distinctness error in its 1120 integer 6-tuples. Any claim that it
beats the certified baseline is falsified exactly by
`1120 < 3.2588407547461085^6` (1120 < 1198.36...). The band and slice
negative results are falsified by a single verified independent set in the
corresponding frozen neighbourhood larger than the reported current slice.

## Files

- Witnesses: `witness_d6_M1120.json`, `witness_d6_M1120.json.sha256`,
  `witness_d6_M1119.json`, `witness_d6_M1119.json.sha256`.
  Byte-identical underscore-suffixed copies are provided for the
  `witness_d6_M1120_*.json` naming convention:
  byte-identical `*_lq-p1-w09.json` copies (removed by lead during finalization so the Pod-6 shared verifier's `global.unique_id` check passes; canonical files remain `witness_d6_M1120.json` and `witness_d6_M1119.json`).
- Exact verifiers: `common.py`, `verify_witness_files.py`,
  `finalize_records.py`.
- Search/MILP: `lns.py`, `run_lns.sh`, `band_milp.py`, `run_bands.sh`,
  `layer_release_milp.py`, `single_slice_release.py`,
  `single_point_release.py`, `ball_exact.py`.
- Analysis/statistics: `analyze_seed.py`, `probe_seed.py`, `probe_seed2.py`,
  `slice_release_stats.py`, `layer_release_stats.py`, `band_stats.py`,
  `band3_stats.py`, `count_hist.py`, `ball_stats.py`.
- Captured outputs: `output/verify_records.txt`, `output/verify_records.json`,
  `output/verify_witness_json.txt`, `output/verify_shared_pod6.txt`,
  `output/verify_shared_pod6.json`, `output/finalize_records_run.txt`,
  `output/lns_s1*.txt`, `output/lns_s1*_M*.txt`,
  `output/single_slice_release.json`, `output/single_slice_release_full.txt`,
  `output/layer_release_milp_*.json`, `output/band_c*.json`,
  `output/single_point_release.*`, `output/ball_exact_2_3.*`,
  `output/analyze_seed.*`, `output/probe_seed*.txt`, `output/*_stats.txt`,
  `output/count_hist.txt`, `output/run_bands_*.log`.

## Closed-bucket check and honest status

- This is a **constructive discrete lower-bound witness search**, not a
  classical upper-bound proposal; it does not revive any Bucket 1-37 engine,
  `POD1C`, `T4-SHEARER-TC-1118`, or single-vertex `P3^d` variance floor.
- Status: `computer-assisted (exact arithmetic)` for the verified witness
  M=1120 (explicit integer coordinates, exact conflict count 0). The M=1118
  local-optimality statements (single slice/layer/ball) are exact finite MILP
  results for the stated frozen neighbourhoods only; the two-layer band
  timeouts are inconclusive and are labelled as such.
- No certified baseline improvement: M=1120 < 1198 (the d=6 threshold).
