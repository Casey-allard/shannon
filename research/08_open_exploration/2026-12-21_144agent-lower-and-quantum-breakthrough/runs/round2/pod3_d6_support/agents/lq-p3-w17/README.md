# lq-p3-w17 — Round-2 exact d=6 threshold/root ledger, slice/blocker statistics, candidate CLI

Pod 3 Round-2 reallocation (`pod3_d6_support`, task-31, tree
`tree-cf3b9aaf4be9b9c1`), worker `lq-p3-w17`. Reads `SYNC_01.md` orders
R2-1/R2-4 and `runs/round2/pod3_d6_support/ROUND2_PROTOCOL.md`. All writes are
confined to this agent directory; no search was performed and no new witness
M>1120 was produced.

**Status:** `computer-assisted (exact arithmetic)`.

## Deliverables

| file | purpose |
| :--- | :--- |
| `rootcert.py` | Pure-integer/Fraction root interval + baseline + auxiliary vartheta engine (copied from Round-1 `lq-p3-w17/rootcert.py`, selftested). |
| `d6_root_ledger.py` | Generates `d6_root_ledger.json`: exact threshold certificate `M_min(6)=1198` and root intervals for every `M=1120..1200`. |
| `d6_slice_blocker_stats.py` | Generates `d6_slice_blocker_stats.json`: full exact slice/blocker statistics for base witness M=1120, with M=1119 and seed M=1118 comparisons. |
| `d6_candidate_cli.py` | Ready comparator/validator CLI for any new d=6 candidate `M>1120` (`validate`, `compare`, `thresholds`, `selftest`). |
| `d6_root_ledger.json` | Exact d=6 threshold/root output incl. exact integer margins and `vartheta(C7)` auxiliary comparison. |
| `d6_slice_blocker_stats.json` | Full slice/blocker output (1D/2D..5D projection size histograms, global blocker histogram, owner statistics, per-layer and per-cell blocker breakdowns). |
| `cli_validate_M1120_example.json` | Example CLI validation of base M=1120 including shared-verifier run (`accepted_as_certificate=1`). |
| `root_ledger_run.log`, `stats_run.log`, `cli_selftest.log` | Captured exact outputs. |

Pinned command for all runs:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 1. Exact d=6 threshold certificate

Baseline `B = 32588407547461085 / 10^16 = 3.2588407547461085`.
`M_min(6) = floor(B^6) + 1 = floor(C^6 / 10^96) + 1 = 1197 + 1 = 1198`.

Exact integer certificate (all booleans true, margins in `d6_root_ledger.json`):
`1197 * 10^96 <= 32588407547461085^6 < 1198 * 10^96`.
Boundary roots (certified intervals, 36-digit display):
`1197^(1/6) = 3.258484742009646203... < B < 1198^(1/6) = 3.258938285739358838...`.

### Exact root intervals for `M=1120..1200`

All 81 rows are in `d6_root_ledger.json` with exact `lo_num/lo_den/hi_num/hi_den`,
`lo,hi` width `<= 1e-30`, exact baseline sign, and exact integer margin
`M*10^96 - 32588407547461085^6`. Selected rows:

| M | certified `M^(1/6)` interval (36-digit endpoints truncated display) | beats B exact? |
|---:|---|---|
| 1120 | `[3.222574778605177387..., 3.222574778605177387...]` (width 1e-30) | False |
| 1130 | `3.227352533124571697...` | False |
| 1150 | `3.236803289005446019...` | False |
| 1170 | `3.246118055508195968...` | False |
| 1190 | `3.255301064609562094...` | False |
| 1197 | `3.258484742009646203...` | False |
| **1198** | **`3.258938285739358838...`** | **True (first)** |
| 1199 | `3.259391514091986416...` | True |
| 1200 | `3.259844427549589468...` | True |

Summary: `M=1120..1197` all strictly below baseline; `M=1198..1200` all beat
baseline; all `M=1120..1200` are below auxiliary `vartheta(C7)`.

## 2. Full exact d=6 slice/blocker statistics (base witness M=1120)

Primary base witness: `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`,
sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`,
`witness_id lq-p1-w09-d6-M1120-lns-v1`, 1120 points.

Verification: two independent exact methods both pass — (a) bytearray
closed-neighborhood bitset box `N[x]∩S={x}` for all centers (all `1120*729=816480`
neighbor probes), (b) direct cyclic pairwise int16 Chebyshev
(`626640` unordered pairs, min cyclic `L∞` distance `2`, 0 conflicts).

### Global blocker histogram `b(u)=|N[u]∩S|`

All `117649` vertices (min 1, max 19, mean `816480/117649`; no free vertices
so M=1120 is maximal; exact conservation `sum b = 729*1120` and non-member sum
`=728*1120` both verified):

`b: count` = `{1:1358, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910,
8:16855, 9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58,
17:32, 18:9, 19:2}`.

Non-members (subtract the 1120 centers at b=1):
`{1:238, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855,
9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58, 17:32,
18:9, 19:2}`.

* `b=0` free vertices: **0** (no direct addable vertex).
* `b=1` non-members (`unique_blocked_nonmembers`): **238**; they are owned by
  **234** centers (histogram of unique-owned count per center: `{0:886, 1:230,
  2:4}`, max 2). Per-center unique counts in witness order are in the JSON.
* Every non-center is blocked by at least 2 centers (`1513+...+2 = 116529`
  non-members with `b>=2`).

### 1D layer counts (coordinate `j`, values `0..6`)

| coord | layer counts |
|---:|---|
| 0 | `[197, 145, 208, 84, 213, 122, 151]` |
| 1 | `[160, 164, 160, 164, 159, 153, 160]` |
| 2 | `[162, 158, 160, 162, 157, 163, 158]` |
| 3 | `[154, 168, 155, 164, 158, 160, 161]` |
| 4 | `[157, 157, 165, 157, 163, 157, 164]` |
| 5 | `[161, 158, 162, 159, 162, 155, 163]` |

Coordinate 0 remains the strongly chiral/uneven axis (counts 84..213), while
coords 1..5 are near-uniform (153..168). Exact per-layer blocker breakdowns
(blocked/free, unique non-members, max blocker, sum blockers, histogram) for
all 42 layers are in `one_dimensional_layer_blocker_breakdown`.

### 2D slices (all 15 coordinate pairs)

Matrices and per-cell (735 cells) blocker breakdowns are in the JSON. Summary
(min/max/nonzero/empty/sum of squares over the 49 cells):

| axes | min | max | nonzero | empty | sum_sq |
|---|---:|---:|---:|---:|---:|
| (0,1) | 7 | 39 | 49 | 0 | 28260 |
| (0,2) | 8 | 35 | 49 | 0 | 28188 |
| (0,3) | 8 | 37 | 49 | 0 | 28206 |
| (0,4) | 0 | 50 | 45 | 4 | 37406 |
| (0,5) | 7 | 40 | 49 | 0 | 28308 |
| (1,2) | 19 | 27 | 49 | 0 | 25792 |
| (1,3) | 20 | 27 | 49 | 0 | 25702 |
| (1,4) | 19 | 25 | 49 | 0 | 25674 |
| (1,5) | 19 | 28 | 49 | 0 | 25820 |
| (2,3) | 18 | 31 | 49 | 0 | 26064 |
| (2,4) | 20 | 25 | 49 | 0 | 25658 |
| (2,5) | 20 | 27 | 49 | 0 | 25690 |
| (3,4) | 21 | 26 | 49 | 0 | 25680 |
| (3,5) | 17 | 30 | 49 | 0 | 25874 |
| (4,5) | 20 | 25 | 49 | 0 | 25656 |

Axes (0,4) have 4 empty cells; all other pairs cover all 49 cells. Full exact
slice-size histograms for every coordinate subset of size 1..5 (all 62
subsets) are in `projection_slice_statistics`; `sum_squares` is the exact
integer collision/energy diagnostic (no floats).

### Comparison witnesses (same exact analyzer)

| witness | M | both verifications | b=1 nonmembers | max b | free b=0 | coord-0 layer counts |
|---|---:|---|---:|---:|---:|---|
| base M1120 | 1120 | pass, min dist 2 | 238 | 19 | 0 | `[197,145,208,84,213,122,151]` |
| M1119 | 1119 | pass, min dist 2 | 227 | 20 | 0 | `[221,127,226,84,198,146,117]` |
| seed M1118 | 1118 | pass, min dist 2 | 219 | 18 | 0 | `[202,149,198,141,134,199,95]` |

The M1118 analyzer output matches the Round-1 Pod1 w09 README exactly
(1337 vertices with b=1 = 1118 centers + 219 uniquely blocked non-members, max
blocker count 18), an independent cross-check of the incidence computation.
M1119 and M1118 exact histograms are in `comparison_witnesses`.

## 3. Candidate comparator/validator CLI (`d6_candidate_cli.py`)

Ready for any new candidate M>1120 (usage printed by `--help`):

```bash
PY='CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error'
# validate a witness JSON (WITNESS_FORMAT discrete_z7, d=6), run shared verifier too
$PY d6_candidate_cli.py validate /path/to/new_witness.json \
    --run-shared --shared-report-dir /tmp/d6_shared --json-out report.json
# compare bare integer sizes
$PY d6_candidate_cli.py compare 1120 1121 1197 1198 1200
$PY d6_candidate_cli.py thresholds
$PY d6_candidate_cli.py selftest
```

`validate PATH` performs: schema/kind/d=6/claimed_M/coordinate range/duplicate
checks; exact root interval and baseline comparison; classification
(`valid_below_or_equal_base`, `valid_new_intermediate_record` for M>1120 below
baseline, `valid_baseline_beating_record` for M>=1198); two independent exact
zero-conflict methods (bytearray closed-neighborhood bitset box `N[x]∩S={x}`
and direct cyclic pairwise int16 Chebyshev with min distance and conflict pair
details); optional `--run-shared` invokes the campaign shared verifier
`checks/verify_lower_and_quantum.py --witness PATH --json-out ...`.
Exit code 0 iff all witnesses valid, 2 if any invalid. Decisions use integers /
Fraction / exact int16 arithmetic only.

Example run on the base witness: `valid=True`,
`status=valid_below_or_equal_base`, `beats_baseline_exact=False`,
`both_ok=True`, min cyclic L∞ distance 2; shared verifier
`ok=True, accepted_as_certificate=1, passed=1, failed=0` (report captured in
`cli_validate_M1120_example.json`). `selftest` builds synthetic fixtures in
`/tmp` (valid copy, duplicate, near-conflict, claimed_M mismatch, out-of-range)
and exercises comparator thresholds `1120/1197/1198/1200`; captured PASS in
`cli_selftest.log`.

## 4. Blockers / no new record

* No new witness M>1120 was produced in Round 2 by this worker (task was
  ledger/statistics/CLI support, no search).
* Certificates: `M=1120` (and `1119`, seed `1118`) are strictly below baseline;
  d=6 baseline movement requires **M >= 1198**.
* Blocker ledger for base M1120: maximal (`0` free vertices); `238` non-members
  have blocker count 1 owned by `234` centers; every other non-member has
  blocker count `>=2` (histogram above up to 19); exchanging any single-point
  star or low-blocker set is therefore governed by the reported exact counts,
  as recorded in `d6_slice_blocker_stats.json`.
* No global optimality claim is made: statistics are exact for the explicit
  base witness and the stated finite neighborhood/slice counts.
