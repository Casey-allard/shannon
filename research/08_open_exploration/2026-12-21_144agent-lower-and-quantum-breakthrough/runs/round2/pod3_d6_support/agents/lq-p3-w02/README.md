# lq-p3-w02 — Round-2 exhaustive exact single 2D-slice release around d6 M=1120

**Pod:** `pod3_d6_support` (Round 2 reallocation)  
**Agent:** `lq-p3-w02`  
**Timeline refs:** tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`  
**Write scope:** only this directory (`.../runs/round2/pod3_d6_support/agents/lq-p3-w02/`).

## Result

All **15 coordinate pairs x 49 cells = 735 single 2D slices** around the
verified d6 `M=1120` witness were solved **exactly** with two independent exact
MIS solvers (Python bitset branch-and-bound and HiGHS MILP). In **every one of
the 735 slices, exact optimum == current slice size**, so:

- **max slice gain = 0**, **improved slices = 0**, **no slice has possible gain**;
- **no witness with M > 1120** was produced by this single-slice-release family;
- `M=1120` remains the relevant intermediate record from this search (not a
  baseline-beating record; certified-baseline threshold is **M >= 1198**).

This is an exact negative result for the explicitly solved 735 single-slice
subproblems only; it is **not** a global d=6 upper bound and not a claim about
multi-slice, other-witness, or general LNS moves.

## Input witness

- Path: `../../common/base/witness_d6_M1120.json`
- `witness_id`: `lq-p1-w09-d6-M1120-lns-v1`
- SHA-256: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`
- d=6, M=1120, explicit integer coordinates.
- Independently re-verified here:
  - full exact center big-int closed-neighborhood box bitset check
    `N[x] ∩ S == {x}` for all x: **0 conflicts** (3.71 s);
  - full exact direct cyclic-coordinate pairwise check over all
    `1120*1119/2 = 626,640` pairs: **0 conflicts** (0.51 s).
- Shared Pod-6 verifier (`checks/verify_lower_and_quantum.py --witness`):
  `accepted: true`, `status: verified`, both exact methods pass,
  `beats_certified_baseline: false`, `minimal_integer_M_to_beat_baseline: 1198`,
  root `1120^(1/6)=3.22257477860518`. Captured in
  `shared_verifier_base_M1120_stdout.txt`.

## Exact subproblem definition

For each coordinate pair `(a,b)`, `0 <= a < b < 6` (15 pairs), and each fixed
value pair `(va,vb) in {0,..,6}^2` (49 cells per pair):

1. **Freeze the other 35 slices:** keep every selected witness point outside
   `{(x) : x_a=va, x_b=vb}` fixed.
2. Inside the slice, the four remaining coordinates range over `Z_7^4`.
   A slice vertex `z` is a candidate iff it is not within cyclic distance <=1
   in all six coordinates of any frozen outside selected point. Equivalently,
   frozen outside points whose fixed coordinates are both within cyclic
   distance <=1 of `(va,vb)` forbid their `3^4` free-coordinate neighborhood.
3. Inside the slice, two candidate vertices conflict iff all four free
   coordinates differ by cyclic distance <=1; this is the induced `C7^4`
   conflict graph.
4. Solve the maximum independent set (MIS) on the candidate graph exactly.

The verified candidate sizes are tiny after freezing the other 35 slices:
`n` ranges from **0 to 229**, total allowed candidates over all 735 slices is
**32,463** (mean 44.17); conflict edges range 0..2341 (total 78,790).

## Exact solvers and statuses

Both exact solvers were run on **all 735 slices** and agreed on every optimum.

1. **Python bitset branch-and-bound (maximum clique on the compatibility graph):**
   adjacency bitmasks in Python arbitrary-precision integers, greedy-coloring
   upper bound, Tomita-style branching, initialized with the current slice as a
   feasible clique and a greedy clique lower bound. Returned selection is
   checked conflict-free and size-consistent. The solver passed a deterministic
   self-test on **180 random small graphs** against brute-force enumeration
   (`BITSET_SELFTEST_OK`). Total solve time 3.83 s, maximum slice time 0.405 s.
2. **HiGHS MILP** via `scipy.optimize.milp`: binary `x`, maximize `sum x`,
   constraints `x_u + x_v <= 1` for every conflict edge, `mip_rel_gap=0.0`,
   `presolve=True`, `time_limit=120 s`. All 735 calls returned **status 0
   (optimal)** with **`mip_gap = 0.0`**; total solve time 43.80 s, maximum slice
   time 0.674 s. Returned selections were checked exactly for every conflict
   constraint and objective count.

Overall script wall time: **60.276 s** (including both solvers and self-tests).

## Per-coordinate-pair summary

Every pair has 49 cells, current slice total 1120, exact optimum total 1120,
maximum gain 0, improved slices 0, and all solvers agree.

| coordinate pair | slices | candidate allowed total | current total | opt total | max gain | improved slices |
|---|---:|---:|---:|---:|---:|---:|
| (0,1) | 49 | 1,535 | 1,120 | 1,120 | 0 | 0 |
| (0,2) | 49 | 1,626 | 1,120 | 1,120 | 0 | 0 |
| (0,3) | 49 | 1,671 | 1,120 | 1,120 | 0 | 0 |
| (0,4) | 49 | 2,243 | 1,120 | 1,120 | 0 | 0 |
| (0,5) | 49 | 1,626 | 1,120 | 1,120 | 0 | 0 |
| (1,2) | 49 | 2,745 | 1,120 | 1,120 | 0 | 0 |
| (1,3) | 49 | 2,196 | 1,120 | 1,120 | 0 | 0 |
| (1,4) | 49 | 1,960 | 1,120 | 1,120 | 0 | 0 |
| (1,5) | 49 | 2,978 | 1,120 | 1,120 | 0 | 0 |
| (2,3) | 49 | 2,906 | 1,120 | 1,120 | 0 | 0 |
| (2,4) | 49 | 1,961 | 1,120 | 1,120 | 0 | 0 |
| (2,5) | 49 | 2,087 | 1,120 | 1,120 | 0 | 0 |
| (3,4) | 49 | 2,423 | 1,120 | 1,120 | 0 | 0 |
| (3,5) | 49 | 2,122 | 1,120 | 1,120 | 0 | 0 |
| (4,5) | 49 | 2,384 | 1,120 | 1,120 | 0 | 0 |

Aggregate over all 735 slices: total current slice sizes = **16,800**
(= 15 pairs x 1120), total exact optimum = **16,800**, total gain = **0**.
Per-slice records (pair, cell, rest coordinates, current size, candidate
count, conflict-edge count, bitset B&B status/opt/selection, HiGHS status/opt/
gap, agreement, gain, improved flag) are in `slice_release_results.json`.

## Verification audit (`verify_round2.py`, `ROUND2_VERIFY_OK`)

The independent audit script re-reads the base witness and all result rows and
checks:

- exact base witness SHA-256, schema, distinctness, coordinate range;
- base independence by full exact big-int spatial box bitset and full exact
  direct cyclic pairwise check (both 0 conflicts);
- exact coverage of all 15 x 49 = 735 slices (no missing/duplicate cells);
- recomputation of each slice's `current_slice_size`, `candidate_allowed_count`
  and `conflict_edge_count` from the witness — all match;
- every recorded optimal selection has size equal to the recorded optimum,
  lies in the recomputed allowed candidate set, is pairwise independent in the
  four free coordinates, and is compatible with the frozen outside points;
- every row has HiGHS status 0, both optima equal, `solvers_agree=true`, gain 0,
  `improved=false`;
- per-pair current totals are 1120, overall summary totals are 16,800/16,800,
  max gain 0, improved slices 0;
- kill-record fields are consistent.

Audit elapsed 26.44 s; report in `round2_verification_report.json`, output
`verify_round2_stdout.txt`.

## Exact commands run

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w02

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  slice_release_exact.py > slice_release_stdout.txt 2> slice_release_stderr.txt

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  verify_round2.py > verify_round2_stdout.txt 2> verify_round2_stderr.txt

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../../checks/verify_lower_and_quantum.py \
  --witness ../../common/base/witness_d6_M1120.json \
  > shared_verifier_base_M1120_stdout.txt 2> shared_verifier_base_M1120_stderr.txt
```

No installs, no OR-Tools, no GPU, no git, no `__pycache__`/`.pyc`. All writes
are only under this Round-2 agent directory.

## Deliverables

| File | Contents |
|---|---|
| `slice_release_exact.py` | Exhaustive exact slice construction, dual-solver MIS, result/kill-record writer. |
| `verify_round2.py` | Independent exact audit of input witness and all 735 result rows. |
| `slice_release_results.json` | Full per-slice status/optimum ledger (735 rows) plus per-pair and global summaries. |
| `slice_release_kill_record.json` | Exact negative kill record for the single 2D-slice release family around M=1120. |
| `round2_verification_report.json` | Independent verification report (`all_ok: true`). |
| `slice_release_stdout.txt` | Captured main run log (`SLICE_RELEASE_DONE ... improved=0`). |
| `verify_round2_stdout.txt` | Captured audit log (`ROUND2_VERIFY_OK`). |
| `shared_verifier_base_M1120_stdout.txt` | Shared verifier report for input M=1120 witness. |

**Witnesses >1120 produced:** none (all 735 exact optima equal current slice
sizes). No new witness JSON was therefore created.
