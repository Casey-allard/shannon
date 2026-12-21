# lq-p1-w02 — Round-2 d=6 cover-set / plateau LNS from M=1120 (R2-1, task-29)

**Agent:** `lq-p1-w02` · **Pod:** `pod1_d6_push` · **Round:** 2 (tree `tree-cf3b9aaf4be9b9c1`)
**Dimension:** d = 6, grid `Z_7^6` (117,649 vertices; closed Chebyshev ball size `3^6 = 729`).
**Start witness (read-only):** `runs/round2/pod1_d6_push/START_d6_M1120.json`,
SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`
(witness_id `lq-p1-w09-d6-M1120-lns-v1`, d=6, M=1120).

## Final result (short)

- **Best verified M = 1120** — the START witness only, re-verified here as 0-conflict.
- **No d=6 independent set of size > 1120 was found; no new witness was constructed.**
- M=1120 is **NOT** a certified-baseline improvement:
  `1120^(1/6) = 3.222574778605177 < 3.2588407547461085`, and
  `baseline^6 = 1197.7848991700071`; the minimal integer beating the certified
  baseline is **1198** (exact `Fraction` check in `verify_witness.py`).
- **Status:** `computer-assisted (exact arithmetic)` for the exact local
  obstructions captured below; the overall "no improvement found" statement is
  a bounded/incomplete negative search, not a proof that α(C₇^6)=1120.
- The Round-2 wrap-up order arrived while larger-cover-set passes were being
  prepared; per instruction no new search was launched after the stop order
  (see "Work not completed").

## Verification of the M=1120 start witness

1. **Own independent two-method exact verifier** (`verify_witness.py`,
   generic d; copied from my Round-1 directory):
   - Method A big-integer bitmasks: each of 1120 selected points' 729-bit
     closed Chebyshev balls meets the selected-set mask only in itself →
     **0 conflicts**.
   - Method B direct pairwise cyclic-coordinate test over all 626,640 pairs →
     **0 conflicting pairs**.
   - Distinctness, range `[0,6]^6`, `claimed_M=1120`, `kind=discrete_z7` all
     pass; `beats_certified_baseline=false`.
   - Captured: `outputs/verification_seed_d6_M1120.json` + `.log`.
2. **Shared Pod-6 verifier** (`checks/verify_lower_and_quantum.py`,
   version 1.1.0): `--witness ../../START_d6_M1120.json` →
   `checked=1, passed=1, failed=0, accepted_as_certificate=1`, status
   `verified`. Captured: `outputs/shared_verifier_start_d6_M1120.json` + `.log`.

No `.sha256` sidecar is created for a new witness because no `M>1120` witness
exists. The read-only start file was not modified.

## Seed structure (`analyze_seed6.py`, `outputs/seed6_analysis.json`, `.log`)

- Direct pairwise conflict check: **0** conflicts / 626,640 pairs; all points
  distinct; `sum(cnt) = 1120 * 729 = 816,480` matches.
- The seed is **maximal**: 0 vertices with coverage count 0; max coverage = 19.
- Coverage-count histogram (number of vertices with that many selected balls):
  `1:1358, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855,
  9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58, 17:32,
  18:9, 19:2`.
- Cover sets (`cover(v) = {selected p : v in N(p)}`): **112,904 distinct**
  among 117,649 vertices. Distinct-set size distribution:
  `|R|=1:1120, 2:1364, 3:4176, 4:9442, 5:14531, 6:18343, 7:19288, 8:16353,
  9:12040, 10:7791, 11:4413, 12:2267, 13:1035, 14:457, 15:183, 16:58, 17:32,
  18:9, 19:2`. Group-size histogram (vertices sharing one cover set):
  `1:108265, 2:4549, 3:74, 4:16`.
- For every cover set `R = cover(v)` with `|R|<=12` (111,128 cover sets) the
  freed-pool size `|F_R| - |R|` was computed by exact submask enumeration,
  where `F_R = {u : cover(u) ⊆ R}` (the only vertices addable after removing
  `R`). Max extras by `|R|`: `c=1:2, 2:5, 3:9, 4:12, 5:19, 6:23, 7:26, 8:31,
  9:35, 10:37, 11:38, 12:45`. For `c=1` the extras histogram is
  `{0:886, 1:230, 2:4}`. Cover sets with `c>12` (1,776 of them) were inventoried
  in size distribution only; their extras/MIS were not computed.
  Full histograms are in `outputs/seed6_analysis.json`
  (`freed_extras_by_cover_size`); the large `skipped_cover_sets_c_gt_12` list in
  that JSON is the bitmask inventory of the 1,776 skipped sets.

## Exact single-cover-set destroy LNS for |R| <= 4

(`exact_small6.py`, `outputs/exact_small6_c4.json` + `.log`)

For every cover set `R` of the seed with `1 <= |R| <= 4`, remove `R`, build the
exact freed pool `F_R` by submask enumeration, build exact conflict bitmasks
with the cached/virtual ball table, and compute **exact MIS(F_R)** by bitset
branch-and-bound max-clique on the complement (node budget 500,000).

- Candidates: **16,102** cover sets.
- Non-trivial solved exactly: **15,216**; **0 node-budget aborts**.
- Trivial skipped (`|F_R| <= |R|`): 886 (singleton `R={p}` with no private
  extra vertex; `F_R = {p}`).
- **Improving moves: 0.** For every `c = 1..4`, the entire distribution of
  `MIS(F_R) - |R|` is `{0: n_c}`:
  `c=1: 1120, c=2: 1364, c=3: 4176, c=4: 9442`.
- Elapsed 175 s. So from M=1120, **no 1-for-k or k-for-(k+1) improving move of
  single-cover-set form with |R|<=4 exists** (in particular all 230+4 private
  extra cases at c=1 give no 1-for-2/1-for-3 exchange).

## Work not completed before the wrap-up order

The following assigned directions were **not** run/captured (no results are
claimed for them):

- exact single-cover-set destroy moves for cover sizes **c = 5..12**
  (95,050 cover sets) and **c = 13..19** (1,776 cover sets); only their freed
  extras statistics were computed;
- **unions of 2–3 cover sets** as destroy moves `R`;
- **plateau equal-size move enumeration / plateau walk** from M=1120;
- **randomized larger LNS windows** (e.g. cyclic L∞ radius-2 balls) and
  **tabu / simulated-annealing** restarts;
- a fast heuristic repair pass over c=5..12 freed pools was being prepared
  when the stop order arrived and was not launched.

`build_balls.py` was added to build the optional 343 MB `int32` ball cache; the
cache was built transiently for timing and **deleted** from `outputs/`
(`d6lib.freed_structure` falls back to on-the-fly ball computation if the
cache is absent, so the scripts remain runnable; build the cache with
`build_balls.py` to reproduce the faster path). No `__pycache__`/`.pyc` files
remain; `tmp/` and `checkpoints/` are empty.

## Scripts and captured outputs (this directory)

Scripts: `verify_witness.py` (generic independent two-method exact checker),
`d6lib.py` (exact d6 utilities + optional cached ball table),
`build_balls.py`, `analyze_seed6.py`, `exact_small6.py`,
`summarize_results6.py`.

Outputs in `outputs/`:

| file | content |
|---|---|
| `verification_seed_d6_M1120.json` / `.log` | own two-method exact check of the M=1120 start |
| `shared_verifier_start_d6_M1120.json` / `.log` | shared Pod-6 verifier pass on the M=1120 start |
| `seed6_analysis.json` / `analyze_seed6.log` | coverage histogram, distinct cover sets, freed-pool extras by cover size |
| `exact_small6_c4.json` / `exact_small6_c4.log` | exact MIS of freed pools for all 16,102 cover sets with |R|<=4; 0 improvements |
| `summary.json` / `summarize_results6.log` | consolidated machine-readable summary |
| `checksums.sha256` | SHA-256 of captured outputs/scripts |

Key SHA-256:
- `outputs/summary.json`:
  `58f29f5d13cef6551909d367f0fb48f62684545a19dddd37c68b78c124f6c40e`
- `outputs/verification_seed_d6_M1120.json`:
  `11a58fa26e47d680c81acd5f6adb90863f214f980963fe4d2b1663cb9b665cf9`
- `outputs/seed6_analysis.json`:
  `00ba499c759c40273832ab3d4f4fdb03c5cad6ccbde279ef990825dc0e584011`
- `outputs/exact_small6_c4.json`:
  `8eef5b7b29ffb8ba2e5427e9198bed1df5ed7bc2c04b7c71aec590d08ae3e203`
- `outputs/shared_verifier_start_d6_M1120.json`:
  `0f1101062364530f94d1be4604f6f64e02cbc0e2044a3ec193d8eec435d0e28a`
- START witness: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`

(`checksums.sha256` is the authority after the final README/d6lib fallback
patch; the `summary.json` hash above is for the captured run.)

## Reproduce (pinned Python)

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/agents/lq-p1-w02
PY=... # pinned prefix:
# CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error

# 1. two-method exact verification of the start witness
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --witness ../../START_d6_M1120.json --d 6 --out outputs/verification_seed_d6_M1120.json

# 2. shared Pod-6 verifier
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ../../../../../checks/verify_lower_and_quantum.py --witness ../../START_d6_M1120.json --json-out outputs/shared_verifier_start_d6_M1120.json

# 3. optional ball cache for speed (343 MB; exact_small6 also runs without it, slower)
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_balls.py

# 4. seed analysis (about 247 s) and exact c<=4 cover-set LNS (about 175 s)
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed6.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exact_small6.py --witness ../../START_d6_M1120.json --max-c 4 --out-prefix witness_d6 --result outputs/exact_small6_c4.json

# 5. summary
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error summarize_results6.py
```

## Closed-bucket check

This is a direct **constructive lower-bound** search: explicit independent sets
in `C_7^{⊠6}` / integer packings in `Z_7^6`. It proposes no upper-bound
spectral/entropic/tensor certificate and revives none of the closed Buckets
1–37, `POD1C`, the `T4-SHEARER-TC-1118` line, or the single-vertex `P3^{⊠d}`
variance floors. No closed assumption is used. `closest_buckets: []`.

## Blockers / limitations

- Round-2 wrap-up stop order: only the exact c<=4 pass and seed structure were
  completed; larger cover sets, unions, plateau walks, and randomized/tabu
  larger LNS were not run (or not finished).
- Negative evidence covers only local single-cover-set moves of size |R|<=4
  from the M=1120 start; it says nothing about independent sets far from this
  seed or global optimality.
- No candidate `witness_d6_M*.json` with M>1120 exists in this directory.
