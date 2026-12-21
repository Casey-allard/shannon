# lq-p1-w05 — Round 2: exact slice-release scan from d=6 M=1120

**Assignment (R2-1, task-29):** exact release-and-repack scans from START `runs/round2/pod1_d6_push/START_d6_M1120.json`, aiming at M=1121..1198 in Z_7^6. Goal: any pool R with alpha(C(R)) > |R|; M>1120 is a new intermediate integer record, M>=1198 would beat the certified baseline 3.2588407547461085.

**Result (honest):** **No M>1120 witness found. Best verified M = 1120**, supplied read-only by START and re-verified with the shared verifier (`checks/verify_lower_and_quantum.py --witness START_d6_M1120.json`: passed, two independent methods, 0 conflicts; SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).

Exact negative evidence completed for **all 731 nonempty coordinate 2D-slice cavities** of the M=1120 seed: every one has exact `alpha(C(R)) = |R|`, i.e. zero gain. No witness_d6_M*.json was written because no verified witness >1120 exists.

**Status:** `computer-assisted (exact arithmetic)` (exact integer verification + exact branch-and-bound/HiGHS optima for the slice-release scan; fiber/single/pair/triple/owner-set/sheared releases were not completed before the stop order).

## 1. START verification

- `checks/verify_lower_and_quantum.py --witness runs/round2/pod1_d6_push/START_d6_M1120.json` returned `status: verified`, `accepted_as_certificate: 1`, `passed: 1`, `failed: 0` (big-int bitmask method and independent direct bucketed cyclic Chebyshev method).
- File SHA-256 matches the sidecar: `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` (100% 1120 points, d=6, `beats_certified_baseline: false`, intermediate record; M>=1198 needed to beat baseline).

## 2. Exact cavity definition and scan

For a removed seed subset R, the allowed pool is `C(R) = { x in Z_7^6 : every seed point conflicting with x lies in R }`; since the seed is independent, `R subseteq C(R)` so `alpha(C(R)) >= |R|`. Any independent A in C(R) gives `(seed \ R) ∪ A` with gain `alpha(C(R)) - |R|`. Slice cavities were computed as all vertices in the union of the radius-1 conflict neighborhoods of R filtered by `cov(x) subseteq R` (`d6_cavities.py`).

### 2D coordinate slices

`d6_cavities.py` → `cavities.json`, `output_cavities.txt`:

- 731 nonempty 2D slices across the 15 coordinate pairs (4 of 735 cells empty).
- Removed sizes 1..50 (most 19..25); exact cavity sizes 1..256 (histogram in `output_cavities.txt`).
- Greedy clique-cover upper bound `UB` on alpha(C(R)): `UB <= |R|` for 302 slices, so exact alpha = |R| immediately (as R itself is independent in C(R)).
- 429 slices had `UB > |R|` (UB-removed 1..7) and were passed to exact B&B (`d6_exact_slices.py`, 5 s per slice).

Exact results (`exact_slices.json`, `output_exact_slices.txt`, `output_slice168_milp.txt`):

| Slice class | count | exact alpha(C(R)) | gain |
|---|---:|---:|---:|
| greedy UB <= removed | 302 | = removed (by UB + R independent) | 0 |
| exact bitset B&B (completion, no timeout) | 428 | = removed for all 428 | 0 |
| B&B timed out, resolved by exact HiGHS MILP | 1 | = removed (alpha=45) | 0 |
| **total nonempty 2D slices** | **731** | **= removed for all** | **0** |

The single B&B timeout was slice `(c1,c2)=(0,4), (a1,a2)=(3,1)`: removed 45, cavity 256, greedy UB 49, greedy LB 39. `solve_one_slice.py` with `d6_milp.py` (SciPy/HiGHS MILP, objective max sum x, constraints x_i+x_j<=1 on all conflict edges) returned `Optimal`, objective 45, chosen set with 0 conflicts, time 0.15 s: `alpha(C(R))=45`, gain 0.

Thus the M=1120 seed is **exactly rigid against every single 2D coordinate-slice release**: no slice repacking increases the size.

### 1D coordinate fibers (cavities computed, exact alpha NOT resolved)

From `cavities.json` / `output_cavities.txt`: all 42 coordinate fibers (6 axes x 7 values) have removed sizes 84..213 and very large cavities of 383..2,004 vertices (cavity/removed ratios 2.84..9.41; e.g. c0=4: removed 213, cavity 2,004). Exact alpha for these large cavities was not completed; greedy bounds were too expensive at m up to 2,004. This remains the main open local-release target.

### Not completed before wrap-up (no claims)

- Exact single-point 1-out/2-in, pair 2-out/3-in, triple 3-out/4-in releases;
- unions of owner sets / small neighborhoods;
- sheared/linear-form box release neighborhoods;
- heuristic or MILP large-neighborhood repacking inside fiber cavities or global LNS.

## 3. Solver validation

`selftest_d6.py` → `output_selftest.txt`: the bitset B&B maximum-independent-set solver equals brute force on 25 random d=6 graphs (m<=11, including clustered instances); the HiGHS MILP helper equals brute force on a random 10-vertex instance. (The initial MILP row-index bug was found while resolving the timed slice and fixed before producing `output_slice168_milp.txt`.)

## 4. Files and reproduction

Run from this directory with:
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`
(no `__pycache__`, no binaries, `tmp/` removed).

| File | Purpose |
|---|---|
| `probe_d6.py` | shared utilities: loading, conflict test, numpy neighborhood/coverage builder, exact bitset B&B max-IS solver, greedy bounds |
| `d6_cavities.py` → `output_cavities.txt`, `cavities.json` | cavities of all 42 1D fibers and 731 2D slices, greedy bounds, size histograms |
| `d6_exact_slices.py` → `output_exact_slices.txt`, `exact_slices.json` | exact B&B alpha for the 429 slices with greedy UB > removed (428 solved, 1 timeout) |
| `d6_milp.py`, `solve_one_slice.py` → `output_slice168_milp.txt` | SciPy/HiGHS MILP exact solver; resolves the timed-out slice to alpha=45 (gain 0) |
| `selftest_d6.py` → `output_selftest.txt` | B&B and MILP validation against brute force |

No files outside this Round-2 agent directory were written; START was read-only.

## 5. Blockers / next steps

- Best verified M remains 1120 (START). Finding M>=1121 requires moving beyond exact 2D-slice rigidity: exact fiber-cavity solves/MILP (cavities 383..2,004), multi-fiber unions, pair/triple owner-set pools, sheared linear-form cuts, or LNS/tabu.
- The 302+428+1 exact slice optima are exact negative results only for single 2D coordinate-slice releases; they do not prove alpha(C7^boxtimes 6) < 1121 or < 1198.
