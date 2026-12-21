# lq-p1-w05 — d=5 M=367 seed profile, exact fiber/slice release, and sheared-box structure

**Assignment:** d=5 P4-tail and fiber-release lifts from the read-only `seeds/d5_M367.txt` (367 points in `Z_7^5`). Target: verified 368-point 0-conflict set (368^(1/5)=3.259639438693 > certified baseline 3.2588407547461085).

**Result (honest):** No 368-point witness was found. **Best verified M = 367** (the read-only seed itself, re-verified here by two independent exact methods). Exact release/repacking around the seed gives **zero gain** for every tested cavity: all 367 single-point removals, all 2,738 two-point removals with cavity ≥ 3, all 35 coordinate 1D fibers, and all 490 coordinate 2D slices. The same rigidity was also checked on the distinct repo `stage22` pure-function-graph 367 witness. This is exact negative evidence about restricted local neighborhoods only; it does **not** prove α(C7^⊠5) < 368.

**Status:** `computer-assisted (exact arithmetic)` — all negative release results are exact maxima from a bitset branch-and-bound solver whose selftest matches brute force on random graphs; the 367 seed verification is exact integer arithmetic.

## 1. Exact verification of the best witness (M = 367)

`verify_d5_seed.py` (captured in `output_verify_d5_seed.txt`):

- `M = 367`, distinct integer points in `[0,6]^5`.
- Method A (exact 16807-bit big-integer conflict-neighborhood masks): **0 conflicts**.
- Method B (independent direct cyclic-coordinate Chebyshev test over all pairs): **0 conflicts**.
- Seed file SHA-256: `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`
- Canonical sorted-coordinates SHA-256: `9d2e2c2f04dc4ce637f8411446ce1b9a832a51f3535dc44de05fa5a84669eb7a`
- Exact rational comparison: `367 <= (3.2588407547461085)^5 < 368` (baseline^5 = 367.54938007497844). 367^(1/5)=3.257865966783516; 368 is the minimal integer that would beat the certified baseline.

No `witness_*.json` was written because no witness > 367 was found; the seed is read-only input and is not re-presented as a new record.

## 2. Seed profile

From `profile_seed.py` → `profile.json`, `output_profile.txt`:

- **1D coordinate fibers** (fix one coordinate, all 5 coordinates): all 35 fibers are non-empty and balanced, occupancy 48–56:
  - c0 `[54,52,54,53,52,52,50]`
  - c1 `[54,52,55,49,55,50,52]`
  - c2 `[53,52,48,56,51,56,51]`
  - c3 `[53,52,50,55,51,55,51]`
  - c4 `[52,52,55,52,49,54,53]`
- **2D coordinate slices** (fix two coordinates, all 10 pairs): all 490 non-empty slices occupied; per-slice occupancy 4–11, mean 367/49 = 7.49; **no empty slice**.
- **Coverage of `Z_7^5`:** all 16,807 vertices conflict with at least one seed point; **0 uncovered vertices** (seed is maximal). Coverage-multiplicity histogram: `{1:374, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68}`; average closed-ball overlap 5.306.

From `analyze_structure.py` → `structure.json`, `output_structure.txt`:

- No nontrivial translation stabilizer (only `(0,0,0,0,0)`), no coordinate-permutation stabilizer (only identity), no coordinate sign stabilizer (only all-+1). Autocorrelation over all ordered pairs: 8,804 distinct difference vectors, counts 1..202, mean 15.26; top difference multiplicities ≈178–202 for nine ± pairs (e.g. `(1,0,2,6,0)` and its negative `(6,0,5,1,0)` each 202; `(5,1,0,1,0)` and `(2,6,0,6,0)` each 200; full list in `structure.json`).
- Fixing 4 coordinates ("lines" along one axis) gives 360–366 distinct lines per axis, almost all singletons (1–7 doubletons, max 2). Fixing 3 coordinates gives 269–332 distinct triples, sizes 1–4. Induced structure per 1D fiber has 0 internal conflicts (by independence).

## 3. Exact release / repacking results

For a removed seed subset `R`, define the cavity `C(R) = { x in Z_7^5 : every seed point conflicting with x lies in R }`. Any independent set `A` in `C(R)` yields `(seed \ R) ∪ A`, with gain `|A| − |R|`; the best possible gain is `alpha(C(R)) − |R|`. `exact_release.py` computes `alpha(C(R))` exactly by bitset branch-and-bound (Tomita/Tomita–Seki-style coloring bound on the compatibility/complement graph = maximum independent set in the conflict graph). Selftest: B&B equals brute force on 30 random m≤12 graphs (`selftest passed`).

Results (`exact_release.json`, `output_exact_release.txt`) — **all exact, no timeouts**:

| Removed set R | count | removed size | cavity size | exact alpha(C(R)) | gain |
|---|---:|---:|---:|---:|---:|
| single point (1-out/2-in) | 367 | 1 | private set | 1 for every point | **0** |
| pair with cavity ≥3 (2-out/3-in) | 2,738 | 2 | ≥3 | =2 for every tested pair | **0** |
| 2D coordinate slice | 490 | 4–11 | 4–20 | = removed for all 490 | **0** |
| 1D coordinate fiber | 35 | 48–56 | 90–165 | = removed for all 35 | **0** |

(Pairs with cavity <3 trivially have alpha ≤ cavity < 3.) The 35 fiber solves took ≤4.71 s each; all 490 slice solves were instantaneous.

**Second seed (independent cross-check):** `release_probe.py` applied to the repo's distinct 367-point pure-function-graph witness `research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json` (`release_func.json`, `output_release_func.txt`) also gives: 0 improving 1-out/2-in, 0 improving pairs among 1,669 pairs with cavity ≥3, all 490 slices gain 0, all 35 fibers gain 0, no timeouts.

## 4. Sheared waveguide / P4-tail structure observations

From `linear_forms.py` (`output_linear_forms.txt`, `linear_forms_official.json`, `linear_forms_func.json`) and `box_analysis.py` (`output_box_analysis.txt`, `box_A.json`):

- Scanning all 2,801 projective linear forms `a·x mod 7`, both the official seed and the repo func witness have only 6 normals with support ≤6 (3 with support 5, 3 with support 6).
- The **three shared support-5 normals** are
  `A1=(1,1,0,1,4)`, `A2=(1,2,2,0,5)`, `A3=(1,3,6,6,0)`.
  They are linearly independent and completed to the invertible (det=1 mod 7) coordinate map
  `A = [[1,1,0,1,4],[1,2,2,0,5],[1,3,6,6,0],[1,0,0,0,0],[0,1,0,0,0]]`, `y = A x mod 7`.
  Both 367 witnesses lie in the same sheared `W_555` waveguide box (5^3·7^2 = 6,125 vertices), confirming the stage22 waveguide picture from the current campaign seed.
- In those sheared coordinates the official seed has strongly non-uniform layers:
  - y0 counts on values 0..6: `[131,105,28,0,0,14,89]` (one tail layer y0=5 of only 14 points),
  - y1: `[0,117,0,112,14,34,90]` (y1=4 has 14),
  - y2: `[82,8,0,0,38,107,132]` (y2=1 has only 8).
  The joint 5×5×5 occupancy has only 70 of 125 cells nonempty, cell sizes 1–15; the func witness is similar (69 cells, y0=5 has 13 points, y2=1 has 8).
- These sparse sheared layers/cells are the natural P4-tail candidates. Release along the sheared linear forms was **not** completed before the harness interruption, so it is the main remaining work item (see Blockers).

## 5. Files and reproduction

All scripts are runnable from this directory with the pinned interpreter/environment:
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`
(with `TMPDIR=/tmp` or a subdirectory of this dir; no `__pycache__` or binaries are left).

| Script | Captured output(s) | Purpose |
|---|---|---|
| `verify_d5_seed.py` | `output_verify_d5_seed.txt` | Two-method exact verification of the 367 seed + SHA-256 + exact baseline comparison |
| `profile_seed.py` | `output_profile.txt`, `profile.json` | 1D fiber / 2D slice occupancy, 2D slice histograms, coverage/uncovered count |
| `analyze_structure.py` | `output_structure.txt`, `structure.json` | stabilizers, difference autocorrelation, line/triple/fiber structure |
| `cavity_sizes.py` | `output_cavity_sizes.txt`, `cavity_sizes.json` | fast coverage + cavity-size probe for fibers/slices |
| `exact_release.py` | `output_exact_release.txt`, `exact_release.json` | exact 1-out/2-in, 2-out/3-in, all 490 slice and 35 fiber release optima (B&B selftested) |
| `release_probe.py` | `output_release_func.txt`, `release_func.json` | same exact release probe on the repo pure-function-graph 367 witness (`python release_probe.py <path-to-json> func`) |
| `linear_forms.py` | `output_linear_forms.txt`, `linear_forms_official.json`, `linear_forms_func.json` | projective linear-form support scan (waveguide normals) |
| `box_analysis.py` | `output_box_analysis.txt`, `box_A.json` | sheared-coordinate layers/pair tables for both seeds |

`submission.json` contains the final claim, status, falsifier, and closed-bucket check.

## 6. Blockers / remaining work

- No 368-point witness: single-point, pair, coordinate-slice and coordinate-fiber releases are exactly rigid on both the official seed and the func 367 witness. Proving or finding 368 requires larger neighborhoods (e.g. multi-fiber unions, sheared-form fiber/slice release using `A1,A2,A3` where layers have only 8–14 points, LNS/tabu with plateau swaps, or a different structured construction).
- The sheared-form release (layers y0=5 / y1=4 / y2=1 with 8–14 points, sparse 5×5×5 cells) was identified but not executed before the restart; no result is claimed for it.
- Negative local-rigidity logs do not bound alpha(C7^5) globally; the only upper benchmarks remain the repo's vartheta/Lean bounds.
